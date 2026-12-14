"""CPU descriptors, medchem boil-down, diversity selection, pre-docking QC, and GPU chunking.

Reads normalized outputs from `<project>/data/libraries/<name>/normalized/` and builds
resumable, QC-verified GPU-ready ligand chunks under `<project>/data/libraries/<name>/chunks/`:

    <project>/data/libraries/<name>/
        normalized/
            descriptors.csv
        chunks/
            0001.pdbqt.tar.gz   # default Uni-Dock GPU batch archive (250 lig/chunk)
            0001.sdf.gz         # optional when --format sdf or --format both
            manifest.csv        # chunk_id, chunk_tier, archive, ligands, sha256
            prep_funnel.csv     # exact attrition from normalized -> ready_qc
            bad_ligands.csv     # quarantined 3D / Meeko / unsupported-atom failures

Completion is verified in `<project>/logs/libraries/<name>/screen_prep.log` via `StageLog`.
"""

from __future__ import annotations

import csv
import gzip
import hashlib
import io
import math
import os
import tarfile
import tempfile
from concurrent.futures import ProcessPoolExecutor
from dataclasses import dataclass
from pathlib import Path

from colabmda.core.logs import StageLog
from colabmda.core.project import resolve_project_root
from colabmda.screen.dataset import (
    _atomic_write_csv,
    _sha256_file,
    safe_id,
    validate_library_name,
)

PROFILES = ("none", "drug-like", "lead-like", "cns")
OUTPUT_FORMATS = ("pdbqt", "sdf", "both")

# Atom types natively supported by AutoDock Vina / Uni-Dock 1.2 scoring grids.
VALID_UNIDOCK_ATOM_TYPES = frozenset(
    {
        "H",
        "HD",
        "HS",
        "C",
        "A",
        "N",
        "NA",
        "NS",
        "OA",
        "OS",
        "F",
        "Mg",
        "MG",
        "P",
        "SA",
        "S",
        "Cl",
        "CL",
        "Ca",
        "CA",
        "Mn",
        "MN",
        "Fe",
        "FE",
        "Zn",
        "ZN",
        "Br",
        "BR",
        "I",
        "Si",
        "G0",
        "G1",
        "G2",
        "G3",
        "CG0",
        "CG1",
        "CG2",
        "CG3",
    }
)


@dataclass(frozen=True)
class ProfileRules:
    name: str
    min_mw: float
    max_mw: float
    min_clogp: float
    max_clogp: float
    max_hbd: int
    max_hba: int
    max_tpsa: float
    max_rotb: int
    min_heavy: int
    require_no_pains: bool
    require_no_brenk: bool
    min_cns_mpo: float


PROFILE_SPECS: dict[str, ProfileRules] = {
    "drug-like": ProfileRules(
        name="drug-like",
        min_mw=150.0,
        max_mw=500.0,
        min_clogp=-1.0,
        max_clogp=5.0,
        max_hbd=5,
        max_hba=10,
        max_tpsa=140.0,
        max_rotb=10,
        min_heavy=8,
        require_no_pains=True,
        require_no_brenk=True,
        min_cns_mpo=0.0,
    ),
    "lead-like": ProfileRules(
        name="lead-like",
        min_mw=150.0,
        max_mw=350.0,
        min_clogp=-1.0,
        max_clogp=3.5,
        max_hbd=3,
        max_hba=6,
        max_tpsa=110.0,
        max_rotb=7,
        min_heavy=10,
        require_no_pains=True,
        require_no_brenk=True,
        min_cns_mpo=0.0,
    ),
    "cns": ProfileRules(
        name="cns",
        min_mw=150.0,
        max_mw=450.0,
        min_clogp=-1.0,
        max_clogp=4.5,
        max_hbd=3,
        max_hba=8,
        max_tpsa=90.0,
        max_rotb=8,
        min_heavy=10,
        require_no_pains=True,
        require_no_brenk=True,
        min_cns_mpo=4.0,
    ),
}


def _ramp_down(val: float, low: float, high: float) -> float:
    if val <= low:
        return 1.0
    if val >= high:
        return 0.0
    return (high - val) / (high - low)


def _tpsa_mpo(tpsa: float) -> float:
    if tpsa <= 20.0 or tpsa >= 120.0:
        return 0.0
    if tpsa < 40.0:
        return (tpsa - 20.0) / 20.0
    if tpsa <= 90.0:
        return 1.0
    return (120.0 - tpsa) / 30.0


def _build_medchem_catalogs():
    from rdkit import Chem
    from rdkit.Chem import FilterCatalog

    pains_params = FilterCatalog.FilterCatalogParams()
    pains_params.AddCatalog(FilterCatalog.FilterCatalogParams.FilterCatalogs.PAINS)
    pains_cat = FilterCatalog.FilterCatalog(pains_params)

    brenk_params = FilterCatalog.FilterCatalogParams()
    brenk_params.AddCatalog(FilterCatalog.FilterCatalogParams.FilterCatalogs.BRENK)
    brenk_cat = FilterCatalog.FilterCatalog(brenk_params)

    smarts = {
        "aliphatic_amine": Chem.MolFromSmarts("[NX3;H2,H1,H0;!$(NC=O);!$(Nc);!$(NS=O)]"),
        "aniline": Chem.MolFromSmarts("[NX3;H2,H1]c"),
        "carboxylic_acid": Chem.MolFromSmarts("C(=O)[OX2H1,OX1-]"),
    }
    return pains_cat, brenk_cat, smarts


def compute_descriptors(
    mol,
    *,
    pains_cat=None,
    brenk_cat=None,
    smarts: dict | None = None,
) -> dict[str, object]:
    """Compute physicochemical, drug-likeness, PAINS/Brenk, and 2D CNS MPO descriptors."""
    from rdkit import Chem
    from rdkit.Chem import QED, Descriptors, Lipinski, rdMolDescriptors

    if pains_cat is None or brenk_cat is None or smarts is None:
        pains_cat, brenk_cat, smarts = _build_medchem_catalogs()

    mw = float(Descriptors.MolWt(mol))
    clogp = float(Descriptors.MolLogP(mol))
    hbd = int(Lipinski.NumHDonors(mol))
    hba = int(Lipinski.NumHAcceptors(mol))
    tpsa = float(rdMolDescriptors.CalcTPSA(mol))
    rotb = int(Lipinski.NumRotatableBonds(mol))
    n_heavy = int(mol.GetNumHeavyAtoms())
    fsp3 = float(rdMolDescriptors.CalcFractionCSP3(mol))
    qed = float(QED.qed(mol))
    formal_charge = int(Chem.GetFormalCharge(mol))

    pains = int(pains_cat.HasMatch(mol))
    brenk = int(brenk_cat.HasMatch(mol))

    ro5_violations = int(mw > 500.0) + int(clogp > 5.0) + int(hbd > 5) + int(hba > 10)
    pass_lipinski = int(ro5_violations <= 1)
    pass_veber = int(tpsa <= 140.0 and rotb <= 10)
    pass_medchem = int(
        pass_lipinski == 1 and pass_veber == 1 and pains == 0 and brenk == 0 and n_heavy >= 8
    )

    has_amine = bool(smarts["aliphatic_amine"] and mol.HasSubstructMatch(smarts["aliphatic_amine"]))
    has_acid = bool(smarts["carboxylic_acid"] and mol.HasSubstructMatch(smarts["carboxylic_acid"]))
    if has_amine:
        pka_proxy = 9.5
        clogd_proxy = clogp - 1.5
    elif has_acid:
        pka_proxy = 4.2
        clogd_proxy = clogp - 2.0
    else:
        pka_proxy = 7.0
        clogd_proxy = clogp

    cns_mpo = (
        _ramp_down(clogp, 3.0, 5.0)
        + _ramp_down(clogd_proxy, 2.0, 4.0)
        + _ramp_down(mw, 360.0, 500.0)
        + _tpsa_mpo(tpsa)
        + _ramp_down(float(hbd), 0.5, 3.5)
        + _ramp_down(pka_proxy, 8.0, 10.0)
    )

    return {
        "mw": round(mw, 3),
        "clogp": round(clogp, 3),
        "hbd": hbd,
        "hba": hba,
        "tpsa": round(tpsa, 3),
        "rotb": rotb,
        "n_heavy": n_heavy,
        "fsp3": round(fsp3, 3),
        "qed": round(qed, 4),
        "formal_charge": formal_charge,
        "pains": pains,
        "brenk": brenk,
        "ro5_violations": ro5_violations,
        "pass_lipinski": pass_lipinski,
        "pass_veber": pass_veber,
        "pass_medchem": pass_medchem,
        "cns_mpo": round(cns_mpo, 3),
    }


def passes_profile(desc: dict[str, object], profile: str) -> tuple[bool, str]:
    """Evaluate a molecule's descriptors against a named boil-down profile."""
    if profile == "none":
        return True, ""
    rules = PROFILE_SPECS[profile]
    reasons: list[str] = []
    if float(desc["mw"]) < rules.min_mw or float(desc["mw"]) > rules.max_mw:
        reasons.append("mw")
    if float(desc["clogp"]) < rules.min_clogp or float(desc["clogp"]) > rules.max_clogp:
        reasons.append("clogp")
    if int(desc["hbd"]) > rules.max_hbd:
        reasons.append("hbd")
    if int(desc["hba"]) > rules.max_hba:
        reasons.append("hba")
    if float(desc["tpsa"]) > rules.max_tpsa:
        reasons.append("tpsa")
    if int(desc["rotb"]) > rules.max_rotb:
        reasons.append("rotb")
    if int(desc["n_heavy"]) < rules.min_heavy:
        reasons.append("n_heavy")
    if rules.require_no_pains and int(desc["pains"]) > 0:
        reasons.append("pains")
    if rules.require_no_brenk and int(desc["brenk"]) > 0:
        reasons.append("brenk")
    if rules.min_cns_mpo > 0.0 and float(desc["cns_mpo"]) < rules.min_cns_mpo:
        reasons.append("cns_mpo")
    return (len(reasons) == 0), ";".join(reasons)


def _morgan_fp(mol):
    from rdkit.Chem import rdFingerprintGenerator

    gen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
    return gen.GetFingerprint(mol)


def select_diverse_subset(
    records: list[dict[str, object]],
    *,
    max_ligands: int | None,
    tanimoto: float = 0.65,
) -> list[dict[str, object]]:
    """Select diverse scaffolds via Bemis-Murcko grouping + Morgan sphere-exclusion."""
    from rdkit import Chem, DataStructs
    from rdkit.Chem.Scaffolds import MurckoScaffold

    ranked = sorted(
        records,
        key=lambda r: (-float(r["qed"]), str(r["compound_id"])),
    )

    selected: list[dict[str, object]] = []
    selected_fps = []
    seen_scaffolds: set[str] = set()
    deferred: list[tuple[dict[str, object], object]] = []

    for rec in ranked:
        mol = Chem.MolFromSmiles(str(rec["canonical_smiles"]))
        if mol is None:
            continue
        fp = _morgan_fp(mol)
        scaff = MurckoScaffold.MurckoScaffoldSmiles(mol=mol) or str(rec["canonical_smiles"])
        if selected_fps and max(DataStructs.BulkTanimotoSimilarity(fp, selected_fps)) >= tanimoto:
            continue
        if scaff in seen_scaffolds:
            deferred.append((rec, fp))
            continue
        seen_scaffolds.add(scaff)
        selected.append(rec)
        selected_fps.append(fp)
        if max_ligands is not None and len(selected) >= max_ligands:
            return selected

    for rec, fp in deferred:
        if max_ligands is not None and len(selected) >= max_ligands:
            break
        if selected_fps and max(DataStructs.BulkTanimotoSimilarity(fp, selected_fps)) >= tanimoto:
            continue
        selected.append(rec)
        selected_fps.append(fp)

    return selected


def validate_pdbqt_text(pdbqt_text: str) -> tuple[bool, str, int]:
    """Pre-docking QC for Uni-Dock/Vina PDBQT records.

    Verifies atom records exist, coordinates/charges are finite, and every atom type
    is natively supported by Uni-Dock/Vina (quarantining boron or unsupported metals
    before GPU docking).
    """
    atom_count = 0
    torsdof = 0
    bad_types: set[str] = set()
    for line in pdbqt_text.splitlines():
        if line.startswith("TORSDOF"):
            parts = line.split()
            if len(parts) >= 2:
                try:
                    torsdof = int(parts[1])
                except ValueError:
                    pass
        elif line.startswith(("ATOM", "HETATM")):
            atom_count += 1
            try:
                x = float(line[30:38])
                y = float(line[38:46])
                z = float(line[46:54])
                if not (math.isfinite(x) and math.isfinite(y) and math.isfinite(z)):
                    return False, "nonfinite_pdbqt_coords", torsdof
            except (ValueError, IndexError):
                return False, "malformed_pdbqt_coords", torsdof
            tokens = line.split()
            if not tokens:
                return False, "malformed_pdbqt_atom", torsdof
            atype = tokens[-1]
            if atype not in VALID_UNIDOCK_ATOM_TYPES:
                bad_types.add(atype)
    if atom_count == 0:
        return False, "empty_pdbqt", torsdof
    if bad_types:
        return False, "unsupported_pdbqt_atom:" + "+".join(sorted(bad_types)), torsdof
    return True, "", torsdof


def _embed_3d_mol(smiles: str, *, seed: int) -> tuple[object | None, str]:
    """Generate one deterministic 3D conformer with ETKDGv3 + MMFF94s/UFF minimization."""
    from rdkit import Chem
    from rdkit.Chem import AllChem

    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return None, "invalid_smiles"
    mol_h = Chem.AddHs(mol)

    params = AllChem.ETKDGv3()
    params.randomSeed = int(seed)
    params.useSmallRingTorsions = True
    params.useMacrocycleTorsions = True
    code = AllChem.EmbedMolecule(mol_h, params)
    if code != 0:
        params.useRandomCoords = True
        code = AllChem.EmbedMolecule(mol_h, params)
    if code != 0:
        return None, "embed_3d_failed"

    try:
        if AllChem.MMFFHasAllMoleculeParams(mol_h):
            AllChem.MMFFOptimizeMolecule(mol_h, maxIters=200)
        else:
            AllChem.UFFOptimizeMolecule(mol_h, maxIters=200)
    except Exception:
        pass

    conf = mol_h.GetConformer()
    for i in range(mol_h.GetNumAtoms()):
        pos = conf.GetAtomPosition(i)
        if not (math.isfinite(pos.x) and math.isfinite(pos.y) and math.isfinite(pos.z)):
            return None, "nonfinite_coords"
    return mol_h, ""


def _mol_to_pdbqt_string(mol, *, compound_id: str, ligand_id: str, smiles: str) -> tuple[str, str]:
    """Convert one 3D RDKit molecule with hydrogens to QC-verified PDBQT via Meeko."""
    try:
        from meeko import MoleculePreparation, PDBQTWriterLegacy
    except ImportError as exc:
        raise RuntimeError(
            "Meeko is required for PDBQT output. Install meeko or pass --format sdf."
        ) from exc

    try:
        prep = MoleculePreparation()
        mol_setups = prep.prepare(mol)
        if not mol_setups:
            return "", "meeko_empty_setup"
        pdbqt_text, is_ok, err_msg = PDBQTWriterLegacy.write_string(mol_setups[0])
        if not is_ok or not pdbqt_text.strip():
            return "", f"meeko_failed:{err_msg or 'unknown'}"
    except Exception as exc:
        return "", f"meeko_failed:{type(exc).__name__}"

    ok, qc_err, _ = validate_pdbqt_text(pdbqt_text)
    if not ok:
        return "", qc_err

    header = f"REMARK  Name = {ligand_id}\nREMARK  COMPOUND_ID = {compound_id}\n"
    if "REMARK SMILES" not in pdbqt_text:
        header += f"REMARK SMILES {smiles}\n"
    return header + pdbqt_text, ""


def _prepare_one_worker(task: tuple) -> tuple[str, str, str, str, str]:
    """CPU worker preparing one ligand into SDF block and/or QC-verified PDBQT text.

    Returns (compound_id, ligand_id, sdf_block, pdbqt_text, error_reason).
    """
    rec, lib_name, ligand_id, kept_mol_block, seed, need_sdf, need_pdbqt = task
    from rdkit import Chem, RDLogger

    RDLogger.DisableLog("rdApp.*")

    cid = str(rec["compound_id"])
    smiles = str(rec["canonical_smiles"])
    mol_3d = None
    err = ""

    if kept_mol_block:
        mol_3d = Chem.MolFromMolBlock(kept_mol_block, sanitize=True, removeHs=False)
        if mol_3d is not None:
            mol_3d = Chem.AddHs(mol_3d, addCoords=True)
        else:
            err = "kept_3d_invalid"

    if mol_3d is None and not err:
        lig_seed = (
            int(hashlib.sha256(f"{seed}:{cid}".encode()).hexdigest()[:8], 16) & 0x7FFFFFFF
        ) or 1
        mol_3d, err = _embed_3d_mol(smiles, seed=lig_seed)

    if mol_3d is None:
        return cid, ligand_id, "", "", err or "embed_3d_failed"

    mol_3d.SetProp("_Name", ligand_id)
    for key in (
        "compound_id",
        "source_id",
        "vendor",
        "purchasability",
        "tranche",
        "mw",
        "clogp",
        "rotb",
        "n_heavy",
        "qed",
        "cns_mpo",
        "unspecified_stereo",
    ):
        mol_3d.SetProp(key, str(rec.get(key, "")))
    mol_3d.SetProp("dataset", lib_name)
    mol_3d.SetProp("ligand_id", ligand_id)
    mol_3d.SetProp("smiles", smiles)

    pdbqt_text = ""
    if need_pdbqt:
        pdbqt_text, mk_err = _mol_to_pdbqt_string(
            mol_3d, compound_id=cid, ligand_id=ligand_id, smiles=smiles
        )
        if mk_err:
            return cid, ligand_id, "", "", mk_err

    sdf_block = ""
    if need_sdf:
        buf = io.StringIO()
        writer = Chem.SDWriter(buf)
        writer.write(mol_3d)
        writer.close()
        sdf_block = buf.getvalue()

    return cid, ligand_id, sdf_block, pdbqt_text, ""


def _load_kept_3d_index(sdf_gz_path: Path) -> dict[str, str]:
    from rdkit import Chem

    index: dict[str, str] = {}
    if not sdf_gz_path.is_file():
        return index
    with gzip.open(sdf_gz_path, "rb") as stream:
        supplier = Chem.ForwardSDMolSupplier(stream, sanitize=False, removeHs=False)
        for mol in supplier:
            if mol is None:
                continue
            cid = mol.GetProp("compound_id") if mol.HasProp("compound_id") else mol.GetProp("_Name")
            if cid:
                index[cid] = Chem.MolToMolBlock(mol)
    return index


def _write_chunk_sdf_gz(path: Path, sdf_blocks: list[str]) -> str:
    path.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(
        "wb", dir=path.parent, delete=False, prefix=f".{path.name}.", suffix=".tmp"
    ) as raw_tmp:
        tmp_path = Path(raw_tmp.name)
        with gzip.GzipFile(filename=path.stem, mode="wb", fileobj=raw_tmp) as gz_out:
            gz_out.write("".join(sdf_blocks).encode("utf-8"))
        raw_tmp.flush()
        os.fsync(raw_tmp.fileno())
    try:
        tmp_path.replace(path)
    finally:
        tmp_path.unlink(missing_ok=True)
    return _sha256_file(path)


def _write_chunk_pdbqt_tar_gz(path: Path, entries: list[tuple[str, str]]) -> str:
    path.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(
        "wb", dir=path.parent, delete=False, prefix=f".{path.name}.", suffix=".tmp"
    ) as raw_tmp:
        tmp_path = Path(raw_tmp.name)
        with tarfile.open(fileobj=raw_tmp, mode="w:gz") as tf:
            for ligand_id, pdbqt_text in entries:
                payload = pdbqt_text.encode("utf-8")
                info = tarfile.TarInfo(name=f"{ligand_id}.pdbqt")
                info.size = len(payload)
                tf.addfile(info, io.BytesIO(payload))
        raw_tmp.flush()
        os.fsync(raw_tmp.fileno())
    try:
        tmp_path.replace(path)
    finally:
        tmp_path.unlink(missing_ok=True)
    return _sha256_file(path)


def _count_pdbqt_tar_members(path: Path) -> int:
    with tarfile.open(path, "r:gz") as tf:
        return sum(1 for m in tf.getmembers() if m.isfile() and m.name.endswith(".pdbqt"))


def _count_sdf_gz_records(path: Path) -> int:
    count = 0
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            if line.strip() == "$$$$":
                count += 1
    return count


def _partition_chunks(
    selected: list[dict[str, object]],
    *,
    chunk_size: int,
    flex_chunk_size: int,
) -> list[tuple[str, list[dict[str, object]]]]:
    """Split selected ligands into standard GPU chunks and isolated small flexible chunks.

    Isolating high-torsion/oversized molecules (RotB > 10 or heavy atoms > 50) into
    small tail chunks prevents a single flexible macrocycle from stalling a 250-ligand
    drug-like GPU batch.
    """
    standard = [r for r in selected if int(r["rotb"]) <= 10 and int(r["n_heavy"]) <= 50]
    flexible = [r for r in selected if int(r["rotb"]) > 10 or int(r["n_heavy"]) > 50]
    batches: list[tuple[str, list[dict[str, object]]]] = []
    for i in range(0, len(standard), chunk_size):
        batches.append(("standard", standard[i : i + chunk_size]))
    for i in range(0, len(flexible), flex_chunk_size):
        batches.append(("flexible", flexible[i : i + flex_chunk_size]))
    return batches


def prepare_library(
    *,
    name: str,
    root: str | Path | None = None,
    profile: str = "drug-like",
    diverse: bool = False,
    max_ligands: int | None = None,
    tanimoto: float = 0.65,
    chunk_size: int = 250,
    flex_chunk_size: int = 25,
    output_format: str = "pdbqt",
    keep_3d: bool = False,
    cpus: int | None = None,
    seed: int = 20260715,
    force: bool = False,
) -> dict[str, object]:
    """Compute descriptors, apply boil-down/diversity, run pre-docking QC, and chunk on CPU."""
    from rdkit import Chem, RDLogger

    RDLogger.DisableLog("rdApp.*")

    lib_name = validate_library_name(name)
    if profile not in PROFILES:
        raise ValueError(f"Unsupported --profile '{profile}'. Choose from: {PROFILES}")
    if output_format not in OUTPUT_FORMATS:
        raise ValueError(f"Unsupported --format '{output_format}'. Choose from: {OUTPUT_FORMATS}")
    if chunk_size < 1 or flex_chunk_size < 1:
        raise ValueError("--chunk-size and --flex-chunk-size must be >= 1")
    if max_ligands is not None and max_ligands < 1:
        raise ValueError("--max-ligands must be >= 1")

    need_pdbqt = output_format in {"pdbqt", "both"}
    need_sdf = output_format in {"sdf", "both"}
    worker_cpus = max(1, int(cpus) if cpus is not None else min(os.cpu_count() or 1, 8))

    project_root = resolve_project_root(root)
    lib_dir = project_root / "data" / "libraries" / lib_name
    norm_dir = lib_dir / "normalized"
    chunks_dir = lib_dir / "chunks"
    id_map_path = norm_dir / "id_map.csv"
    if not id_map_path.is_file():
        raise FileNotFoundError(
            f"Normalized dataset not found at {id_map_path}. Run `cmda screen dataset` first."
        )

    stage_log = StageLog(lib_dir, "SCREEN_PREP_DONE")
    if stage_log.exists() and not force:
        print(f"[SKIP] Prepared chunks for '{lib_name}' already verified ({stage_log.path}).")
        return {
            "library_dir": str(lib_dir),
            "skipped": True,
            "manifest": str(chunks_dir / "manifest.csv"),
        }

    chunks_dir.mkdir(parents=True, exist_ok=True)

    accepted_records: list[dict[str, object]] = []
    with id_map_path.open("r", encoding="utf-8") as handle:
        for row in csv.DictReader(handle):
            if row.get("status") == "accepted":
                accepted_records.append(dict(row))

    if not accepted_records:
        raise ValueError(f"No accepted compounds found in {id_map_path}")

    pains_cat, brenk_cat, smarts = _build_medchem_catalogs()
    descriptor_rows: list[dict[str, object]] = []
    profile_passed: list[dict[str, object]] = []

    for rec in accepted_records:
        mol = Chem.MolFromSmiles(str(rec["canonical_smiles"]))
        if mol is None:
            continue
        desc = compute_descriptors(mol, pains_cat=pains_cat, brenk_cat=brenk_cat, smarts=smarts)
        ok, fail_reason = passes_profile(desc, profile)
        merged = {
            "compound_id": rec["compound_id"],
            "source_id": rec["source_id"],
            "vendor": rec["vendor"],
            "purchasability": rec["purchasability"],
            "tranche": rec["tranche"],
            "unspecified_stereo": rec.get("unspecified_stereo", "0"),
            "canonical_smiles": rec["canonical_smiles"],
            **desc,
            "profile": profile,
            "pass_profile": int(ok),
            "profile_fail_reason": fail_reason,
        }
        descriptor_rows.append(merged)
        if ok:
            profile_passed.append(merged)

    _atomic_write_csv(
        norm_dir / "descriptors.csv",
        [
            "compound_id",
            "source_id",
            "vendor",
            "purchasability",
            "tranche",
            "unspecified_stereo",
            "canonical_smiles",
            "mw",
            "clogp",
            "hbd",
            "hba",
            "tpsa",
            "rotb",
            "n_heavy",
            "fsp3",
            "qed",
            "formal_charge",
            "pains",
            "brenk",
            "ro5_violations",
            "pass_lipinski",
            "pass_veber",
            "pass_medchem",
            "cns_mpo",
            "profile",
            "pass_profile",
            "profile_fail_reason",
        ],
        descriptor_rows,
    )

    if not profile_passed:
        raise ValueError(
            f"No molecules passed profile '{profile}' in dataset '{lib_name}' "
            f"(input={len(accepted_records)}). Try --profile none."
        )

    if diverse:
        selected = select_diverse_subset(profile_passed, max_ligands=max_ligands, tanimoto=tanimoto)
    elif max_ligands is not None:
        selected = profile_passed[:max_ligands]
    else:
        selected = profile_passed

    if force:
        for old_file in chunks_dir.glob("*.sdf.gz"):
            old_file.unlink(missing_ok=True)
        for old_file in chunks_dir.glob("*.pdbqt.tar.gz"):
            old_file.unlink(missing_ok=True)

    kept_3d_index = _load_kept_3d_index(norm_dir / "ligands_3d.sdf.gz") if keep_3d else {}
    chunk_plan = _partition_chunks(selected, chunk_size=chunk_size, flex_chunk_size=flex_chunk_size)

    manifest_rows: list[dict[str, object]] = []
    bad_rows: list[dict[str, object]] = []
    ready_count = 0
    resumed_chunks = 0

    for chunk_idx, (chunk_tier, slice_recs) in enumerate(chunk_plan, start=1):
        tag = f"{chunk_idx:04d}"
        pdbqt_path = chunks_dir / f"{tag}.pdbqt.tar.gz"
        sdf_path = chunks_dir / f"{tag}.sdf.gz"

        pdbqt_ok = (not need_pdbqt) or (pdbqt_path.is_file() and pdbqt_path.stat().st_size > 0)
        sdf_ok = (not need_sdf) or (sdf_path.is_file() and sdf_path.stat().st_size > 0)
        if pdbqt_ok and sdf_ok and not force:
            n_mols = (
                _count_pdbqt_tar_members(pdbqt_path)
                if need_pdbqt
                else _count_sdf_gz_records(sdf_path)
            )
            if n_mols > 0:
                resumed_chunks += 1
                ready_count += n_mols
                manifest_rows.append(
                    {
                        "chunk_id": tag,
                        "chunk_tier": chunk_tier,
                        "ligands": n_mols,
                        "pdbqt_file": pdbqt_path.name if need_pdbqt else "",
                        "pdbqt_sha256": _sha256_file(pdbqt_path) if need_pdbqt else "",
                        "sdf_file": sdf_path.name if need_sdf else "",
                        "sdf_sha256": _sha256_file(sdf_path) if need_sdf else "",
                    }
                )
                continue

        tasks = []
        for row_idx, rec in enumerate(slice_recs, start=1):
            cid = str(rec["compound_id"])
            ligand_id = f"{row_idx:04d}_{safe_id(cid, max_len=90)}"
            kept_block = kept_3d_index.get(cid, "") if keep_3d else ""
            tasks.append((rec, lib_name, ligand_id, kept_block, seed, need_sdf, need_pdbqt))

        if worker_cpus > 1 and len(tasks) >= 8:
            with ProcessPoolExecutor(max_workers=min(worker_cpus, len(tasks))) as pool:
                results = list(pool.map(_prepare_one_worker, tasks))
        else:
            results = [_prepare_one_worker(t) for t in tasks]

        chunk_pdbqt: list[tuple[str, str]] = []
        chunk_sdf: list[str] = []
        for cid, ligand_id, sdf_block, pdbqt_text, err in results:
            if err:
                bad_rows.append(
                    {
                        "chunk_id": tag,
                        "chunk_tier": chunk_tier,
                        "compound_id": cid,
                        "ligand_id": ligand_id,
                        "reason": err,
                    }
                )
                continue
            if need_pdbqt:
                chunk_pdbqt.append((ligand_id, pdbqt_text))
            if need_sdf:
                chunk_sdf.append(sdf_block)

        n_written = len(chunk_pdbqt) if need_pdbqt else len(chunk_sdf)
        if n_written == 0:
            continue

        pdbqt_sha = _write_chunk_pdbqt_tar_gz(pdbqt_path, chunk_pdbqt) if need_pdbqt else ""
        sdf_sha = _write_chunk_sdf_gz(sdf_path, chunk_sdf) if need_sdf else ""
        ready_count += n_written
        manifest_rows.append(
            {
                "chunk_id": tag,
                "chunk_tier": chunk_tier,
                "ligands": n_written,
                "pdbqt_file": pdbqt_path.name if need_pdbqt else "",
                "pdbqt_sha256": pdbqt_sha,
                "sdf_file": sdf_path.name if need_sdf else "",
                "sdf_sha256": sdf_sha,
            }
        )

    if not manifest_rows:
        raise ValueError(f"No QC-ready ligand chunks could be produced for dataset '{lib_name}'.")

    _atomic_write_csv(
        chunks_dir / "manifest.csv",
        [
            "chunk_id",
            "chunk_tier",
            "ligands",
            "pdbqt_file",
            "pdbqt_sha256",
            "sdf_file",
            "sdf_sha256",
        ],
        manifest_rows,
    )
    _atomic_write_csv(
        chunks_dir / "bad_ligands.csv",
        ["chunk_id", "chunk_tier", "compound_id", "ligand_id", "reason"],
        bad_rows,
    )

    funnel_rows = [
        {"stage": "normalized_input", "count": len(accepted_records), "notes": ""},
        {"stage": "profile_passed", "count": len(profile_passed), "notes": f"profile={profile}"},
        {
            "stage": "diversity_selected",
            "count": len(selected),
            "notes": f"diverse={int(diverse)};tanimoto={tanimoto};max_ligands={max_ligands or 'all'}",
        },
        {
            "stage": "ready_qc",
            "count": ready_count,
            "notes": (
                f"chunks={len(manifest_rows)};chunk_size={chunk_size};"
                f"flex_chunk_size={flex_chunk_size};format={output_format}"
            ),
        },
        {"stage": "quarantined_qc", "count": len(bad_rows), "notes": ""},
    ]
    _atomic_write_csv(chunks_dir / "prep_funnel.csv", ["stage", "count", "notes"], funnel_rows)

    stage_log.write_text(
        f"dataset: {lib_name}\n"
        f"profile: {profile}\n"
        f"diverse: {diverse}\n"
        f"chunk_size: {chunk_size}\n"
        f"flex_chunk_size: {flex_chunk_size}\n"
        f"format: {output_format}\n"
        f"chunks: {len(manifest_rows)}\n"
        f"ready_qc: {ready_count}\n"
        f"quarantined_qc: {len(bad_rows)}\n"
    )

    print(
        f"[OK] Prepared '{lib_name}' ({profile}, {output_format}): input={len(accepted_records)} -> "
        f"profile={len(profile_passed)} -> selected={len(selected)} -> "
        f"ready_qc={ready_count} across {len(manifest_rows)} chunk(s) "
        f"(quarantined={len(bad_rows)}, resumed={resumed_chunks}) -> {chunks_dir}"
    )
    return {
        "library_dir": str(lib_dir),
        "skipped": False,
        "input_count": len(accepted_records),
        "profile_passed": len(profile_passed),
        "selected": len(selected),
        "ready_qc": ready_count,
        "quarantined_qc": len(bad_rows),
        "chunks": len(manifest_rows),
        "resumed_chunks": resumed_chunks,
    }
