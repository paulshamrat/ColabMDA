"""Receptor PDB->PDBQT preparation and binding-pocket search-box definition.

Outputs follow ColabMDA's native state-first layout (Zero-JSON, Zero-TSV, no *_DONE in data/):

    <project>/data/<state>/screening/<variant>/
        receptor/
            receptor.pdb
            receptor.pdbqt
        sites/<site>/
            box.conf
            box_report.csv
            view/
                site.pml

Verified completion logs live in mirrored `<project>/logs/<state>/screening/<variant>/`.
"""

from __future__ import annotations

import math
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

from colabmda.core.logs import StageLog
from colabmda.core.project import resolve_project_root
from colabmda.screen.dataset import _atomic_write_csv, _atomic_write_text

SOLVENT_AND_BULK_IONS = frozenset(
    {
        "HOH",
        "WAT",
        "OPC",
        "TIP3",
        "TP3",
        "SOL",
        "NA",
        "NA+",
        "SOD",
        "CL",
        "CL-",
        "CLA",
        "K",
        "K+",
        "POT",
    }
)

HU_ATP4_SMILES = (
    "Nc1ncnc2c1ncn2[C@@H]1O[C@H](COP(=O)([O-])OP(=O)([O-])OP(=O)([O-])[O-])[C@@H](O)[C@H]1O"
)
HU_ADP3_SMILES = "Nc1ncnc2c1ncn2[C@@H]1O[C@H](COP(=O)([O-])OP(=O)([O-])[O-])[C@@H](O)[C@H]1O"
HU_GDP3_SMILES = (
    "Nc1nc2c(ncn2[C@@H]2O[C@H](COP(=O)([O-])OP(=O)([O-])[O-])[C@@H](O)[C@H]2O)c(=O)[nH]1"
)
HU_GTP4_SMILES = "Nc1nc2c(ncn2[C@@H]2O[C@H](COP(=O)([O-])OP(=O)([O-])OP(=O)([O-])[O-])[C@@H](O)[C@H]2O)c(=O)[nH]1"
NUCLEOTIDE_TEMPLATES: dict[str, str] = {
    "ATP": HU_ATP4_SMILES,
    "ADP": HU_ADP3_SMILES,
    "GDP": HU_GDP3_SMILES,
    "GTP": HU_GTP4_SMILES,
}

_ID_RE = re.compile(r"^[A-Za-z0-9][A-Za-z0-9_-]*$")


def _validate_tag(value: str, label: str) -> str:
    text = str(value).strip()
    if not _ID_RE.fullmatch(text):
        raise ValueError(
            f"Invalid {label} '{value}'. Use letters, digits, underscores, or hyphens."
        )
    return text


def _canonical_state(state: str) -> str:
    s = _validate_tag(state, "state")
    return "atpmg" if s in {"atp_mg", "atpmg", "atp_1mg"} else s


def resolve_receptor_source(
    project_root: Path,
    *,
    state: str,
    variant: str,
    receptor: str | Path | None = None,
) -> Path:
    """Resolve explicit receptor path or auto-discover equilibrated ColabMDA PDB."""
    if receptor:
        path = Path(receptor).resolve()
        if not path.is_file():
            raise FileNotFoundError(f"Receptor file not found: {path}")
        return path

    state_name = _canonical_state(state)
    candidates = [
        project_root / "data" / state_name / "simulation" / variant / "eq" / "eq.pdb",
        project_root / "data" / state_name / "simulation" / variant / "eq" / "equilibrated.pdb",
        project_root / "data" / state_name / "simulation" / variant / "prep" / "solvated.pdb",
    ]
    struct_dir = project_root / "data" / state_name / "structure"
    if struct_dir.is_dir():
        candidates.extend(sorted(struct_dir.glob(f"*/variants/{variant}/{variant}.pdb")))

    for cand in candidates:
        if cand.is_file():
            return cand
    raise FileNotFoundError(
        f"No receptor PDB found for {state_name}/{variant}. "
        f"Pass --receptor <path.pdb|path.pdbqt> or run equilibration first."
    )


_METAL_ELEMENTS = frozenset({"MG", "ZN", "MN", "CA", "FE", "CU", "CO", "NI"})


def _ensure_pdb_element(raw: str) -> str:
    """Populate PDB element columns (77-78) when omitted (e.g. tleap savepdb)."""
    if len(raw) >= 78 and raw[76:78].strip():
        return raw
    atom_name = raw[12:16].strip()
    resname = raw[17:20].strip().upper()
    if resname in _METAL_ELEMENTS:
        elem = resname
    elif atom_name.upper() in _METAL_ELEMENTS and raw.startswith("HETATM"):
        elem = atom_name.upper()
    else:
        stripped = atom_name.lstrip("0123456789")
        elem = stripped[0].upper() if stripped else "C"
    return f"{raw.ljust(76)}{elem:>2s}"


def _strip_solvent_pdb(
    src_pdb: Path,
    *,
    keep_resnames: frozenset[str] = frozenset(),
    chain: str | None = None,
    protein_only: bool = False,
) -> tuple[str, list[str], bool]:
    """Strip bulk water/ions (and HETATM for apo/protein-only) while preserving altLoc A.

    Returns (cleaned_pdb_text, mg_lines, has_atp).
    """
    drop = SOLVENT_AND_BULK_IONS - keep_resnames
    kept_lines: list[str] = []
    mg_lines: list[str] = []
    has_atp = False

    for raw in src_pdb.read_text(encoding="utf-8", errors="replace").splitlines():
        rec = raw[:6].strip()
        if rec in {"ATOM", "HETATM"}:
            if len(raw) > 16 and raw[16] not in {" ", "A"}:
                continue
            if chain and len(raw) > 21 and raw[21].strip() and raw[21].strip() != chain:
                continue
            resname = raw[17:20].strip().upper()
            if protein_only and rec == "HETATM" and resname not in keep_resnames:
                continue
            if resname in drop:
                continue
            if len(raw) > 16 and raw[16] == "A":
                raw = raw[:16] + " " + raw[17:]
            raw = _ensure_pdb_element(raw)
            if resname == "ATP":
                has_atp = True
            if resname == "MG":
                mg_lines.append(raw)
            kept_lines.append(raw)
        elif rec in {"TER", "END"}:
            kept_lines.append(raw)

    if not any(ln.startswith(("ATOM", "HETATM")) for ln in kept_lines):
        raise ValueError(f"No protein/cofactor atoms remained after cleaning {src_pdb}")
    if not kept_lines or not kept_lines[-1].startswith("END"):
        kept_lines.append("END")
    return "\n".join(kept_lines) + "\n", mg_lines, has_atp


def _pdb_line_to_mg_pdbqt(line: str, serial: int) -> str:
    """Convert one PDB MG HETATM record to a rigid Vina/Uni-Dock Mg PDBQT line."""
    chain = line[21] if len(line) > 21 and line[21].strip() else "A"
    resseq = line[22:26].strip() or "1"
    x = float(line[30:38])
    y = float(line[38:46])
    z = float(line[46:54])
    return (
        f"HETATM{serial:5d} MG    MG {chain}{int(resseq):4d}    "
        f"{x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00    +2.000 Mg\n"
    )


def _ensure_mg_in_pdbqt(pdbqt_text: str, mg_pdb_lines: list[str]) -> str:
    """Ensure every structural Mg2+ ion from receptor.pdb appears in receptor.pdbqt."""
    if not mg_pdb_lines:
        return pdbqt_text
    lines = pdbqt_text.splitlines()
    existing_mg = sum(
        1 for ln in lines if ln.startswith(("ATOM", "HETATM")) and ln[17:20].strip().upper() == "MG"
    )
    if existing_mg == len(mg_pdb_lines):
        return pdbqt_text
    if existing_mg > len(mg_pdb_lines):
        raise ValueError(
            f"Unexpected MG count in receptor.pdbqt ({existing_mg} > {len(mg_pdb_lines)})"
        )
    max_serial = 0
    for ln in lines:
        if ln.startswith(("ATOM", "HETATM")):
            try:
                max_serial = max(max_serial, int(ln[6:11]))
            except ValueError:
                pass
    appended = [
        _pdb_line_to_mg_pdbqt(mg_line, max_serial + idx)
        for idx, mg_line in enumerate(mg_pdb_lines[existing_mg:], start=1)
    ]
    body = [ln for ln in lines if not ln.startswith("END")]
    return "\n".join(body) + "\n" + "".join(appended) + "END\n"


def _detect_nucleotides_in_pdb(pdb_text: str) -> set[str]:
    present: set[str] = set()
    for ln in pdb_text.splitlines():
        if ln.startswith(("ATOM", "HETATM")):
            resname = ln[17:20].strip().upper()
            if resname in NUCLEOTIDE_TEMPLATES:
                present.add(resname)
    return present


def _write_nucleotide_template_sdf(resname: str, dest: Path) -> Path:
    from rdkit import Chem
    from rdkit.Chem import AllChem

    key = resname.upper()
    smiles = NUCLEOTIDE_TEMPLATES[key]
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    params = AllChem.ETKDGv3()
    params.randomSeed = 20260715
    AllChem.EmbedMolecule(mol, params)
    mol.SetProp("_Name", key)
    writer = Chem.SDWriter(str(dest))
    writer.write(mol)
    writer.close()
    return dest


def _write_atp_template_sdf(dest: Path) -> Path:
    return _write_nucleotide_template_sdf("ATP", dest)


def _find_mk_prepare_receptor() -> list[str]:
    exe = shutil.which("mk_prepare_receptor.py")
    if exe:
        return [exe]
    bin_dir = Path(sys.executable).resolve().parent
    local_exe = bin_dir / "mk_prepare_receptor.py"
    if local_exe.is_file():
        return [str(local_exe)]
    raise FileNotFoundError(
        "mk_prepare_receptor.py not found. Install meeko or pass a pre-built .pdbqt receptor."
    )


def prepare_receptor(
    *,
    root: str | Path | None = None,
    state: str,
    variant: str = "WT",
    receptor: str | Path | None = None,
    chain: str | None = None,
    keep_resnames: list[str] | None = None,
    templates: list[str] | None = None,
    force: bool = False,
) -> dict[str, object]:
    """Prepare rigid receptor.pdb + receptor.pdbqt under data/<state>/screening/<variant>/receptor."""
    state_name = _canonical_state(state)
    var_name = _validate_tag(variant, "variant")
    project_root = resolve_project_root(root)
    receptor_dir = project_root / "data" / state_name / "screening" / var_name / "receptor"
    receptor_dir.mkdir(parents=True, exist_ok=True)

    stage_log = StageLog(receptor_dir, "SCREEN_RECEPTOR_DONE")
    pdb_out = receptor_dir / "receptor.pdb"
    pdbqt_out = receptor_dir / "receptor.pdbqt"
    if stage_log.exists() and not force:
        print(f"[SKIP] Receptor '{state_name}/{var_name}' already verified ({stage_log.path}).")
        return {
            "receptor_dir": str(receptor_dir),
            "receptor_pdb": str(pdb_out),
            "receptor_pdbqt": str(pdbqt_out),
            "skipped": True,
        }

    src = resolve_receptor_source(
        project_root, state=state_name, variant=var_name, receptor=receptor
    )

    if src.suffix.lower() == ".pdbqt":
        pdbqt_text = src.read_text(encoding="utf-8", errors="replace")
        if not any(ln.startswith(("ATOM", "HETATM")) for ln in pdbqt_text.splitlines()):
            raise ValueError(f"Receptor PDBQT contains no atoms: {src}")
        _atomic_write_text(pdbqt_out, pdbqt_text)
        # Also write a matching coordinate PDB (strip PDBQT columns > 66) for GNINA/PyMOL.
        pdb_lines = []
        for ln in pdbqt_text.splitlines():
            if ln.startswith(("ATOM", "HETATM")):
                pdb_lines.append(ln[:66].rstrip())
            elif ln.startswith(("TER", "END")):
                pdb_lines.append(ln[:6].strip())
        if not pdb_lines or pdb_lines[-1] != "END":
            pdb_lines.append("END")
        _atomic_write_text(pdb_out, "\n".join(pdb_lines) + "\n")
    else:
        extra_keep = frozenset(r.strip().upper() for r in (keep_resnames or []) if r.strip())
        clean_pdb_text, mg_lines, has_atp = _strip_solvent_pdb(
            src,
            keep_resnames=extra_keep,
            chain=chain,
            protein_only=(state_name == "apo"),
        )
        _atomic_write_text(pdb_out, clean_pdb_text)
        present_nucleotides = _detect_nucleotides_in_pdb(clean_pdb_text)
        if has_atp:
            present_nucleotides.add("ATP")

        cmd = _find_mk_prepare_receptor()
        with tempfile.TemporaryDirectory(prefix="cmda_receptor_") as tmp_str:
            tmp_dir = Path(tmp_str)
            out_prefix = tmp_dir / "receptor"
            full_cmd = [
                *cmd,
                "--read_pdb",
                str(pdb_out),
                "-o",
                str(out_prefix),
                "--charge_model",
                "gasteiger",
                "-p",
                "--allow_bad_res",
            ]
            tmpl_args = list(templates or [])
            for nuc in sorted(present_nucleotides):
                if not any(t.upper().startswith(f"{nuc}:") for t in tmpl_args):
                    nuc_sdf = _write_nucleotide_template_sdf(
                        nuc, tmp_dir / f"{nuc.lower()}_hu_template.sdf"
                    )
                    tmpl_args.append(f"{nuc}:{nuc_sdf}")
            if tmpl_args:
                full_cmd.extend(["--add_templates", *tmpl_args])

            proc = subprocess.run(full_cmd, capture_output=True, text=True, check=False)
            built_pdbqt = out_prefix.with_suffix(".pdbqt")
            if proc.returncode != 0 or not built_pdbqt.is_file():
                raise RuntimeError(
                    f"mk_prepare_receptor.py failed (rc={proc.returncode}):\n"
                    f"{proc.stderr or proc.stdout}"
                )
            pdbqt_text = _ensure_mg_in_pdbqt(
                built_pdbqt.read_text(encoding="utf-8", errors="replace"),
                mg_lines,
            )
            _atomic_write_text(pdbqt_out, pdbqt_text)

    atom_count = sum(
        1
        for ln in pdbqt_out.read_text(encoding="utf-8", errors="replace").splitlines()
        if ln.startswith(("ATOM", "HETATM"))
    )
    stage_log.write_text(
        f"state: {state_name}\n"
        f"variant: {var_name}\n"
        f"source: {src}\n"
        f"pdbqt_atoms: {atom_count}\n"
    )
    print(f"[OK] Receptor '{state_name}/{var_name}': {atom_count} PDBQT atoms -> {pdbqt_out}")
    return {
        "receptor_dir": str(receptor_dir),
        "receptor_pdb": str(pdb_out),
        "receptor_pdbqt": str(pdbqt_out),
        "pdbqt_atoms": atom_count,
        "skipped": False,
    }


def _extract_coords_from_pdb_or_pdbqt(
    path: Path,
    *,
    residues: set[int] | None = None,
    chain: str | None = None,
    heavy_only: bool = True,
) -> list[tuple[float, float, float]]:
    coords: list[tuple[float, float, float]] = []
    for ln in path.read_text(encoding="utf-8", errors="replace").splitlines():
        if not ln.startswith(("ATOM", "HETATM")):
            continue
        atom_name = ln[12:16].strip()
        if heavy_only and atom_name.startswith("H"):
            continue
        if chain and len(ln) > 21 and ln[21].strip() != chain:
            continue
        if residues is not None:
            try:
                resseq = int(ln[22:26].strip())
            except ValueError:
                continue
            if resseq not in residues:
                continue
        x = float(ln[30:38])
        y = float(ln[38:46])
        z = float(ln[46:54])
        coords.append((x, y, z))
    return coords


def _extract_coords_from_sdf(path: Path) -> list[tuple[float, float, float]]:
    from rdkit import Chem

    suppl = Chem.SDMolSupplier(str(path), removeHs=True)
    coords: list[tuple[float, float, float]] = []
    for mol in suppl:
        if mol is None or mol.GetNumConformers() == 0:
            continue
        conf = mol.GetConformer()
        for i in range(mol.GetNumAtoms()):
            pos = conf.GetAtomPosition(i)
            coords.append((float(pos.x), float(pos.y), float(pos.z)))
    return coords


def _bounding_box(
    coords: list[tuple[float, float, float]],
) -> tuple[tuple[float, float, float], tuple[float, float, float]]:
    if not coords:
        raise ValueError("No atoms matched the requested box selection.")
    xs = [c[0] for c in coords]
    ys = [c[1] for c in coords]
    zs = [c[2] for c in coords]
    center = ((min(xs) + max(xs)) / 2.0, (min(ys) + max(ys)) / 2.0, (min(zs) + max(zs)) / 2.0)
    span = (max(xs) - min(xs), max(ys) - min(ys), max(zs) - min(zs))
    return center, span


def _parse_residue_list(raw: str) -> set[int]:
    out: set[int] = set()
    for token in re.split(r"[\s,]+", raw.strip()):
        if not token:
            continue
        if "-" in token:
            start_s, end_s = token.split("-", 1)
            out.update(range(int(start_s), int(end_s) + 1))
        else:
            out.add(int(token))
    if not out:
        raise ValueError(f"No valid residue numbers parsed from '{raw}'")
    return out


def _build_site_pml(
    *,
    receptor_rel: str,
    center: tuple[float, float, float],
    size: tuple[float, float, float],
    residues: set[int] | None,
) -> str:
    cx, cy, cz = center
    hx, hy, hz = size[0] / 2.0, size[1] / 2.0, size[2] / 2.0
    x0, x1 = cx - hx, cx + hx
    y0, y1 = cy - hy, cy + hy
    z0, z1 = cz - hz, cz + hz
    resi_block = ""
    if residues:
        resi_expr = "+".join(str(r) for r in sorted(residues))
        resi_block = (
            f"select site_residues, receptor and resi {resi_expr}\n"
            "show sticks, site_residues\n"
            "color orange, site_residues and elem C\n"
        )
    return (
        f"load {receptor_rel}, receptor\n"
        "hide everything\n"
        "show cartoon, receptor\n"
        "color slate, receptor\n"
        "select cofactors, receptor and resn ATP+ADP+GTP+GDP+MG+ZN\n"
        "show sticks, cofactors and not resn MG+ZN\n"
        "show spheres, cofactors and resn MG+ZN\n"
        "set sphere_scale, 0.35, cofactors\n"
        f"{resi_block}"
        "python\n"
        "from pymol import cmd\n"
        "from pymol.cgo import BEGIN, COLOR, END, LINES, VERTEX\n"
        f"x0, x1, y0, y1, z0, z1 = {x0:.3f}, {x1:.3f}, {y0:.3f}, {y1:.3f}, {z0:.3f}, {z1:.3f}\n"
        "edges = [\n"
        "  ((x0,y0,z0),(x1,y0,z0)), ((x0,y1,z0),(x1,y1,z0)), ((x0,y0,z1),(x1,y0,z1)), ((x0,y1,z1),(x1,y1,z1)),\n"
        "  ((x0,y0,z0),(x0,y1,z0)), ((x1,y0,z0),(x1,y1,z0)), ((x0,y0,z1),(x0,y1,z1)), ((x1,y0,z1),(x1,y1,z1)),\n"
        "  ((x0,y0,z0),(x0,y0,z1)), ((x1,y0,z0),(x1,y0,z1)), ((x0,y1,z0),(x0,y1,z1)), ((x1,y1,z0),(x1,y1,z1)),\n"
        "]\n"
        "obj = [BEGIN, LINES, COLOR, 0.1, 0.8, 0.2]\n"
        "for a, b in edges:\n"
        "    obj.extend([VERTEX, *a, VERTEX, *b])\n"
        "obj.append(END)\n"
        "cmd.load_cgo(obj, 'docking_box')\n"
        "python end\n"
        "zoom docking_box, 6\n"
    )


def parse_box_conf(box_conf: Path) -> dict[str, str]:
    """Read KEY=VALUE parameters from a site box.conf file."""
    out: dict[str, str] = {}
    for line in box_conf.read_text(encoding="utf-8").splitlines():
        text = line.strip()
        if not text or text.startswith("#") or "=" not in text:
            continue
        key, val = text.split("=", 1)
        out[key.strip()] = val.strip().strip('"').strip("'")
    return out


def define_box(
    *,
    root: str | Path | None = None,
    state: str,
    variant: str = "WT",
    site: str = "pocket",
    receptor: str | Path | None = None,
    residues: str | None = None,
    chain: str | None = None,
    autobox_ligand: str | Path | None = None,
    whole: bool = False,
    center: tuple[float, float, float] | None = None,
    size: tuple[float, float, float] | None = None,
    pad: float | None = None,
    keep_resnames: list[str] | None = None,
    templates: list[str] | None = None,
    force: bool = False,
) -> dict[str, object]:
    """Prepare receptor (if needed) and write box.conf, box_report.csv, and PyMOL view."""
    state_name = _canonical_state(state)
    var_name = _validate_tag(variant, "variant")
    site_name = _validate_tag(site, "site")
    project_root = resolve_project_root(root)

    rec_info = prepare_receptor(
        root=project_root,
        state=state_name,
        variant=var_name,
        receptor=receptor,
        chain=chain,
        keep_resnames=keep_resnames,
        templates=templates,
        force=force,
    )
    receptor_pdbqt = Path(str(rec_info["receptor_pdbqt"]))

    site_dir = project_root / "data" / state_name / "screening" / var_name / "sites" / site_name
    view_dir = site_dir / "view"
    view_dir.mkdir(parents=True, exist_ok=True)

    stage_log = StageLog(site_dir, "SCREEN_BOX_DONE")
    if stage_log.exists() and not force:
        print(f"[SKIP] Site box '{state_name}/{var_name}/{site_name}' already verified.")
        return {
            "site_dir": str(site_dir),
            "box_conf": str(site_dir / "box.conf"),
            "receptor_pdbqt": str(receptor_pdbqt),
            "skipped": True,
        }

    mode_count = sum(
        bool(x)
        for x in (residues is not None, autobox_ligand is not None, whole, center is not None)
    )
    if mode_count != 1:
        raise ValueError(
            "Specify exactly one box mode: --residues, --autobox-ligand, --whole, or --center."
        )

    parsed_res: set[int] | None = None
    if residues is not None:
        parsed_res = _parse_residue_list(residues)
        coords = _extract_coords_from_pdb_or_pdbqt(
            receptor_pdbqt, residues=parsed_res, chain=chain, heavy_only=False
        )
        cx, cy, cz = _bounding_box(coords)[0]
        sx, sy, sz = size if size is not None else (30.0, 30.0, 30.0)
        mode_label = f"residues:{residues}"
    elif autobox_ligand is not None:
        lig_path = Path(autobox_ligand).resolve()
        if not lig_path.is_file():
            raise FileNotFoundError(f"Autobox ligand file not found: {lig_path}")
        if lig_path.suffix.lower() in {".sdf", ".sd"}:
            coords = _extract_coords_from_sdf(lig_path)
        else:
            coords = _extract_coords_from_pdb_or_pdbqt(lig_path, heavy_only=True)
        (cx, cy, cz), (dx, dy, dz) = _bounding_box(coords)
        margin = 4.0 if pad is None else float(pad)
        sx = max(16.0, math.ceil((dx + 2.0 * margin) * 1000.0) / 1000.0)
        sy = max(16.0, math.ceil((dy + 2.0 * margin) * 1000.0) / 1000.0)
        sz = max(16.0, math.ceil((dz + 2.0 * margin) * 1000.0) / 1000.0)
        if size is not None:
            sx, sy, sz = size
        mode_label = f"autobox:{lig_path.name}"
    elif whole:
        coords = _extract_coords_from_pdb_or_pdbqt(receptor_pdbqt, heavy_only=True)
        (cx, cy, cz), (dx, dy, dz) = _bounding_box(coords)
        margin = 10.0 if pad is None else float(pad)
        sx = math.ceil((dx + 2.0 * margin) * 1000.0) / 1000.0
        sy = math.ceil((dy + 2.0 * margin) * 1000.0) / 1000.0
        sz = math.ceil((dz + 2.0 * margin) * 1000.0) / 1000.0
        mode_label = f"whole:pad={margin}"
    else:
        assert center is not None
        cx, cy, cz = center
        sx, sy, sz = size if size is not None else (24.0, 24.0, 24.0)
        mode_label = "explicit_center"

    conf_text = (
        f'STATE="{state_name}"\n'
        f'VARIANT="{var_name}"\n'
        f'SITE="{site_name}"\n'
        f'MODE="{mode_label}"\n'
        f"CENTER_X={cx:.3f}\n"
        f"CENTER_Y={cy:.3f}\n"
        f"CENTER_Z={cz:.3f}\n"
        f"SIZE_X={sx:.3f}\n"
        f"SIZE_Y={sy:.3f}\n"
        f"SIZE_Z={sz:.3f}\n"
    )
    _atomic_write_text(site_dir / "box.conf", conf_text)
    _atomic_write_csv(
        site_dir / "box_report.csv",
        [
            "state",
            "variant",
            "site",
            "mode",
            "center_x",
            "center_y",
            "center_z",
            "size_x",
            "size_y",
            "size_z",
            "volume_a3",
        ],
        [
            {
                "state": state_name,
                "variant": var_name,
                "site": site_name,
                "mode": mode_label,
                "center_x": f"{cx:.3f}",
                "center_y": f"{cy:.3f}",
                "center_z": f"{cz:.3f}",
                "size_x": f"{sx:.3f}",
                "size_y": f"{sy:.3f}",
                "size_z": f"{sz:.3f}",
                "volume_a3": f"{sx * sy * sz:.1f}",
            }
        ],
    )

    pml_text = _build_site_pml(
        receptor_rel="../../../receptor/receptor.pdb",
        center=(cx, cy, cz),
        size=(sx, sy, sz),
        residues=parsed_res,
    )
    _atomic_write_text(view_dir / "site.pml", pml_text)

    stage_log.write_text(
        f"state: {state_name}\n"
        f"variant: {var_name}\n"
        f"site: {site_name}\n"
        f"mode: {mode_label}\n"
        f"center: {cx:.3f},{cy:.3f},{cz:.3f}\n"
        f"size: {sx:.3f},{sy:.3f},{sz:.3f}\n"
    )
    print(
        f"[OK] Site box '{state_name}/{var_name}/{site_name}': "
        f"center=({cx:.3f}, {cy:.3f}, {cz:.3f}), size=({sx:.1f}, {sy:.1f}, {sz:.1f}) A -> {site_dir}"
    )
    return {
        "site_dir": str(site_dir),
        "box_conf": str(site_dir / "box.conf"),
        "receptor_pdbqt": str(receptor_pdbqt),
        "center": (cx, cy, cz),
        "size": (sx, sy, sz),
        "skipped": False,
    }
