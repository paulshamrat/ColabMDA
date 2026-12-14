"""Library-agnostic and ZINC20-aware small-molecule dataset ingestion and normalization.

All dataset sources (local files, directories, archives, direct URLs, ZINC20 tranche
manifests, or optional public presets) converge to the exact same native output tree:

    <project>/data/libraries/<name>/
        raw/
            source.csv
            ... (downloaded raw files when fetched remotely)
        normalized/
            ligands.smi          # <canonical_isomeric_smiles>\t<compound_id>
            id_map.csv           # full vendor / purchasability / alias provenance
            rejected.csv         # rejected records with explicit reason codes
            summary.csv          # stage counts and settings
            ligands_3d.sdf.gz    # optional, written when --keep-3d on 3D SDF inputs

Completion is verified in mirrored `<project>/logs/libraries/<name>/screen_dataset.log`
via `StageLog` (Zero-JSON, Zero-TSV, and no `*_DONE` flags inside `data/`).
"""

from __future__ import annotations

import csv
import gzip
import hashlib
import io
import json
import os
import re
import tarfile
import tempfile
import time
import urllib.error
import urllib.parse
import urllib.request
import zipfile
from collections.abc import Iterator
from dataclasses import dataclass
from pathlib import Path

from colabmda.core.logs import StageLog
from colabmda.core.project import resolve_project_root

DEFAULT_ALLOWED_ELEMENTS = frozenset({"B", "Br", "C", "Cl", "F", "H", "I", "N", "O", "P", "S"})
METAL_ATOMIC_NUMS = frozenset(
    {
        3,
        4,
        11,
        12,
        13,
        19,
        20,
        21,
        22,
        23,
        24,
        25,
        26,
        27,
        28,
        29,
        30,
        31,
        37,
        38,
        39,
        40,
        41,
        42,
        43,
        44,
        45,
        46,
        47,
        48,
        49,
        50,
        55,
        56,
        57,
        72,
        73,
        74,
        75,
        76,
        77,
        78,
        79,
        80,
        81,
        82,
        83,
        87,
        88,
    }
)
PURCHASABILITY_TIERS = (
    "in_stock",
    "make_on_demand",
    "approved_drug",
    "reference",
    "unknown",
)
SALT_MODES = ("largest-organic", "reject-multi", "keep")
DEDUP_MODES = ("canonical-smiles", "inchikey-14", "none")

_SMILES_HEADERS = frozenset(
    {
        "smiles",
        "smile",
        "smi",
        "canonical_smiles",
        "isomeric_smiles",
        "clean_smiles",
        "mol_smiles",
    }
)
_ID_HEADERS = frozenset(
    {
        "id",
        "compound_id",
        "ligand_id",
        "zinc_id",
        "chembl_id",
        "cid",
        "name",
        "catalog_id",
        "vendor_id",
        "molecule_chembl_id",
        "source_id",
    }
)

PRESETS: dict[str, dict[str, str]] = {
    "smoke": {
        "kind": "builtin_smoke",
        "vendor": "smoke",
        "purchasability": "reference",
        "description": "Offline 15-molecule edge-case set for CI and software tests",
    },
    "chembridge": {
        "kind": "direct_url",
        "url": "https://files.docking.org/catalogs/source/chbre.src.txt",
        "vendor": "chembridge",
        "purchasability": "in_stock",
        "description": "ChemBridge commercial catalog via files.docking.org",
    },
    "chemdiv": {
        "kind": "direct_url",
        "url": "https://files.docking.org/catalogs/source/cdiv.src.txt",
        "vendor": "chemdiv",
        "purchasability": "in_stock",
        "description": "ChemDiv commercial catalog via files.docking.org",
    },
    "enamine": {
        "kind": "direct_url",
        "url": "https://files.docking.org/catalogs/source/enamine.src.txt",
        "vendor": "enamine",
        "purchasability": "in_stock",
        "description": "Enamine commercial catalog via files.docking.org",
    },
    "fda": {
        "kind": "fda_drugsfda",
        "url": "https://www.fda.gov/media/89850/download?attachment=",
        "vendor": "fda",
        "purchasability": "approved_drug",
        "description": "Official Drugs@FDA ZIP resolved via PubChem",
    },
}

SMOKE_RECORDS: tuple[tuple[str, str, str, str], ...] = (
    ("Cn1cnc2c1c(=O)n(C)c(=O)n2C", "caffeine", "smoke", "approved_drug"),
    ("CC(=O)Oc1ccccc1C(=O)O", "aspirin", "smoke", "approved_drug"),
    (
        "Cc1ccc(NC(=O)c2ccc(CN3CCN(C)CC3)cc2)cc1Nc1nccc(-c2cccnc2)n1",
        "imatinib",
        "smoke",
        "approved_drug",
    ),
    ("COCCOc1cc2ncnc(Nc3cccc(C#C)c3)c2cc1OCCOC", "erlotinib", "smoke", "approved_drug"),
    (
        "C=CC(=O)N1CCN(c2nc(=O)n(-c3c(C)ccnc3C(C)C)c3nc(-c4c(O)cccc4F)c(F)cc23)[C@H](C)C1",
        "sotorasib",
        "smoke",
        "approved_drug",
    ),
    ("COc1cc2ncnc(Nc3ccc(F)c(Cl)c3)c2cc1OCCCN1CCOCC1", "gefitinib", "smoke", "approved_drug"),
    ("CC(C)Cc1ccc(C(C)C(=O)O)cc1", "ibuprofen_racemic", "smoke", "approved_drug"),
    (
        "Cc1ccc(NC(=O)c2ccc(CN3CCN(C)CC3)cc2)cc1Nc1nccc(-c2cccnc2)n1.CS(=O)(=O)O",
        "imatinib_mesylate",
        "smoke_alt",
        "approved_drug",
    ),
    (
        "CC(C)C[C@H](NC(=O)[C@H](Cc1ccccc1)NC(=O)c1cnccn1)B(O)O",
        "bortezomib",
        "smoke",
        "approved_drug",
    ),
    ("CC(=O)Oc1ccccc1C(=O)[O-].[Na+]", "aspirin_sodium", "smoke_salt", "approved_drug"),
    ("O=C1NC(=S)SC1=Cc1ccccc1", "rhodanine_pains", "smoke", "in_stock"),
    ("CCCCCCCCCCCCCCCC(=O)OCC(O)CO", "flexible_lipid", "smoke", "in_stock"),
    ("Cc1ccc(C(=O)Nc2cccc(C(F)(F)F)c2)cc1", "lead_amide_01", "smoke", "in_stock"),
    ("COc1ccc(C(=O)NCc2ccncc2)cc1", "lead_amide_02", "smoke", "in_stock"),
    ("not_a_valid_smiles!!!", "broken_record", "smoke", "unknown"),
)

_SAFE_ID_RE = re.compile(r"[^A-Za-z0-9_.:-]+")
_NAME_RE = re.compile(r"^[A-Za-z0-9][A-Za-z0-9_-]*$")
_TRANCHE_RE = re.compile(r"(?:^|[/._-])([A-K][A-K][A-Z]{2,4})(?:[._-]|$)")
_URL_RE = re.compile(r"https?://[^\s'\"<>]+")


@dataclass(frozen=True)
class RawMolecule:
    """One parsed input record prior to chemical normalization."""

    source_id: str
    smiles: str
    vendor: str
    purchasability: str
    tranche: str
    source_file: str
    source_record: int
    mol_block: str | None = None
    has_3d: bool = False


def safe_id(raw: str, max_len: int = 100) -> str:
    """Sanitize an external catalog or molecule identifier for filenames and SDF tags."""
    cleaned = _SAFE_ID_RE.sub("_", str(raw).strip()).strip("_.")
    if not cleaned:
        return "unnamed"
    return cleaned[:max_len]


def validate_library_name(name: str) -> str:
    """Validate a dataset name used under data/libraries/<name>/."""
    text = str(name).strip()
    if not _NAME_RE.fullmatch(text):
        raise ValueError(
            f"Invalid dataset name '{name}'. Use letters, digits, underscores, or hyphens."
        )
    return text


def infer_tranche(text: str) -> str:
    """Extract a ZINC20 tranche code (e.g., BAAB, EAAB) from a filename or URL if present."""
    match = _TRANCHE_RE.search(str(text))
    return match.group(1) if match else ""


def infer_vendor_and_tier(
    source_hint: str,
    vendor: str | None = None,
    purchasability: str | None = None,
) -> tuple[str, str]:
    """Infer vendor and purchasability tier from explicit overrides or source hints."""
    low = str(source_hint).lower()
    inferred_vendor = vendor
    if not inferred_vendor:
        for key, label in (
            ("enamine", "enamine"),
            ("chbre", "chembridge"),
            ("chembridge", "chembridge"),
            ("cdiv", "chemdiv"),
            ("chemdiv", "chemdiv"),
            ("lifechem", "lifechem"),
            ("molport", "molport"),
            ("specs", "specs"),
            ("wuxi", "wuxi"),
            ("zinc", "zinc20"),
            ("docking.org/2d", "zinc20"),
            ("docking.org/3d", "zinc20"),
            ("fda", "fda"),
            ("chembl", "chembl"),
        ):
            if key in low:
                inferred_vendor = label
                break
        else:
            inferred_vendor = "custom"

    inferred_tier = purchasability
    if not inferred_tier:
        if "fda" in low or "approved" in low:
            inferred_tier = "approved_drug"
        elif "wait" in low or "real" in low or "demand" in low:
            inferred_tier = "make_on_demand"
        elif any(
            tok in low for tok in ("in-stock", "instock", "in_stock", "chbre", "cdiv", "enamine")
        ):
            inferred_tier = "in_stock"
        else:
            inferred_tier = "unknown"

    if inferred_tier not in PURCHASABILITY_TIERS:
        raise ValueError(
            f"Unsupported purchasability '{inferred_tier}'. Choose from: {PURCHASABILITY_TIERS}"
        )
    return inferred_vendor, inferred_tier


def _sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def _atomic_write_text(path: Path, text: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(
        "w", encoding="utf-8", dir=path.parent, delete=False, prefix=f".{path.name}.", suffix=".tmp"
    ) as stream:
        tmp_path = Path(stream.name)
        stream.write(text)
        stream.flush()
        os.fsync(stream.fileno())
    try:
        tmp_path.replace(path)
    finally:
        tmp_path.unlink(missing_ok=True)


def _atomic_write_csv(path: Path, fieldnames: list[str], rows: list[dict[str, object]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(
        "w",
        encoding="utf-8",
        newline="",
        dir=path.parent,
        delete=False,
        prefix=f".{path.name}.",
        suffix=".tmp",
    ) as stream:
        tmp_path = Path(stream.name)
        writer = csv.DictWriter(stream, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)
        stream.flush()
        os.fsync(stream.fileno())
    try:
        tmp_path.replace(path)
    finally:
        tmp_path.unlink(missing_ok=True)


def parse_manifest_urls(manifest_path: Path) -> list[str]:
    """Extract unique HTTP(S) download URLs from a ZINC20 .uri, .wget, or .curl file."""
    urls: list[str] = []
    seen: set[str] = set()
    for raw_line in manifest_path.read_text(encoding="utf-8", errors="replace").splitlines():
        line = raw_line.strip()
        if not line or line.startswith("#"):
            continue
        for match in _URL_RE.findall(line):
            cleaned = match.rstrip(";,)")
            if cleaned not in seen:
                seen.add(cleaned)
                urls.append(cleaned)
    return urls


def _download_atomic(
    url: str, dest: Path, force: bool = False, timeout: int = 120
) -> tuple[Path, str]:
    """Stream-download a remote URL atomically via a .part file and return (path, sha256)."""
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.is_file() and dest.stat().st_size > 0 and not force:
        return dest, _sha256_file(dest)

    part = dest.with_name(f".{dest.name}.part")
    digest = hashlib.sha256()
    req = urllib.request.Request(url, headers={"User-Agent": "ColabMDA/screen"})
    try:
        with urllib.request.urlopen(req, timeout=timeout) as response, part.open("wb") as out:
            while True:
                block = response.read(1024 * 1024)
                if not block:
                    break
                digest.update(block)
                out.write(block)
            out.flush()
            os.fsync(out.fileno())
        part.replace(dest)
    finally:
        part.unlink(missing_ok=True)
    return dest, digest.hexdigest()


def _url_filename(url: str, fallback_idx: int) -> str:
    parsed = urllib.parse.urlparse(url)
    base = Path(parsed.path).name
    if not base or base in {"download", "index.html"}:
        return f"source_{fallback_idx:04d}.dat"
    return safe_id(base, max_len=120)


def _open_text_maybe_gz(path: Path):
    if path.suffix.lower() == ".gz":
        return gzip.open(path, "rt", encoding="utf-8", errors="replace")
    return path.open("r", encoding="utf-8", errors="replace")


def _detect_columns(
    headers: list[str],
    smiles_col: str | None,
    id_col: str | None,
) -> tuple[str, str | None]:
    lower_map = {h.strip().lower(): h for h in headers}
    if smiles_col:
        if smiles_col in headers:
            smi_key = smiles_col
        elif smiles_col.lower() in lower_map:
            smi_key = lower_map[smiles_col.lower()]
        else:
            raise ValueError(f"SMILES column '{smiles_col}' not found in headers: {headers}")
    else:
        smi_key = next((lower_map[h] for h in _SMILES_HEADERS if h in lower_map), "")
        if not smi_key:
            raise ValueError(
                f"Could not auto-detect SMILES column from headers {headers}. Pass --smiles-col."
            )

    if id_col:
        if id_col in headers:
            id_key = id_col
        elif id_col.lower() in lower_map:
            id_key = lower_map[id_col.lower()]
        else:
            raise ValueError(f"ID column '{id_col}' not found in headers: {headers}")
    else:
        id_key = next((lower_map[h] for h in _ID_HEADERS if h in lower_map), None)
    return smi_key, id_key


def _has_3d_coords(mol) -> bool:
    if mol is None or mol.GetNumConformers() == 0:
        return False
    conf = mol.GetConformer()
    if not conf.Is3D():
        zs = [abs(conf.GetAtomPosition(i).z) for i in range(mol.GetNumAtoms())]
        return any(z > 1e-4 for z in zs)
    return True


def _iter_sdf_stream(
    stream,
    *,
    source_name: str,
    vendor: str,
    purchasability: str,
    tranche: str,
    id_prop: str | None,
    keep_3d: bool,
) -> Iterator[RawMolecule]:
    from rdkit import Chem

    supplier = Chem.ForwardSDMolSupplier(stream, sanitize=False, removeHs=False)
    for idx, mol in enumerate(supplier, start=1):
        if mol is None:
            yield RawMolecule(
                source_id=f"rec_{idx:06d}",
                smiles="",
                vendor=vendor,
                purchasability=purchasability,
                tranche=tranche,
                source_file=source_name,
                source_record=idx,
            )
            continue
        raw_id = ""
        if id_prop and mol.HasProp(id_prop):
            raw_id = mol.GetProp(id_prop).strip()
        if not raw_id and mol.HasProp("_Name"):
            raw_id = mol.GetProp("_Name").strip()
        if not raw_id:
            for prop in ("zinc_id", "ZINC_ID", "compound_id", "catalog_id", "ID", "Name"):
                if mol.HasProp(prop) and mol.GetProp(prop).strip():
                    raw_id = mol.GetProp(prop).strip()
                    break
        if not raw_id:
            raw_id = f"rec_{idx:06d}"

        mol_has_3d = _has_3d_coords(mol)
        mol_block = Chem.MolToMolBlock(mol) if (keep_3d and mol_has_3d) else None
        try:
            mol_copy = Chem.Mol(mol)
            Chem.SanitizeMol(mol_copy)
            smiles = Chem.MolToSmiles(mol_copy, isomericSmiles=True)
        except Exception:
            smiles = ""
        yield RawMolecule(
            source_id=raw_id,
            smiles=smiles,
            vendor=vendor,
            purchasability=purchasability,
            tranche=tranche,
            source_file=source_name,
            source_record=idx,
            mol_block=mol_block,
            has_3d=mol_has_3d,
        )


def _iter_file_records(
    path: Path,
    *,
    vendor: str,
    purchasability: str,
    tranche: str,
    smiles_col: str | None = None,
    id_col: str | None = None,
    id_prop: str | None = None,
    keep_3d: bool = False,
) -> Iterator[RawMolecule]:
    """Stream raw molecule records from any supported single file, directory, or archive."""
    if path.is_dir():
        for child in sorted(path.rglob("*")):
            if child.is_file() and not child.name.startswith("."):
                yield from _iter_file_records(
                    child,
                    vendor=vendor,
                    purchasability=purchasability,
                    tranche=tranche or infer_tranche(child.name),
                    smiles_col=smiles_col,
                    id_col=id_col,
                    id_prop=id_prop,
                    keep_3d=keep_3d,
                )
        return

    name_lower = path.name.lower()
    file_tranche = tranche or infer_tranche(path.name)

    if name_lower.endswith((".tar.gz", ".tgz", ".tar")):
        with tarfile.open(path, "r:*") as tf:
            for member in tf.getmembers():
                if not member.isfile():
                    continue
                extracted = tf.extractfile(member)
                if extracted is None:
                    continue
                if member.name.lower().endswith(".sdf"):
                    yield from _iter_sdf_stream(
                        extracted,
                        source_name=f"{path.name}:{member.name}",
                        vendor=vendor,
                        purchasability=purchasability,
                        tranche=file_tranche or infer_tranche(member.name),
                        id_prop=id_prop,
                        keep_3d=keep_3d,
                    )
                elif member.name.lower().endswith(".sdf.gz"):
                    with gzip.GzipFile(fileobj=extracted) as gz:
                        yield from _iter_sdf_stream(
                            gz,
                            source_name=f"{path.name}:{member.name}",
                            vendor=vendor,
                            purchasability=purchasability,
                            tranche=file_tranche or infer_tranche(member.name),
                            id_prop=id_prop,
                            keep_3d=keep_3d,
                        )
        return

    if name_lower.endswith(".zip"):
        with zipfile.ZipFile(path, "r") as zf:
            for member_name in sorted(zf.namelist()):
                if member_name.endswith("/"):
                    continue
                if member_name.lower().endswith(".sdf"):
                    with zf.open(member_name, "r") as stream:
                        yield from _iter_sdf_stream(
                            stream,
                            source_name=f"{path.name}:{member_name}",
                            vendor=vendor,
                            purchasability=purchasability,
                            tranche=file_tranche or infer_tranche(member_name),
                            id_prop=id_prop,
                            keep_3d=keep_3d,
                        )
        return

    if name_lower.endswith((".sdf", ".sdf.gz", ".sd", ".sd.gz")):
        if name_lower.endswith(".gz"):
            with gzip.open(path, "rb") as stream:
                yield from _iter_sdf_stream(
                    stream,
                    source_name=path.name,
                    vendor=vendor,
                    purchasability=purchasability,
                    tranche=file_tranche,
                    id_prop=id_prop,
                    keep_3d=keep_3d,
                )
        else:
            with path.open("rb") as stream:
                yield from _iter_sdf_stream(
                    stream,
                    source_name=path.name,
                    vendor=vendor,
                    purchasability=purchasability,
                    tranche=file_tranche,
                    id_prop=id_prop,
                    keep_3d=keep_3d,
                )
        return

    if name_lower.endswith((".mol2", ".mol2.gz")):
        from rdkit import Chem

        with _open_text_maybe_gz(path) as handle:
            content = handle.read()
        blocks = content.split("@<TRIPOS>MOLECULE")
        for idx, block in enumerate(blocks[1:], start=1):
            full_block = "@<TRIPOS>MOLECULE" + block
            lines = [ln.strip() for ln in block.splitlines()]
            raw_id = lines[1] if len(lines) > 1 and lines[1] else f"rec_{idx:06d}"
            mol = Chem.MolFromMol2Block(full_block, sanitize=True, removeHs=False)
            smiles = Chem.MolToSmiles(mol, isomericSmiles=True) if mol is not None else ""
            mol_has_3d = _has_3d_coords(mol)
            mol_block = Chem.MolToMolBlock(mol) if (mol and keep_3d and mol_has_3d) else None
            yield RawMolecule(
                source_id=raw_id,
                smiles=smiles,
                vendor=vendor,
                purchasability=purchasability,
                tranche=file_tranche,
                source_file=path.name,
                source_record=idx,
                mol_block=mol_block,
                has_3d=mol_has_3d,
            )
        return

    if name_lower.endswith((".csv", ".csv.gz", ".tsv", ".tsv.gz")):
        delimiter = "\t" if ".tsv" in name_lower else ","
        with _open_text_maybe_gz(path) as handle:
            reader = csv.DictReader(handle, delimiter=delimiter)
            if not reader.fieldnames:
                return
            smi_key, id_key = _detect_columns(list(reader.fieldnames), smiles_col, id_col)
            for idx, row in enumerate(reader, start=1):
                smi = (row.get(smi_key) or "").strip()
                raw_id = (row.get(id_key) or "").strip() if id_key else ""
                if not raw_id:
                    raw_id = f"rec_{idx:06d}"
                yield RawMolecule(
                    source_id=raw_id,
                    smiles=smi,
                    vendor=(row.get("vendor") or "").strip() or vendor,
                    purchasability=(row.get("purchasability") or "").strip() or purchasability,
                    tranche=(row.get("tranche") or "").strip() or file_tranche,
                    source_file=path.name,
                    source_record=idx,
                )
        return

    with _open_text_maybe_gz(path) as handle:
        for idx, raw_line in enumerate(handle, start=1):
            line = raw_line.strip()
            if not line or line.startswith("#"):
                continue
            parts = line.split()
            if idx == 1 and parts[0].lower() in _SMILES_HEADERS:
                continue
            smi = parts[0]
            raw_id = parts[1] if len(parts) >= 2 else f"rec_{idx:06d}"
            yield RawMolecule(
                source_id=raw_id,
                smiles=smi,
                vendor=vendor,
                purchasability=purchasability,
                tranche=file_tranche,
                source_file=path.name,
                source_record=idx,
            )


def _resolve_fda_zip_to_records(
    zip_path: Path,
    cache_csv: Path,
    *,
    limit: int | None = None,
    pace_seconds: float = 0.25,
) -> Iterator[RawMolecule]:
    """Extract unique Drugs@FDA active ingredients and resolve SMILES via PubChem."""
    cached: dict[str, tuple[str, str]] = {}
    if cache_csv.is_file():
        with cache_csv.open("r", encoding="utf-8") as handle:
            for row in csv.DictReader(handle):
                cached[row["ingredient"]] = (row["status"], row["smiles"])

    ingredients: list[str] = []
    seen_ing: set[str] = set()
    with zipfile.ZipFile(zip_path, "r") as zf:
        products_name = next(
            (n for n in zf.namelist() if Path(n).name.lower() == "products.txt"), None
        )
        if not products_name:
            raise ValueError(f"Products.txt not found inside Drugs@FDA archive: {zip_path}")
        with zf.open(products_name, "r") as raw:
            text_stream = io.TextIOWrapper(raw, encoding="utf-8", errors="replace")
            reader = csv.DictReader(text_stream, delimiter="\t")
            for row in reader:
                field = (row.get("ActiveIngredient") or "").strip()
                for part in field.split(";"):
                    name = " ".join(part.strip().split())
                    if name and name.upper() not in seen_ing:
                        seen_ing.add(name.upper())
                        ingredients.append(name)

    if limit is not None:
        ingredients = ingredients[:limit]

    resolved_rows: list[dict[str, object]] = []
    for idx, ingredient in enumerate(ingredients, start=1):
        if ingredient in cached:
            status, smiles = cached[ingredient]
        else:
            status, smiles = "unresolved", ""
            encoded = urllib.parse.quote(ingredient, safe="")
            url = (
                f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/{encoded}/"
                "property/IsomericSMILES/JSON"
            )
            for attempt in range(4):
                try:
                    req = urllib.request.Request(url, headers={"User-Agent": "ColabMDA/screen"})
                    with urllib.request.urlopen(req, timeout=30) as resp:
                        payload = json.loads(resp.read().decode("utf-8"))
                    props = payload.get("PropertyTable", {}).get("Properties", [])
                    if props:
                        smiles = (
                            props[0].get("IsomericSMILES")
                            or props[0].get("ConnectivitySMILES")
                            or ""
                        ).strip()
                        if smiles:
                            status = "resolved"
                    break
                except urllib.error.HTTPError as exc:
                    if exc.code == 404:
                        status = "pubchem_not_found"
                        break
                    time.sleep(pace_seconds * (2**attempt))
                except Exception:
                    time.sleep(pace_seconds * (2**attempt))
            time.sleep(pace_seconds)
            cached[ingredient] = (status, smiles)

        resolved_rows.append(
            {
                "source_id": f"fda_{idx:05d}",
                "ingredient": ingredient,
                "status": status,
                "smiles": smiles,
            }
        )
        yield RawMolecule(
            source_id=f"fda_{idx:05d}",
            smiles=smiles,
            vendor="fda",
            purchasability="approved_drug",
            tranche="",
            source_file=zip_path.name,
            source_record=idx,
        )

    _atomic_write_csv(
        cache_csv,
        ["source_id", "ingredient", "status", "smiles"],
        resolved_rows,
    )


def _has_unspecified_stereo(mol) -> bool:
    from rdkit import Chem

    centers = Chem.FindMolChiralCenters(mol, includeUnassigned=True)
    if any(chirality == "?" for _, chirality in centers):
        return True
    for bond in mol.GetBonds():
        if bond.GetBondType() == Chem.BondType.DOUBLE and bond.GetStereo() in (
            Chem.BondStereo.STEREOANY,
            Chem.BondStereo.STEREONONE,
        ):
            begin_nbrs = [
                n for n in bond.GetBeginAtom().GetNeighbors() if n.GetIdx() != bond.GetEndAtomIdx()
            ]
            end_nbrs = [
                n for n in bond.GetEndAtom().GetNeighbors() if n.GetIdx() != bond.GetBeginAtomIdx()
            ]
            if len(begin_nbrs) >= 1 and len(end_nbrs) >= 1 and not bond.IsInRing():
                ranks = list(Chem.CanonicalRankAtoms(mol, breakTies=False))
                b_ranks = [ranks[n.GetIdx()] for n in begin_nbrs]
                e_ranks = [ranks[n.GetIdx()] for n in end_nbrs]
                if (len(b_ranks) == 1 or len(set(b_ranks)) > 1) and (
                    len(e_ranks) == 1 or len(set(e_ranks)) > 1
                ):
                    return True
    return False


def _normalize_molecule(
    record: RawMolecule,
    *,
    salt_mode: str,
    allowed_elements: frozenset[str],
    max_heavy_atoms: int,
    keep_3d: bool,
    uncharge: bool = True,
):
    """Parse, clean salts/fragments, check elements, and canonicalize one molecule."""
    from rdkit import Chem
    from rdkit.Chem.inchi import MolToInchiKey
    from rdkit.Chem.MolStandardize import rdMolStandardize

    if not record.smiles and not record.mol_block:
        return "", "", False, [], None, "empty_smiles"

    if keep_3d and record.mol_block:
        mol = Chem.MolFromMolBlock(record.mol_block, sanitize=True, removeHs=False)
    else:
        mol = Chem.MolFromSmiles(record.smiles)

    if mol is None:
        return "", "", False, [], None, "invalid_smiles"

    notes: list[str] = []
    frags = Chem.GetMolFrags(mol, asMols=True, sanitizeFrags=True)
    if len(frags) > 1:
        if salt_mode == "reject-multi":
            return "", "", False, [], None, "multi_fragment"
        if salt_mode == "largest-organic":
            organic = [f for f in frags if any(atom.GetAtomicNum() == 6 for atom in f.GetAtoms())]
            if not organic:
                return "", "", False, [], None, "no_organic_fragment"
            organic.sort(
                key=lambda f: (f.GetNumHeavyAtoms(), len(Chem.MolToSmiles(f, isomericSmiles=True))),
                reverse=True,
            )
            chosen = organic[0]
            stripped_metals: set[str] = set()
            for frag in frags:
                if frag is chosen:
                    continue
                for atom in frag.GetAtoms():
                    if atom.GetAtomicNum() in METAL_ATOMIC_NUMS:
                        stripped_metals.add(atom.GetSymbol())
            notes.append("largest_organic_fragment")
            if stripped_metals:
                notes.append("metal_stripped:" + "+".join(sorted(stripped_metals)))
            mol = chosen
            if uncharge and not keep_3d:
                mol = rdMolStandardize.Uncharger().uncharge(mol)

    mol_no_h = Chem.RemoveHs(mol)
    heavy_count = mol_no_h.GetNumHeavyAtoms()
    if heavy_count == 0:
        return "", "", False, notes, None, "no_heavy_atoms"
    if heavy_count > max_heavy_atoms:
        return "", "", False, notes, None, f"heavy_atoms_gt_{max_heavy_atoms}"

    bad_elements = sorted(
        {atom.GetSymbol() for atom in mol.GetAtoms() if atom.GetSymbol() not in allowed_elements}
    )
    if bad_elements:
        return "", "", False, notes, None, "unsupported_element:" + "+".join(bad_elements)

    canonical_smiles = Chem.MolToSmiles(mol_no_h, isomericSmiles=True, canonical=True)
    unspecified_stereo = _has_unspecified_stereo(mol_no_h)
    if unspecified_stereo:
        notes.append("unspecified_stereo")

    inchikey14 = ""
    try:
        ik = MolToInchiKey(mol_no_h)
        inchikey14 = ik.split("-")[0] if ik else ""
    except Exception:
        inchikey14 = ""

    return canonical_smiles, inchikey14, unspecified_stereo, notes, mol, ""


def ingest_dataset(
    *,
    name: str,
    root: str | Path | None = None,
    inputs: list[str | Path] | None = None,
    urls: list[str] | None = None,
    manifest: str | Path | None = None,
    preset: str | None = None,
    vendor: str | None = None,
    purchasability: str | None = None,
    smiles_col: str | None = None,
    id_col: str | None = None,
    id_prop: str | None = None,
    salt_mode: str = "largest-organic",
    dedup: str = "canonical-smiles",
    allow_elements: str | None = None,
    max_heavy_atoms: int = 150,
    keep_3d: bool = False,
    uncharge: bool = True,
    limit: int | None = None,
    force: bool = False,
) -> dict[str, object]:
    """Ingest, normalize, tag, and deduplicate any small-molecule dataset on CPU."""
    from rdkit import Chem, RDLogger

    RDLogger.DisableLog("rdApp.*")

    lib_name = validate_library_name(name)
    if salt_mode not in SALT_MODES:
        raise ValueError(f"Unsupported --salt-mode '{salt_mode}'. Choose from: {SALT_MODES}")
    if dedup not in DEDUP_MODES:
        raise ValueError(f"Unsupported --dedup '{dedup}'. Choose from: {DEDUP_MODES}")
    if preset and preset not in PRESETS:
        raise ValueError(f"Unsupported --preset '{preset}'. Choose from: {sorted(PRESETS)}")

    if allow_elements:
        allowed_elements = frozenset(e.strip() for e in allow_elements.split(",") if e.strip())
    else:
        allowed_elements = DEFAULT_ALLOWED_ELEMENTS

    project_root = resolve_project_root(root)
    lib_dir = project_root / "data" / "libraries" / lib_name
    raw_dir = lib_dir / "raw"
    norm_dir = lib_dir / "normalized"
    raw_dir.mkdir(parents=True, exist_ok=True)
    norm_dir.mkdir(parents=True, exist_ok=True)

    stage_log = StageLog(lib_dir, "SCREEN_DATASET_DONE")
    if stage_log.exists() and not force:
        summary_path = norm_dir / "summary.csv"
        print(f"[SKIP] Dataset '{lib_name}' already verified ({stage_log.path}).")
        return {"library_dir": str(lib_dir), "skipped": True, "summary": str(summary_path)}

    source_rows: list[dict[str, object]] = []
    record_streams: list[Iterator[RawMolecule]] = []

    all_urls = list(urls or [])
    if manifest:
        manifest_path = Path(manifest).resolve()
        if not manifest_path.is_file():
            raise FileNotFoundError(f"Manifest file not found: {manifest_path}")
        manifest_urls = parse_manifest_urls(manifest_path)
        if not manifest_urls:
            raise ValueError(f"No HTTP(S) URLs found in manifest: {manifest_path}")
        all_urls.extend(manifest_urls)

    if preset == "smoke":
        smoke_smi = raw_dir / "smoke.smi"
        smoke_lines = [f"{smi}\t{sid}\n" for smi, sid, _, _ in SMOKE_RECORDS]
        _atomic_write_text(smoke_smi, "".join(smoke_lines))
        source_rows.append(
            {
                "source_type": "preset",
                "source": "preset:smoke",
                "local_file": smoke_smi.name,
                "sha256": _sha256_file(smoke_smi),
                "vendor": vendor or "smoke",
                "purchasability": purchasability or "reference",
                "tranche": "",
            }
        )
        record_streams.append(
            iter(
                RawMolecule(
                    source_id=sid,
                    smiles=smi,
                    vendor=vendor or vnd,
                    purchasability=purchasability or tier,
                    tranche="",
                    source_file=smoke_smi.name,
                    source_record=idx,
                )
                for idx, (smi, sid, vnd, tier) in enumerate(SMOKE_RECORDS, start=1)
            )
        )
    elif preset == "fda":
        spec = PRESETS["fda"]
        dest = raw_dir / "drugsfda.zip"
        downloaded, digest = _download_atomic(spec["url"], dest, force=force)
        source_rows.append(
            {
                "source_type": "preset_fda",
                "source": spec["url"],
                "local_file": downloaded.name,
                "sha256": digest,
                "vendor": vendor or spec["vendor"],
                "purchasability": purchasability or spec["purchasability"],
                "tranche": "",
            }
        )
        record_streams.append(
            _resolve_fda_zip_to_records(downloaded, raw_dir / "fda_resolved.csv", limit=limit)
        )
    elif preset:
        spec = PRESETS[preset]
        all_urls.insert(0, spec["url"])
        vendor = vendor or spec["vendor"]
        purchasability = purchasability or spec["purchasability"]

    for idx, url in enumerate(all_urls, start=1):
        fname = _url_filename(url, idx)
        dest = raw_dir / fname
        downloaded, digest = _download_atomic(url, dest, force=force)
        v, tier = infer_vendor_and_tier(url, vendor=vendor, purchasability=purchasability)
        tranche = infer_tranche(url) or infer_tranche(fname)
        source_rows.append(
            {
                "source_type": "url",
                "source": url,
                "local_file": downloaded.name,
                "sha256": digest,
                "vendor": v,
                "purchasability": tier,
                "tranche": tranche,
            }
        )
        record_streams.append(
            _iter_file_records(
                downloaded,
                vendor=v,
                purchasability=tier,
                tranche=tranche,
                smiles_col=smiles_col,
                id_col=id_col,
                id_prop=id_prop,
                keep_3d=keep_3d,
            )
        )

    for inp in inputs or []:
        inp_path = Path(inp).resolve()
        if not inp_path.exists():
            raise FileNotFoundError(f"Input path not found: {inp_path}")
        v, tier = infer_vendor_and_tier(str(inp_path), vendor=vendor, purchasability=purchasability)
        tranche = infer_tranche(inp_path.name)
        digest = _sha256_file(inp_path) if inp_path.is_file() else "directory"
        source_rows.append(
            {
                "source_type": "local",
                "source": str(inp_path),
                "local_file": inp_path.name,
                "sha256": digest,
                "vendor": v,
                "purchasability": tier,
                "tranche": tranche,
            }
        )
        record_streams.append(
            _iter_file_records(
                inp_path,
                vendor=v,
                purchasability=tier,
                tranche=tranche,
                smiles_col=smiles_col,
                id_col=id_col,
                id_prop=id_prop,
                keep_3d=keep_3d,
            )
        )

    if not record_streams:
        raise ValueError("Provide at least one --input, --url, --manifest, or --preset.")

    _atomic_write_csv(
        raw_dir / "source.csv",
        ["source_type", "source", "local_file", "sha256", "vendor", "purchasability", "tranche"],
        source_rows,
    )

    seen_struct: dict[str, str] = {}
    used_ids: dict[str, int] = {}
    smi_lines: list[str] = []
    id_map_rows: list[dict[str, object]] = []
    rejected_rows: list[dict[str, object]] = []
    kept_3d_mols = []

    raw_count = 0
    accepted_count = 0
    duplicate_count = 0
    rejected_count = 0
    metal_flagged_count = 0
    unspecified_stereo_count = 0

    for stream in record_streams:
        for rec in stream:
            if limit is not None and raw_count >= limit:
                break
            raw_count += 1
            canon_smi, ik14, unspec_stereo, notes, clean_mol, reject_reason = _normalize_molecule(
                rec,
                salt_mode=salt_mode,
                allowed_elements=allowed_elements,
                max_heavy_atoms=max_heavy_atoms,
                keep_3d=keep_3d,
                uncharge=uncharge,
            )
            if reject_reason:
                rejected_count += 1
                rejected_rows.append(
                    {
                        "source_file": rec.source_file,
                        "source_record": rec.source_record,
                        "source_id": rec.source_id,
                        "vendor": rec.vendor,
                        "reason": reject_reason,
                        "raw_smiles": rec.smiles[:200],
                    }
                )
                continue

            if any(n.startswith("metal_stripped:") for n in notes):
                metal_flagged_count += 1
            if unspec_stereo:
                unspecified_stereo_count += 1

            dedup_key = ""
            if dedup == "canonical-smiles":
                dedup_key = canon_smi
            elif dedup == "inchikey-14":
                dedup_key = ik14 or canon_smi

            if dedup_key and dedup_key in seen_struct:
                duplicate_count += 1
                primary_id = seen_struct[dedup_key]
                dup_notes = [*notes, f"duplicate_of:{primary_id}"]
                id_map_rows.append(
                    {
                        "compound_id": primary_id,
                        "source_id": rec.source_id,
                        "vendor": rec.vendor,
                        "purchasability": rec.purchasability,
                        "tranche": rec.tranche,
                        "source_file": rec.source_file,
                        "source_record": rec.source_record,
                        "status": "duplicate",
                        "unspecified_stereo": int(unspec_stereo),
                        "notes": ";".join(dup_notes),
                        "canonical_smiles": canon_smi,
                    }
                )
                continue

            base_cid = f"{lib_name}_{safe_id(rec.source_id, max_len=90)}"
            if base_cid in used_ids:
                used_ids[base_cid] += 1
                compound_id = f"{base_cid}__p{used_ids[base_cid]:02d}"
            else:
                used_ids[base_cid] = 1
                compound_id = base_cid

            if dedup_key:
                seen_struct[dedup_key] = compound_id

            accepted_count += 1
            smi_lines.append(f"{canon_smi}\t{compound_id}\n")
            id_map_rows.append(
                {
                    "compound_id": compound_id,
                    "source_id": rec.source_id,
                    "vendor": rec.vendor,
                    "purchasability": rec.purchasability,
                    "tranche": rec.tranche,
                    "source_file": rec.source_file,
                    "source_record": rec.source_record,
                    "status": "accepted",
                    "unspecified_stereo": int(unspec_stereo),
                    "notes": ";".join(notes),
                    "canonical_smiles": canon_smi,
                }
            )
            if keep_3d and clean_mol is not None and _has_3d_coords(clean_mol):
                clean_mol.SetProp("_Name", compound_id)
                clean_mol.SetProp("dataset", lib_name)
                clean_mol.SetProp("compound_id", compound_id)
                clean_mol.SetProp("source_id", rec.source_id)
                clean_mol.SetProp("vendor", rec.vendor)
                clean_mol.SetProp("purchasability", rec.purchasability)
                clean_mol.SetProp("tranche", rec.tranche)
                clean_mol.SetProp("smiles", canon_smi)
                clean_mol.SetProp("unspecified_stereo", str(int(unspec_stereo)))
                kept_3d_mols.append(clean_mol)

    if accepted_count == 0:
        raise ValueError(
            f"No valid molecules remained in dataset '{lib_name}' "
            f"(raw={raw_count}, rejected={rejected_count})."
        )

    _atomic_write_text(norm_dir / "ligands.smi", "".join(smi_lines))
    _atomic_write_csv(
        norm_dir / "id_map.csv",
        [
            "compound_id",
            "source_id",
            "vendor",
            "purchasability",
            "tranche",
            "source_file",
            "source_record",
            "status",
            "unspecified_stereo",
            "notes",
            "canonical_smiles",
        ],
        id_map_rows,
    )
    _atomic_write_csv(
        norm_dir / "rejected.csv",
        ["source_file", "source_record", "source_id", "vendor", "reason", "raw_smiles"],
        rejected_rows,
    )

    if keep_3d and kept_3d_mols:
        sdf_gz_path = norm_dir / "ligands_3d.sdf.gz"
        with tempfile.NamedTemporaryFile(
            "wb", dir=norm_dir, delete=False, prefix=".ligands_3d.", suffix=".sdf.gz.tmp"
        ) as raw_tmp:
            tmp_sdf_gz = Path(raw_tmp.name)
            with gzip.GzipFile(filename="ligands_3d.sdf", mode="wb", fileobj=raw_tmp) as gz_out:
                text_buf = io.StringIO()
                writer = Chem.SDWriter(text_buf)
                for mol in kept_3d_mols:
                    writer.write(mol)
                writer.close()
                gz_out.write(text_buf.getvalue().encode("utf-8"))
            raw_tmp.flush()
            os.fsync(raw_tmp.fileno())
        try:
            tmp_sdf_gz.replace(sdf_gz_path)
        finally:
            tmp_sdf_gz.unlink(missing_ok=True)

    summary_rows = [
        {
            "dataset": lib_name,
            "raw_records": raw_count,
            "accepted": accepted_count,
            "duplicates": duplicate_count,
            "rejected": rejected_count,
            "metal_flagged": metal_flagged_count,
            "unspecified_stereo": unspecified_stereo_count,
            "kept_3d": len(kept_3d_mols),
            "salt_mode": salt_mode,
            "dedup": dedup,
            "max_heavy_atoms": max_heavy_atoms,
        }
    ]
    _atomic_write_csv(
        norm_dir / "summary.csv",
        [
            "dataset",
            "raw_records",
            "accepted",
            "duplicates",
            "rejected",
            "metal_flagged",
            "unspecified_stereo",
            "kept_3d",
            "salt_mode",
            "dedup",
            "max_heavy_atoms",
        ],
        summary_rows,
    )

    stage_log.write_text(
        f"dataset: {lib_name}\n"
        f"raw_records: {raw_count}\n"
        f"accepted: {accepted_count}\n"
        f"duplicates: {duplicate_count}\n"
        f"rejected: {rejected_count}\n"
        f"salt_mode: {salt_mode}\n"
        f"dedup: {dedup}\n"
    )

    print(
        f"[OK] Dataset '{lib_name}': raw={raw_count}, accepted={accepted_count}, "
        f"duplicates={duplicate_count}, rejected={rejected_count} -> {lib_dir}"
    )
    return {
        "library_dir": str(lib_dir),
        "skipped": False,
        "raw_records": raw_count,
        "accepted": accepted_count,
        "duplicates": duplicate_count,
        "rejected": rejected_count,
        "kept_3d": len(kept_3d_mols),
    }
