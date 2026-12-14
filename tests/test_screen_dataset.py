"""Tests for user-level screening setup, dataset ingestion, QC, and resumable GPU chunking."""

from __future__ import annotations

import csv
import gzip
import io
import shutil
import subprocess
import sys
import tarfile
from pathlib import Path

import pytest

from colabmda import cli
from colabmda.core.logs import StageLog
from colabmda.screen.dataset import (
    infer_tranche,
    infer_vendor_and_tier,
    parse_manifest_urls,
    safe_id,
    validate_library_name,
)
from colabmda.screen.prep import validate_pdbqt_text

ROOT = Path(__file__).resolve().parents[1]


def _assert_clean_data_tree(root: Path) -> None:
    """Enforce ColabMDA Zero-JSON, Zero-TSV, and no-DONE-files contract under data/."""
    data_dir = root / "data"
    assert not list(data_dir.rglob("*.json"))
    assert not list(data_dir.rglob("*.tsv"))
    assert not list(data_dir.rglob("*_DONE"))


def test_screen_setup_script_is_user_level_and_valid_bash():
    script_path = ROOT / "src/colabmda/screen/setup.sh"
    assert script_path.is_file()
    bash = shutil.which("bash")
    assert bash is not None
    res = subprocess.run([bash, "-n", str(script_path)], capture_output=True, text=True)
    assert res.returncode == 0, res.stderr
    text = script_path.read_text(encoding="utf-8")
    assert "sudo " not in text
    assert "/usr/local/bin" not in text
    assert "unidock>=1.2" in text
    assert "mktemp -d" in text
    assert '-w "${MINIFORGE_DIR}"' in text


def test_pure_helpers_pdbqt_qc_and_manifest_parser(tmp_path: Path):
    assert safe_id("ZINC 0000/1234*") == "ZINC_0000_1234"
    assert validate_library_name("zinc20_instock-01") == "zinc20_instock-01"
    with pytest.raises(ValueError):
        validate_library_name("../bad")

    assert infer_tranche("https://files.docking.org/2D/BA/BAAB.smi") == "BAAB"
    assert infer_tranche("EAAB.sdf.gz") == "EAAB"
    assert infer_tranche("my_custom_hits.csv") == ""

    assert infer_vendor_and_tier("https://files.docking.org/catalogs/source/enamine.src.txt") == (
        "enamine",
        "in_stock",
    )
    assert infer_vendor_and_tier("zinc20_in-stock_BAAB.smi") == ("zinc20", "in_stock")
    assert infer_vendor_and_tier("my_lib.smi", vendor="molport", purchasability="in_stock") == (
        "molport",
        "in_stock",
    )

    manifest = tmp_path / "zinc20.wget"
    manifest.write_text(
        "# ZINC20 tranche script\n"
        "wget -nc https://files.docking.org/2D/BA/BAAA.smi\n"
        "curl -O https://files.docking.org/2D/BA/BAAB.smi\n"
        "wget -nc https://files.docking.org/2D/BA/BAAA.smi\n",
        encoding="utf-8",
    )
    assert parse_manifest_urls(manifest) == [
        "https://files.docking.org/2D/BA/BAAA.smi",
        "https://files.docking.org/2D/BA/BAAB.smi",
    ]

    # PDBQT pre-docking QC catches unsupported boron atom types before GPU docking.
    good_pdbqt = (
        "ATOM      1  C1  UNL     1       1.000   2.000   3.000  1.00  0.00    +0.000 C \n"
        "TORSDOF 2\n"
    )
    bad_boron = (
        "ATOM      1  B1  UNL     1       1.000   2.000   3.000  1.00  0.00    +0.000 B \n"
        "TORSDOF 1\n"
    )
    assert validate_pdbqt_text(good_pdbqt) == (True, "", 2)
    ok_b, err_b, _ = validate_pdbqt_text(bad_boron)
    assert ok_b is False
    assert err_b == "unsupported_pdbqt_atom:B"


def test_cli_screen_help_is_lazy(monkeypatch, capsys):
    monkeypatch.setattr(sys, "argv", ["cmda", "screen", "--help"])
    with pytest.raises(SystemExit) as exc:
        cli.main()
    assert exc.value.code == 0
    out = capsys.readouterr().out
    assert "dataset" in out
    assert "prep" in out


def test_smoke_preset_normalization_tagging_and_stagelog(tmp_path: Path):
    pytest.importorskip("rdkit")
    from colabmda.screen.dataset import ingest_dataset

    res = ingest_dataset(name="smoke_lib", root=tmp_path, preset="smoke")
    assert res["skipped"] is False
    assert res["raw_records"] == 15
    assert res["rejected"] == 1
    assert res["duplicates"] == 2
    assert res["accepted"] == 12

    lib_dir = tmp_path / "data" / "libraries" / "smoke_lib"
    _assert_clean_data_tree(tmp_path)

    log = StageLog(lib_dir, "SCREEN_DATASET_DONE")
    assert log.exists()
    assert log.path == tmp_path / "logs" / "libraries" / "smoke_lib" / "screen_dataset.log"

    with (lib_dir / "normalized" / "id_map.csv").open("r", encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle))

    by_source = {r["source_id"]: r for r in rows}
    assert by_source["bortezomib"]["status"] == "accepted"
    assert by_source["ibuprofen_racemic"]["unspecified_stereo"] == "1"
    assert by_source["imatinib_mesylate"]["status"] == "duplicate"
    assert by_source["imatinib_mesylate"]["vendor"] == "smoke_alt"
    assert "duplicate_of:smoke_lib_imatinib" in by_source["imatinib_mesylate"]["notes"]
    assert by_source["aspirin_sodium"]["status"] == "duplicate"
    assert "metal_stripped:Na" in by_source["aspirin_sodium"]["notes"]

    res_skip = ingest_dataset(name="smoke_lib", root=tmp_path, preset="smoke")
    assert res_skip["skipped"] is True


def test_zinc20_smi_and_cross_vendor_dedup_preserves_all_skus(tmp_path: Path):
    pytest.importorskip("rdkit")
    from colabmda.screen.dataset import ingest_dataset

    zinc_smi = tmp_path / "BAAB.smi"
    zinc_smi.write_text(
        "smiles zinc_id\n"
        "Cn1cnc2c1c(=O)n(C)c(=O)n2C ZINC000001084664\n"
        "CC(=O)Oc1ccccc1C(=O)O ZINC000000000053\n",
        encoding="utf-8",
    )
    enamine_smi = tmp_path / "enamine_in_stock.smi"
    enamine_smi.write_text(
        "Cn1cnc2c1c(=O)n(C)c(=O)n2C Z123456789\n"
        "Cc1ccc(C(=O)Nc2cccc(C(F)(F)F)c2)cc1 Z987654321\n",
        encoding="utf-8",
    )

    res = ingest_dataset(
        name="commercial_combo",
        root=tmp_path,
        inputs=[zinc_smi, enamine_smi],
        purchasability="in_stock",
    )
    assert res["accepted"] == 3
    assert res["duplicates"] == 1

    id_map = tmp_path / "data" / "libraries" / "commercial_combo" / "normalized" / "id_map.csv"
    with id_map.open("r", encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle))

    zinc_row = next(r for r in rows if r["source_id"] == "ZINC000001084664")
    enamine_dup = next(r for r in rows if r["source_id"] == "Z123456789")
    assert zinc_row["tranche"] == "BAAB"
    assert zinc_row["purchasability"] == "in_stock"
    assert enamine_dup["status"] == "duplicate"
    assert enamine_dup["vendor"] == "enamine"
    assert enamine_dup["compound_id"] == zinc_row["compound_id"]


def test_zinc20_3d_sdf_keep_3d_and_multiprotomer_disambiguation(tmp_path: Path):
    Chem = pytest.importorskip("rdkit.Chem")
    AllChem = pytest.importorskip("rdkit.Chem.AllChem")
    from colabmda.screen.dataset import ingest_dataset
    from colabmda.screen.prep import prepare_library

    m1 = Chem.AddHs(Chem.MolFromSmiles("CCN"))
    AllChem.EmbedMolecule(m1, randomSeed=42)
    m1.SetProp("_Name", "ZINC000000111111")

    m2 = Chem.AddHs(Chem.MolFromSmiles("CC[NH3+]"))
    AllChem.EmbedMolecule(m2, randomSeed=43)
    m2.SetProp("_Name", "ZINC000000111111")

    sdf_gz = tmp_path / "EAAB.sdf.gz"
    buf = io.StringIO()
    writer = Chem.SDWriter(buf)
    writer.write(m1)
    writer.write(m2)
    writer.close()
    with gzip.open(sdf_gz, "wb") as gz:
        gz.write(buf.getvalue().encode("utf-8"))

    ds = ingest_dataset(name="zinc3d", root=tmp_path, inputs=[sdf_gz], keep_3d=True)
    assert ds["accepted"] == 2
    assert ds["kept_3d"] == 2

    prep = prepare_library(
        name="zinc3d",
        root=tmp_path,
        profile="none",
        chunk_size=10,
        output_format="sdf",
        keep_3d=True,
        cpus=1,
    )
    assert prep["ready_qc"] == 2
    assert prep["chunks"] == 1

    chunk_path = tmp_path / "data" / "libraries" / "zinc3d" / "chunks" / "0001.sdf.gz"
    with gzip.open(chunk_path, "rb") as stream:
        mols = [m for m in Chem.ForwardSDMolSupplier(stream, removeHs=False) if m is not None]
    cids = [m.GetProp("compound_id") for m in mols]
    assert cids == ["zinc3d_ZINC000000111111", "zinc3d_ZINC000000111111__p02"]
    assert all(m.GetConformer().Is3D() for m in mols)


def test_prep_boildown_boron_qc_flex_isolation_and_chunk_resume(tmp_path: Path):
    pytest.importorskip("rdkit")
    pytest.importorskip("meeko")
    from colabmda.screen.dataset import ingest_dataset
    from colabmda.screen.prep import prepare_library

    ingest_dataset(name="qc_test", root=tmp_path, preset="smoke")

    # profile='none' keeps bortezomib (boron -> quarantined by PDBQT QC) and flexible_lipid
    # (RotB > 10 -> isolated into a separate 'flexible' tail chunk).
    res_none = prepare_library(
        name="qc_test",
        root=tmp_path,
        profile="none",
        chunk_size=5,
        flex_chunk_size=2,
        output_format="pdbqt",
        cpus=1,
    )
    assert res_none["quarantined_qc"] >= 1
    lib_dir = tmp_path / "data" / "libraries" / "qc_test"
    _assert_clean_data_tree(tmp_path)

    with (lib_dir / "chunks" / "bad_ligands.csv").open("r", encoding="utf-8") as handle:
        bad_rows = list(csv.DictReader(handle))
    assert any(
        "bortezomib" in r["compound_id"] and "unsupported_pdbqt_atom:B" in r["reason"]
        for r in bad_rows
    )

    with (lib_dir / "chunks" / "manifest.csv").open("r", encoding="utf-8") as handle:
        manifest = list(csv.DictReader(handle))
    tiers = [r["chunk_tier"] for r in manifest]
    assert "standard" in tiers
    assert "flexible" in tiers

    # Simulate mid-prep disconnect: remove chunk 0002 + invalidate log, then resume.
    StageLog(lib_dir, "SCREEN_PREP_DONE").unlink()
    chunk1 = lib_dir / "chunks" / "0001.pdbqt.tar.gz"
    chunk2 = lib_dir / "chunks" / "0002.pdbqt.tar.gz"
    mtime1 = chunk1.stat().st_mtime_ns
    chunk2.unlink()

    res_resume = prepare_library(
        name="qc_test",
        root=tmp_path,
        profile="none",
        chunk_size=5,
        flex_chunk_size=2,
        output_format="pdbqt",
        cpus=1,
    )
    assert res_resume["resumed_chunks"] >= 1
    assert chunk1.stat().st_mtime_ns == mtime1
    assert chunk2.is_file() and chunk2.stat().st_size > 0
    assert StageLog(lib_dir, "SCREEN_PREP_DONE").exists()

    # Diversity boil-down with drug-like profile + CLI e2e check.
    res_div = prepare_library(
        name="qc_test",
        root=tmp_path,
        profile="drug-like",
        diverse=True,
        max_ligands=4,
        tanimoto=0.65,
        chunk_size=2,
        output_format="both",
        cpus=1,
        force=True,
    )
    assert res_div["selected"] <= 4
    assert res_div["ready_qc"] == res_div["selected"]
    tar_path = lib_dir / "chunks" / "0001.pdbqt.tar.gz"
    with tarfile.open(tar_path, "r:gz") as tf:
        members = tf.getnames()
    assert members and all(m.endswith(".pdbqt") for m in members)
