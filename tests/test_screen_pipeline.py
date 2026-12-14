"""Tests for Step 3: receptor/box prep, chunked Uni-Dock engine, crash/resume, and screen.sh."""

from __future__ import annotations

import csv
import io
import os
import shutil
import subprocess
import sys
import tarfile
from pathlib import Path

import pytest

from colabmda.core.logs import StageLog
from colabmda.screen.box import (
    _ensure_mg_in_pdbqt,
    _strip_solvent_pdb,
    define_box,
    parse_box_conf,
)
from colabmda.screen.dock import dock_library, recommend_batch_limit

ROOT = Path(__file__).resolve().parents[1]

SAMPLE_RECEPTOR_PDBQT = """\
ATOM      1  N   ALA A  93      40.000  36.000  30.000  1.00  0.00    -0.300 N
ATOM      2  CA  ALA A  93      42.000  37.000  31.000  1.00  0.00    +0.100 C
ATOM      3  CA  GLY A 143      48.000  40.000  33.000  1.00  0.00    +0.100 C
HETATM    4  PG  ATP A 301      45.000  38.000  31.000  1.00  0.00    +1.000 P
HETATM    5 MG    MG A 302      44.000  37.500  31.500  1.00  0.00    +2.000 Mg
END
"""


def _assert_clean_data_tree(root: Path) -> None:
    data_dir = root / "data"
    assert not list(data_dir.rglob("*.json"))
    assert not list(data_dir.rglob("*.tsv"))
    assert not list(data_dir.rglob("*_DONE"))


def _make_fake_prepared_library(root: Path, lib_name: str, chunk_ligands: list[list[str]]) -> None:
    """Create minimal prepared PDBQT chunks + manifest.csv without needing RDKit/Meeko."""
    chunks_dir = root / "data" / "libraries" / lib_name / "chunks"
    chunks_dir.mkdir(parents=True, exist_ok=True)
    manifest_rows = []
    for idx, cids in enumerate(chunk_ligands, start=1):
        tag = f"{idx:04d}"
        tar_path = chunks_dir / f"{tag}.pdbqt.tar.gz"
        with tarfile.open(tar_path, "w:gz") as tf:
            for r_idx, cid in enumerate(cids, start=1):
                lig_id = f"{r_idx:04d}_{cid}"
                body = (
                    f"REMARK  Name = {lig_id}\n"
                    f"REMARK  COMPOUND_ID = {cid}\n"
                    f"ATOM      1  C1  UNL     1       1.000   2.000   3.000  1.00  0.00    0.000 C\n"
                    f"TORSDOF 1\n"
                ).encode()
                info = tarfile.TarInfo(name=f"{lig_id}.pdbqt")
                info.size = len(body)
                tf.addfile(info, io.BytesIO(body))
        manifest_rows.append(
            {
                "chunk_id": tag,
                "chunk_tier": "standard",
                "ligands": len(cids),
                "pdbqt_file": tar_path.name,
                "pdbqt_sha256": "0" * 64,
                "sdf_file": "",
                "sdf_sha256": "",
            }
        )
    with (chunks_dir / "manifest.csv").open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(manifest_rows[0].keys()))
        w.writeheader()
        w.writerows(manifest_rows)


def _write_mock_unidock(tmp_path: Path, *, fail_on_substring: str = "") -> Path:
    """Create a fast mock unidock executable that writes valid VINA RESULT poses."""
    script = tmp_path / "mock_unidock.py"
    script.write_text(
        f"""#!{sys.executable}
import argparse
from pathlib import Path

p = argparse.ArgumentParser()
p.add_argument("--receptor")
p.add_argument("--ligand_index")
p.add_argument("--dir")
p.add_argument("--center_x")
p.add_argument("--center_y")
p.add_argument("--center_z")
p.add_argument("--size_x")
p.add_argument("--size_y")
p.add_argument("--size_z")
p.add_argument("--scoring")
p.add_argument("--search_mode")
p.add_argument("--num_modes")
p.add_argument("--seed")
args = p.parse_args()

out_dir = Path(args.dir)
out_dir.mkdir(parents=True, exist_ok=True)
ligs = [Path(ln.strip()) for ln in Path(args.ligand_index).read_text().splitlines() if ln.strip()]
fail_tok = {fail_on_substring!r}
if fail_tok and any(fail_tok in lp.name for lp in ligs):
    if len(ligs) > 1:
        print("CUDA error: out of memory")
        raise SystemExit(1)
    print("Error: unknown atom type on poison ligand")
    raise SystemExit(2)

for idx, lp in enumerate(ligs, start=1):
    score = -7.0 - 0.1 * idx
    pose = out_dir / (lp.stem + "_out.pdbqt")
    pose.write_text(
        "MODEL 1\\n"
        f"REMARK VINA RESULT:   {{score:.3f}}      0.000      0.000\\n"
        "ATOM      1  C1  UNL     1       44.000  38.000  31.000  1.00  0.00    0.000 C\\n"
        "ENDMDL\\n"
    )
print(f"Docked {{len(ligs)}} ligands cleanly")
""",
        encoding="utf-8",
    )
    script.chmod(0o755)
    return script


def _write_mock_gnina(tmp_path: Path) -> Path:
    script = tmp_path / "mock_gnina.py"
    script.write_text(
        f"""#!{sys.executable}
import sys
from pathlib import Path

args = sys.argv[1:]
lig_path = Path(args[args.index("-l") + 1])
n_models = sum(1 for ln in lig_path.read_text().splitlines() if ln.startswith("MODEL "))
for i in range(1, n_models + 1):
    print(f"Affinity: {{-7.5 - 0.1 * i:.4f}} (kcal/mol)")
    print(f"CNNscore: {{0.80 + 0.01 * i:.4f}}")
    print(f"CNNaffinity: {{6.50 + 0.05 * i:.4f}}")
""",
        encoding="utf-8",
    )
    script.chmod(0o755)
    return script


def test_portable_screen_sh_syntax_and_slurm_header():
    script_path = ROOT / "examples/screen/screen.sh"
    assert script_path.is_file()
    bash = shutil.which("bash")
    assert bash is not None
    res = subprocess.run([bash, "-n", str(script_path)], capture_output=True, text=True)
    assert res.returncode == 0, res.stderr
    text = script_path.read_text(encoding="utf-8")
    assert "#SBATCH --gpus=1" in text
    assert "#SBATCH --signal=INT@120" in text
    assert "SLURM_ARRAY_TASK_ID" in text
    assert "cmda screen dock" in text


def test_box_solvent_stripping_mg_retention_and_box_modes(tmp_path: Path):
    raw_pdb = tmp_path / "solvated.pdb"
    raw_pdb.write_text(
        "ATOM      1  CA  ALA A  93      42.000  37.000  31.000  1.00  0.00           C\n"
        "HETATM    2  PG  ATP A 301      45.000  38.000  31.000  1.00  0.00           P\n"
        "HETATM    3 MG    MG A 302      44.000  37.500  31.500  1.00  0.00          MG\n"
        "HETATM    4  O   HOH B   1      10.000  10.000  10.000  1.00  0.00           O\n"
        "HETATM    5  NA  NA  B   2      12.000  12.000  12.000  1.00  0.00          NA\n"
        "END\n",
        encoding="utf-8",
    )
    cleaned, mg_lines, has_atp = _strip_solvent_pdb(raw_pdb)
    assert has_atp is True
    assert len(mg_lines) == 1
    assert "HOH" not in cleaned
    assert " NA " not in cleaned
    assert "ATP" in cleaned

    # Ensure Mg2+ is re-appended with case-sensitive Vina atom type `Mg` if Meeko omitted it.
    pdbqt_no_mg = (
        "ATOM      1  CA  ALA A  93      42.000  37.000  31.000  1.00  0.00    +0.100 C \nEND\n"
    )
    repaired = _ensure_mg_in_pdbqt(pdbqt_no_mg, mg_lines)
    assert "+2.000 Mg" in repaired

    rec_pdbqt = tmp_path / "WT.pdbqt"
    rec_pdbqt.write_text(SAMPLE_RECEPTOR_PDBQT, encoding="utf-8")

    # 1. Residue-based pocket box
    res_hinge = define_box(
        root=tmp_path,
        state="atpmg",
        variant="WT",
        site="hinge",
        receptor=rec_pdbqt,
        residues="93,143",
        size=(30.0, 30.0, 30.0),
    )
    conf = parse_box_conf(Path(str(res_hinge["box_conf"])))
    assert float(conf["CENTER_X"]) == pytest.approx(44.0, abs=0.01)
    assert float(conf["SIZE_X"]) == pytest.approx(30.0, abs=0.01)

    rec_dir = tmp_path / "data" / "atpmg" / "screening" / "WT" / "receptor"
    site_dir = tmp_path / "data" / "atpmg" / "screening" / "WT" / "sites" / "hinge"
    assert StageLog(rec_dir, "SCREEN_RECEPTOR_DONE").exists()
    assert StageLog(site_dir, "SCREEN_BOX_DONE").exists()
    assert (site_dir / "view" / "site.pml").is_file()

    # 2. Whole-receptor blind box reuses verified receptor cleanly
    res_whole = define_box(
        root=tmp_path,
        state="atpmg",
        variant="WT",
        site="whole",
        whole=True,
        pad=10.0,
    )
    conf_whole = parse_box_conf(Path(str(res_whole["box_conf"])))
    assert float(conf_whole["SIZE_X"]) >= 28.0
    _assert_clean_data_tree(tmp_path)


def test_dock_chunk_commit_resume_oom_backoff_and_gnina_rescore(tmp_path: Path):
    assert recommend_batch_limit(15360, "balance") == 250
    assert recommend_batch_limit(15360, "fast") == 500
    assert recommend_batch_limit(8192, "balance") == 125

    rec_pdbqt = tmp_path / "WT.pdbqt"
    rec_pdbqt.write_text(SAMPLE_RECEPTOR_PDBQT, encoding="utf-8")
    define_box(
        root=tmp_path,
        state="atpmg",
        variant="WT",
        site="hinge",
        receptor=rec_pdbqt,
        residues="93,143",
        size=(30.0, 30.0, 30.0),
    )

    _make_fake_prepared_library(
        tmp_path,
        "demo_lib",
        [
            ["demo_lig1", "demo_lig2", "demo_lig3"],
            ["demo_lig4", "demo_poison", "demo_lig5"],
        ],
    )
    mock_ud = _write_mock_unidock(tmp_path, fail_on_substring="poison")
    mock_gn = _write_mock_gnina(tmp_path)

    # Run only chunk 1 first (simulating disconnect after chunk 1).
    r1 = dock_library(
        root=tmp_path,
        state="atpmg",
        variant="WT",
        site="hinge",
        library="demo_lib",
        search_mode="fast",
        chunk="1",
        unidock_bin=str(mock_ud),
        gnina_bin=str(mock_gn),
        rescore_gnina=True,
    )
    assert r1["completed_chunks"] == 1
    assert r1["docked"] == 3
    assert r1["all_committed"] is False

    chunks_dir = (
        tmp_path / "data" / "atpmg" / "screening" / "WT" / "dock" / "hinge" / "demo_lib" / "chunks"
    )
    c1_poses = chunks_dir / "0001.poses.tar.gz"
    c1_scores = chunks_dir / "0001.scores.csv"
    mtime1 = c1_poses.stat().st_mtime_ns
    assert c1_scores.is_file()
    with c1_scores.open("r", encoding="utf-8") as fh:
        rows1 = list(csv.DictReader(fh))
    assert len(rows1) == 3
    assert all(r["cnn_score"] and r["cnn_vs"] for r in rows1)

    # Re-run full campaign: chunk 1 must be resumed (untouched), chunk 2 must trigger OOM
    # recursive backoff, isolate `demo_poison` into 0002_failed.csv, and dock lig4 + lig5!
    r2 = dock_library(
        root=tmp_path,
        state="atpmg",
        variant="WT",
        site="hinge",
        library="demo_lib",
        search_mode="fast",
        unidock_bin=str(mock_ud),
    )
    assert r2["resumed_chunks"] == 1
    assert r2["completed_chunks"] == 1
    assert r2["failed"] == 1
    assert r2["all_committed"] is True
    assert c1_poses.stat().st_mtime_ns == mtime1

    c2_failed = chunks_dir / "0002_failed.csv"
    assert c2_failed.is_file()
    with c2_failed.open("r", encoding="utf-8") as fh:
        f_rows = list(csv.DictReader(fh))
    assert len(f_rows) == 1
    assert f_rows[0]["compound_id"] == "demo_poison"
    assert f_rows[0]["reason"] == "unsupported_atom"

    dock_dir = chunks_dir.parent
    assert StageLog(dock_dir, "SCREEN_DOCK_DONE").exists()
    _assert_clean_data_tree(tmp_path)

    # Verify re-running after completion skips cleanly via StageLog.
    r3 = dock_library(
        root=tmp_path,
        state="atpmg",
        variant="WT",
        site="hinge",
        library="demo_lib",
        unidock_bin=str(mock_ud),
    )
    assert r3["skipped"] is True


def test_real_cdkl5_wt_pdb_receptor_prep_if_meeko_installed(tmp_path: Path):
    pytest.importorskip("rdkit")
    pytest.importorskip("meeko")
    cdkl5_pdb = Path(
        "/home/paul/research/projects/cdkl5-modulation/"
        "data/01_receptors/holo/atpmg/01_structure/WT/WT.pdb"
    )
    if not cdkl5_pdb.is_file():
        pytest.skip("Local CDKL5 WT.pdb not present")

    # Ensure mk_prepare_receptor.py is discoverable in the active test Python bin dir.
    env_bin = str(Path(sys.executable).resolve().parent)
    old_path = os.environ.get("PATH", "")
    os.environ["PATH"] = f"{env_bin}:{old_path}"
    try:
        res = define_box(
            root=tmp_path,
            state="atpmg",
            variant="WT",
            site="hinge",
            receptor=cdkl5_pdb,
            residues="93,143",
            size=(30.0, 30.0, 30.0),
        )
    finally:
        os.environ["PATH"] = old_path

    pdbqt_text = Path(str(res["receptor_pdbqt"])).read_text(encoding="utf-8")
    assert "ATP" in pdbqt_text
    assert "+2.000 Mg" in pdbqt_text or " MG " in pdbqt_text
    conf = parse_box_conf(Path(str(res["box_conf"])))
    # Must match cdkl5-modulation's verified WT 01_hinge pocket center (44.162, 37.889, 31.210).
    assert float(conf["CENTER_X"]) == pytest.approx(44.162, abs=0.5)
    assert float(conf["CENTER_Y"]) == pytest.approx(37.889, abs=0.5)
    assert float(conf["CENTER_Z"]) == pytest.approx(31.210, abs=0.5)


def test_collect_end_to_end_tables_order_sheet_poses_and_qc_plot(tmp_path: Path):
    pytest.importorskip("rdkit")
    pytest.importorskip("meeko")
    from colabmda.screen.collect import collect_screening
    from colabmda.screen.dataset import ingest_dataset
    from colabmda.screen.prep import prepare_library

    # Full 5-stage end-to-end flow: dataset -> prep -> box -> dock (mock) -> collect.
    ingest_dataset(name="e2e_lib", root=tmp_path, preset="smoke")
    prepare_library(
        name="e2e_lib",
        root=tmp_path,
        profile="none",
        chunk_size=4,
        flex_chunk_size=2,
        output_format="pdbqt",
        cpus=1,
    )

    rec_pdbqt = tmp_path / "WT.pdbqt"
    rec_pdbqt.write_text(SAMPLE_RECEPTOR_PDBQT, encoding="utf-8")
    define_box(
        root=tmp_path,
        state="atpmg",
        variant="WT",
        site="hinge",
        receptor=rec_pdbqt,
        residues="93,143",
        size=(30.0, 30.0, 30.0),
    )

    mock_ud = _write_mock_unidock(tmp_path)
    mock_gn = _write_mock_gnina(tmp_path)
    dock_library(
        root=tmp_path,
        state="atpmg",
        variant="WT",
        site="hinge",
        library="e2e_lib",
        search_mode="fast",
        unidock_bin=str(mock_ud),
        gnina_bin=str(mock_gn),
        rescore_gnina=True,
    )

    res = collect_screening(
        root=tmp_path,
        state="atpmg",
        variant="WT",
        site="hinge",
        library="e2e_lib",
        top_k=5,
        medchem_only=True,
        diverse=True,
    )
    assert res["skipped"] is False
    assert res["docked_unique"] >= 5
    assert 1 <= res["selected_top_k"] <= 5
    assert res["poses_extracted"] == res["selected_top_k"]

    ana_dir = tmp_path / "data" / "atpmg" / "analysis" / "WT" / "screening" / "hinge" / "e2e_lib"
    assert StageLog(ana_dir, "SCREEN_ANALYSIS_DONE").exists()
    assert (ana_dir / "figures" / "scores.png").stat().st_size > 1000
    assert (ana_dir / "view" / "hits.pml").is_file()
    poses_txt = (ana_dir / "view" / "top_hits.pdbqt").read_text(encoding="utf-8")
    assert "MODEL 1" in poses_txt

    with (ana_dir / "tables" / "ranked_hits.csv").open("r", encoding="utf-8") as fh:
        ranked = list(csv.DictReader(fh))
    assert ranked[0]["rank"] == "1"
    # Verify cross-vendor alias preserved on imatinib (smoke_alt:imatinib_mesylate)
    imat = next(r for r in ranked if r["source_id"] == "imatinib")
    assert "smoke_alt:imatinib_mesylate" in imat["other_vendors"]

    with (ana_dir / "tables" / "order_sheet.csv").open("r", encoding="utf-8") as fh:
        orders = list(csv.DictReader(fh))
    assert len(orders) == res["selected_top_k"]
    assert all(r["pass_medchem"] == "1" for r in orders)
    _assert_clean_data_tree(tmp_path)

    # Re-run without --force skips cleanly via StageLog.
    res_skip = collect_screening(
        root=tmp_path,
        state="atpmg",
        variant="WT",
        site="hinge",
        library="e2e_lib",
    )
    assert res_skip["skipped"] is True


def test_plot_screening_qc_overrides_colab_inline_mplbackend(tmp_path: Path, monkeypatch):
    from colabmda.screen.figures import plot_screening_qc

    monkeypatch.setenv("MPLBACKEND", "module://matplotlib_inline.backend_inline")
    out_png = tmp_path / "scores.png"
    plot_screening_qc(
        ranked_rows=[
            {"compound_id": "a", "vina_score": -8.1, "mw": 350.0},
            {"compound_id": "b", "vina_score": -6.4, "mw": 280.0},
        ],
        top_ids={"a"},
        out_png=out_png,
    )
    assert out_png.is_file() and out_png.stat().st_size > 1000
