"""CPU/mock unit tests for the standalone ColabMDA Hybrid ML/MM module."""

from __future__ import annotations

import shutil
import subprocess
from types import SimpleNamespace

import numpy as np
import pytest

from colabmda.mlip import mlip


def test_mlip_setup_shell_syntax():
    bash = shutil.which("bash")
    assert bash is not None
    res = subprocess.run(
        [bash, "-n", "src/colabmda/mlip/setup.sh"],
        capture_output=True,
        text=True,
        check=False,
    )
    assert res.returncode == 0, res.stderr


def test_resolve_paths_matches_colabmda_layout_and_zero_json(tmp_path):
    paths = mlip.resolve_paths(tmp_path, state="atpmg", variant="WT", run="r1")
    assert paths["prmtop"] == tmp_path / "data/atpmg/simulation/WT/prep/system.prmtop"
    assert paths["eq_npt_state"] == tmp_path / "data/atpmg/simulation/WT/eq/npt.state.xml"
    assert paths["mlip_eq_state"] == (
        tmp_path / "data/atpmg/simulation/WT/mlip/r1/eq/nvt.state.xml"
    )
    assert paths["chunks_dir"] == tmp_path / "data/atpmg/simulation/WT/mlip/r1/chunks"
    assert paths["summary_csv"] == (tmp_path / "data/atpmg/analysis/WT/mlip/r1/tables/summary.csv")
    assert paths["sim_log"] == tmp_path / "logs/atpmg/simulation/WT/mlip/r1/mlip.log"
    assert "done_marker" not in paths
    for key, path in paths.items():
        if key != "root":
            assert path.suffix not in {
                ".json",
                ".tsv",
            }, f"Forbidden format: {key}={path}"
            assert not path.name.endswith("_DONE"), f"Standalone flag forbidden: {key}={path}"


def test_sanitize_topology_replaces_epw_and_guards_ml_none():
    openmm = pytest.importorskip("openmm")
    app = pytest.importorskip("openmm.app")

    top = app.Topology()
    chain = top.addChain("A")
    res_atp = top.addResidue("ATP", chain, id="304")
    a_pa = top.addAtom("PA", app.Element.getBySymbol("P"), res_atp)
    res_wat = top.addResidue("HOH", chain, id="305")
    top.addAtom("O", app.Element.getBySymbol("O"), res_wat)
    epw = top.addAtom("EPW", None, res_wat)

    clean = mlip.sanitize_topology_for_ml(top, [a_pa.index])
    clean_atoms = list(clean.atoms())
    assert clean_atoms[epw.index].element == app.Element.getBySymbol("H")
    assert list(top.atoms())[epw.index].element is None

    with pytest.raises(RuntimeError, match="element=None"):
        mlip.sanitize_topology_for_ml(top, [epw.index])
    assert openmm.__version__


def test_select_ml_region_and_measure_active_site():
    openmm = pytest.importorskip("openmm")
    app = pytest.importorskip("openmm.app")
    unit = pytest.importorskip("openmm.unit")

    top = app.Topology()
    chain = top.addChain("A")
    r_k42 = top.addResidue("LYS", chain, id="42")
    a_k42 = top.addAtom("NZ", app.Element.getBySymbol("N"), r_k42)
    r_e60 = top.addResidue("GLU", chain, id="60")
    a_e60 = top.addAtom("CD", app.Element.getBySymbol("C"), r_e60)
    r_d153 = top.addResidue("ASP", chain, id="153")
    a_od1 = top.addAtom("OD1", app.Element.getBySymbol("O"), r_d153)
    r_atp = top.addResidue("ATP", chain, id="304")
    a_pa = top.addAtom("PA", app.Element.getBySymbol("P"), r_atp)
    a_pb = top.addAtom("PB", app.Element.getBySymbol("P"), r_atp)
    a_pg = top.addAtom("PG", app.Element.getBySymbol("P"), r_atp)
    a_o1g = top.addAtom("O1G", app.Element.getBySymbol("O"), r_atp)
    top.addBond(a_pg, a_o1g)
    r_mg = top.addResidue("MG", chain, id="305")
    a_mg = top.addAtom("MG", app.Element.getBySymbol("Mg"), r_mg)

    charges = [-0.5, -0.5, -0.5, 1.0, 1.0, 1.0, -7.0, 2.0]
    nb = SimpleNamespace(
        getParticleParameters=lambda i: (charges[i] * unit.elementary_charge, 0.1, 0.0)
    )
    ml_atoms, ml_charge, site, atp_bonds = mlip.select_ml_region(top, nb)
    assert ml_atoms == [a_pa.index, a_pb.index, a_pg.index, a_o1g.index, a_mg.index]
    assert ml_charge == -2
    assert site["k42_nz"] == a_k42.index
    assert site["e60_cd"] == a_e60.index
    assert site["d153_od"] == [a_od1.index]
    assert atp_bonds == [(a_pg.index, a_o1g.index)]

    pos_nm = np.zeros((8, 3))
    pos_nm[a_k42.index] = [0.0, 0.0, 0.0]
    pos_nm[a_e60.index] = [0.34, 0.0, 0.0]
    pos_nm[a_od1.index] = [0.0, 0.20, 0.0]
    pos_nm[a_pa.index] = [0.30, 0.0, 0.0]
    pos_nm[a_pb.index] = [0.31, 0.0, 0.0]
    pos_nm[a_pg.index] = [0.32, 0.0, 0.0]
    pos_nm[a_o1g.index] = [0.20, 0.0, 0.0]
    pos_nm[a_mg.index] = [0.0, 0.0, 0.0]

    metrics = mlip.measure_active_site(pos_nm, site, atp_bonds)
    assert pytest.approx(metrics[0], abs=1e-6) == 0.30
    assert pytest.approx(metrics[3], abs=1e-6) == 0.20
    assert pytest.approx(metrics[4], abs=1e-6) == 0.20
    assert pytest.approx(metrics[6], abs=1e-6) == 0.34
    assert pytest.approx(metrics[7], abs=1e-6) == 0.12
    assert openmm.__version__


def test_select_ml_region_autodetects_gdp_with_mm_mg_monitoring():
    openmm = pytest.importorskip("openmm")
    app = pytest.importorskip("openmm.app")
    unit = pytest.importorskip("openmm.unit")

    top = app.Topology()
    chain = top.addChain("A")
    r_gly = top.addResidue("GLY", chain, id="12")
    top.addAtom("CA", app.Element.getBySymbol("C"), r_gly)
    r_gdp = top.addResidue("GDP", chain, id="201")
    a_pa = top.addAtom("PA", app.Element.getBySymbol("P"), r_gdp)
    a_pb = top.addAtom("PB", app.Element.getBySymbol("P"), r_gdp)
    a_o3b = top.addAtom("O3B", app.Element.getBySymbol("O"), r_gdp)
    top.addBond(a_pb, a_o3b)
    r_mg = top.addResidue("MG", chain, id="202")
    a_mg = top.addAtom("MG", app.Element.getBySymbol("Mg"), r_mg)

    charges = [0.0, 1.0, 1.0, -5.0, 2.0]
    nb = SimpleNamespace(
        getParticleParameters=lambda i: (charges[i] * unit.elementary_charge, 0.1, 0.0)
    )
    ml_atoms, ml_charge, site, bonds = mlip.select_ml_region(top, nb)
    assert ml_atoms == [a_pa.index, a_pb.index, a_o3b.index]
    assert ml_charge == -3
    assert site["ligand_resname"] == "GDP"
    assert site["mg"] == a_mg.index
    assert site["o_phos"] == [a_o3b.index]
    assert bonds == [(a_pb.index, a_o3b.index)]

    # Explicit MLIP_RESNAMES=("GDP", "MG") still includes Mg2+ in ML with charge -1.
    ml_both, q_both, _, _ = mlip.select_ml_region(top, nb, ml_resnames=("GDP", "MG"))
    assert ml_both == [a_pa.index, a_pb.index, a_o3b.index, a_mg.index]
    assert q_both == -1

    pos_nm = np.zeros((5, 3))
    pos_nm[a_pa.index] = [0.31, 0.0, 0.0]
    pos_nm[a_pb.index] = [0.32, 0.0, 0.0]
    pos_nm[a_o3b.index] = [0.21, 0.0, 0.0]
    pos_nm[a_mg.index] = [0.0, 0.0, 0.0]

    metrics = mlip.measure_active_site(pos_nm, site, bonds)
    assert pytest.approx(metrics[0], abs=1e-6) == 0.31
    assert pytest.approx(metrics[1], abs=1e-6) == 0.32
    assert np.isnan(metrics[2])
    assert pytest.approx(metrics[3], abs=1e-6) == 0.21
    assert pytest.approx(metrics[7], abs=1e-6) == 0.11
    assert openmm.__version__
