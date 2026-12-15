#!/usr/bin/env python3
"""Self-contained Hybrid ML/MM workflow (OpenMM-ML + MACE) for ColabMDA."""

from __future__ import annotations

import copy
import csv
import os
from datetime import datetime
from pathlib import Path
from time import perf_counter

import numpy as np

# Colab sets MPLBACKEND=module://matplotlib_inline..., which breaks isolated conda envs.
os.environ["MPLBACKEND"] = "Agg"

# =============================================================================
# User Configuration (edit here, or override via environment variables)
# =============================================================================
PROJECT_ROOT = Path(os.environ.get("MLIP_ROOT", "."))
STATE = os.environ.get("MLIP_STATE", "atpmg")
VARIANT = os.environ.get("MLIP_VARIANT", "WT")
RUN = os.environ.get("MLIP_RUN", "r1")
MODEL = os.environ.get("MLIP_MODEL", "mace-polar-1-small")

TOTAL_NS = float(os.environ.get("MLIP_TOTAL_NS", "1.0"))
EQ_PS = float(os.environ.get("MLIP_EQ_PS", "5.0"))
CHUNK_PS = float(os.environ.get("MLIP_CHUNK_PS", "50.0"))
TRAJ_INTERVAL_PS = float(os.environ.get("MLIP_TRAJ_PS", "1.0"))
DT_FS = float(os.environ.get("MLIP_DT_FS", "1.0"))
SEED = int(os.environ.get("MLIP_SEED", "42"))
PREFERRED_PLATFORM = os.environ.get("MLIP_PLATFORM", "")
SOFTWARE_TEST = os.environ.get("SOFTWARE_TEST", "0") == "1"

NUCLEOTIDE_RESNAMES = ("ATP", "GDP", "GTP", "ADP")
_ENV_ML_RESNAMES = os.environ.get("MLIP_RESNAMES", "").strip()
ML_RESNAMES = (
    tuple(tok.strip().upper() for tok in _ENV_ML_RESNAMES.split(",") if tok.strip())
    if _ENV_ML_RESNAMES
    else ("ATP", "MG")
)
SOLVENT_RESNAMES = frozenset({"HOH", "WAT", "NA", "CL", "Na+", "Cl-"})
GAS_CONST_KJ = 8.314462618e-3
PHOSPHATE_O_NAMES = ("O1A", "O2A", "O1B", "O2B", "O3B", "O1G", "O2G", "O3G")
THERMO_HEADER = [
    "step",
    "time_ps",
    "potential_kj_mol",
    "kinetic_kj_mol",
    "total_kj_mol",
    "temp_K",
    "mg_pa_nm",
    "mg_pb_nm",
    "mg_pg_nm",
    "mg_min_o_atp_nm",
    "mg_d153_od_nm",
    "atp_k42_nz_nm",
    "k42_e60_nz_cd_nm",
    "max_atp_bond_nm",
    "ns_per_day",
]


def load_settings() -> dict:
    """Resolve effective simulation settings, applying --software-test scaling."""
    if SOFTWARE_TEST:
        return {
            "total_ps": 0.5,
            "eq_ps": 0.2,
            "chunk_ps": 0.25,
            "traj_ps": 0.05,
            "monitor_ps": 0.05,
        }
    return {
        "total_ps": TOTAL_NS * 1000.0,
        "eq_ps": EQ_PS,
        "chunk_ps": CHUNK_PS,
        "traj_ps": TRAJ_INTERVAL_PS,
        "monitor_ps": TRAJ_INTERVAL_PS,
    }


def resolve_paths(
    root: Path = PROJECT_ROOT,
    state: str = STATE,
    variant: str = VARIANT,
    run: str = RUN,
) -> dict[str, Path]:
    """Build native ColabMDA directory and file paths for MLIP."""
    root = Path(root).resolve()
    sim_base = root / "data" / state / "simulation" / variant
    mlip_dir = sim_base / "mlip" / run
    ana_dir = root / "data" / state / "analysis" / variant / "mlip" / run
    log_sim = root / "logs" / state / "simulation" / variant / "mlip" / run
    log_ana = root / "logs" / state / "analysis" / variant / "mlip" / run
    return {
        "root": root,
        "prmtop": sim_base / "prep" / "system.prmtop",
        "inpcrd": sim_base / "prep" / "system.inpcrd",
        "eq_npt_state": sim_base / "eq" / "npt.state.xml",
        "mlip_dir": mlip_dir,
        "npt_state": mlip_dir / "npt.state.xml",
        "state_xml": mlip_dir / "state.xml",
        "mlip_eq_dir": mlip_dir / "eq",
        "mlip_eq_state": mlip_dir / "eq" / "nvt.state.xml",
        "mlip_eq_pdb": mlip_dir / "eq" / "eq.pdb",
        "mlip_eq_log": mlip_dir / "eq" / "nvt.log",
        "chunks_dir": mlip_dir / "chunks",
        "merge_dir": mlip_dir / "merge",
        "merged_dcd": mlip_dir / "merge" / "stripped.dcd",
        "merged_pdb": mlip_dir / "merge" / "stripped.pdb",
        "tables_dir": ana_dir / "tables",
        "figures_dir": ana_dir / "figures",
        "rmsd_csv": ana_dir / "tables" / "rmsd.csv",
        "active_site_csv": ana_dir / "tables" / "active_site.csv",
        "summary_csv": ana_dir / "tables" / "summary.csv",
        "summary_txt": ana_dir / "tables" / "summary.txt",
        "fig_thermo_rmsd": ana_dir / "figures" / "thermo_rmsd.png",
        "fig_mg_coord": ana_dir / "figures" / "mg_coord.png",
        "fig_active_site": ana_dir / "figures" / "active_site.png",
        "sim_log": log_sim / "mlip.log",
        "ana_log": log_ana / "analysis.log",
    }


def append_log(log_path: Path, lines: list[str]) -> None:
    """Append timestamped plain-text log entries outside data/."""
    log_path.parent.mkdir(parents=True, exist_ok=True)
    stamp = datetime.now().strftime("%Y-%m-%d %H:%M:%S")
    text = f"=== {stamp} ===\n" + "\n".join(lines) + "\n\n"
    with log_path.open("a", encoding="utf-8") as handle:
        handle.write(text)


def atomic_write_text(path: Path, text: str) -> None:
    """Write text atomically via temporary sibling file."""
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(f".{path.name}.tmp")
    tmp.write_text(text, encoding="utf-8")
    os.replace(tmp, path)


def strip_barostat(system) -> None:
    """Remove MonteCarloBarostat instances for NVT ML/MM dynamics."""
    import openmm

    for idx in reversed(range(system.getNumForces())):
        if isinstance(system.getForce(idx), openmm.MonteCarloBarostat):
            system.removeForce(idx)


def system_dof(system) -> int:
    """Compute effective degrees of freedom accounting for constraints/CMM."""
    import openmm

    massive = sum(
        1 for idx in range(system.getNumParticles()) if system.getParticleMass(idx)._value > 0.0
    )
    has_cmm = any(
        isinstance(system.getForce(idx), openmm.CMMotionRemover)
        for idx in range(system.getNumForces())
    )
    return 3 * massive - system.getNumConstraints() - (3 if has_cmm else 0)


def select_ml_region(
    topology,
    nonbonded_force,
    ml_resnames: tuple[str, ...] = ML_RESNAMES,
) -> tuple[list[int], int, dict, list[tuple[int, int]]]:
    """Select nucleotide/Mg2+ ML atoms, derive net formal charge, and map active site."""
    effective_resnames = ml_resnames
    if effective_resnames == ("ATP", "MG"):
        present_resnames = {res.name for res in topology.residues()}
        if "ATP" not in present_resnames:
            for cand in ("GDP", "GTP", "ADP"):
                if cand in present_resnames:
                    # Keep solvent-exposed diphosphate Mg2+ in water-matched MM under mechanical
                    # embedding so OPC hydration does not strip Mg2+; override via MLIP_RESNAMES.
                    effective_resnames = (cand,) if cand in ("GDP", "ADP") else (cand, "MG")
                    break

    ml_atoms: list[int] = []
    nuc_by_name: dict[str, int] = {}
    site: dict[str, object] = {"d153_od": [], "ligand_resname": None}

    for res in topology.residues():
        if res.name == "MG":
            for atom in res.atoms():
                if atom.name == "MG" and "mg" not in site:
                    site["mg"] = atom.index
        if res.name in effective_resnames:
            for atom in res.atoms():
                ml_atoms.append(atom.index)
                if res.name in NUCLEOTIDE_RESNAMES:
                    nuc_by_name[atom.name] = atom.index
                    site["ligand_resname"] = res.name
                elif res.name == "MG" and atom.name == "MG":
                    site["mg"] = atom.index
        elif str(res.id) == "42" and res.name == "LYS":
            for atom in res.atoms():
                if atom.name == "NZ":
                    site["k42_nz"] = atom.index
        elif str(res.id) == "60" and res.name == "GLU":
            for atom in res.atoms():
                if atom.name == "CD":
                    site["e60_cd"] = atom.index
        elif str(res.id) == "153" and res.name == "ASP":
            for atom in res.atoms():
                if atom.name in ("OD1", "OD2"):
                    site["d153_od"].append(atom.index)

    if not ml_atoms:
        raise ValueError(f"No ML residues matching {effective_resnames} found in topology")

    for pname in ("PA", "PB", "PG"):
        if pname in nuc_by_name:
            site[pname.lower()] = nuc_by_name[pname]
    site["o_phos"] = [nuc_by_name[name] for name in PHOSPHATE_O_NAMES if name in nuc_by_name]

    charge_sum = sum(
        nonbonded_force.getParticleParameters(idx)[0].value_in_unit(_elementary_charge())
        for idx in ml_atoms
    )
    ml_charge = int(round(charge_sum))

    ml_set = set(ml_atoms)
    atp_bonds = [
        (min(a1.index, a2.index), max(a1.index, a2.index))
        for a1, a2 in topology.bonds()
        if a1.index in ml_set and a2.index in ml_set
    ]
    return ml_atoms, ml_charge, site, atp_bonds


def _elementary_charge():
    from openmm import unit

    return unit.elementary_charge


def sanitize_topology_for_ml(topology, ml_atoms: list[int]):
    """Replace element=None on non-ML virtual sites (OPC EPW) for OpenMM-ML."""
    from openmm import app

    top_copy = copy.deepcopy(topology)
    ml_set = set(ml_atoms)
    dummy_h = app.Element.getBySymbol("H")
    for atom in top_copy.atoms():
        if atom.element is None:
            if atom.index in ml_set:
                raise RuntimeError(f"ML atom {atom.index} has element=None")
            atom.element = dummy_h
    return top_copy


def build_solute_topology(topology, solvent_resnames=SOLVENT_RESNAMES):
    """Extract protein + cofactor topology and matching atom indices."""
    from openmm import app

    solute_top = app.Topology()
    old_to_new: dict[int, object] = {}
    keep_indices: list[int] = []

    for chain in topology.chains():
        kept = [res for res in chain.residues() if res.name not in solvent_resnames]
        if not kept:
            continue
        new_chain = solute_top.addChain(chain.id)
        for res in kept:
            new_res = solute_top.addResidue(
                res.name,
                new_chain,
                id=res.id,
                insertionCode=res.insertionCode,
            )
            for atom in res.atoms():
                old_to_new[atom.index] = solute_top.addAtom(atom.name, atom.element, new_res)
                keep_indices.append(atom.index)

    for a1, a2 in topology.bonds():
        if a1.index in old_to_new and a2.index in old_to_new:
            solute_top.addBond(old_to_new[a1.index], old_to_new[a2.index])
    return solute_top, keep_indices


def measure_active_site(
    pos_nm: np.ndarray,
    site: dict,
    atp_bonds: list[tuple[int, int]],
    old_to_new: list[int] | dict[int, int] | None = None,
) -> tuple[float, ...]:
    """Compute ATP-Mg2+ coordination and catalytic K42-E60 metrics (nm)."""

    def map_idx(idx: int) -> int:
        return old_to_new[idx] if old_to_new is not None else idx

    def dist(a_key: str, b_key: str) -> float:
        ia, ib = site.get(a_key), site.get(b_key)
        if ia is None or ib is None:
            return float("nan")
        return float(np.linalg.norm(pos_nm[map_idx(ia)] - pos_nm[map_idx(ib)]))

    mg_idx = site.get("mg")
    o_phos = site.get("o_phos") or []
    d153 = site.get("d153_od") or []
    k42_idx = site.get("k42_nz")

    mg_min_o = (
        float(min(np.linalg.norm(pos_nm[map_idx(mg_idx)] - pos_nm[map_idx(i)]) for i in o_phos))
        if mg_idx is not None and o_phos
        else float("nan")
    )
    mg_d153 = (
        float(min(np.linalg.norm(pos_nm[map_idx(mg_idx)] - pos_nm[map_idx(i)]) for i in d153))
        if mg_idx is not None and d153
        else float("nan")
    )
    atp_k42 = (
        float(min(np.linalg.norm(pos_nm[map_idx(k42_idx)] - pos_nm[map_idx(i)]) for i in o_phos))
        if k42_idx is not None and o_phos
        else float("nan")
    )
    max_bond = (
        float(max(np.linalg.norm(pos_nm[map_idx(j)] - pos_nm[map_idx(i)]) for i, j in atp_bonds))
        if atp_bonds
        else float("nan")
    )
    return (
        dist("mg", "pa"),
        dist("mg", "pb"),
        dist("mg", "pg"),
        mg_min_o,
        mg_d153,
        atp_k42,
        dist("k42_nz", "e60_cd"),
        max_bond,
    )


def select_openmm_platform(system, preferred: str = PREFERRED_PLATFORM):
    """Select CUDA -> OpenCL -> CPU platform verified against the system."""
    import openmm

    available = [
        openmm.Platform.getPlatform(i).getName() for i in range(openmm.Platform.getNumPlatforms())
    ]
    candidates = [preferred] if preferred else ["CUDA", "OpenCL", "CPU", "Reference"]
    for name in candidates:
        if name not in available:
            continue
        plat = openmm.Platform.getPlatformByName(name)
        props = {"Precision": "mixed"} if name in ("CUDA", "OpenCL") else {}
        try:
            integ = openmm.VerletIntegrator(0.001)
            ctx = openmm.Context(system, integ, plat, props)
            del ctx
            del integ
            return plat, props
        except Exception:
            continue
    return openmm.Platform.getPlatformByName("Reference"), {}


def _ensure_mace_polar_volume_batch() -> None:
    """Work around openmmml 1.8 scalar volume tensor bug with graph_longrange."""
    from openmmml.models import macepotential

    orig_compute = macepotential._computeMACE
    if getattr(orig_compute, "_colabmda_patched", False):
        return

    class _ModelProxy:
        def __init__(self, wrapped):
            self._wrapped = wrapped

        def __getattr__(self, name):
            return getattr(self._wrapped, name)

        def __call__(self, input_dict, *args, **kwargs):
            vol = input_dict.get("volume")
            if vol is not None and getattr(vol, "ndim", None) == 0:
                input_dict = dict(input_dict)
                input_dict["volume"] = vol.reshape(1)
            return self._wrapped(input_dict, *args, **kwargs)

    def _patched_compute(state, model, *args, **kwargs):
        return orig_compute(state, _ModelProxy(model), *args, **kwargs)

    _patched_compute._colabmda_patched = True
    macepotential._computeMACE = _patched_compute


def _build_mixed_bundle(paths: dict[str, Path], model_name: str) -> dict:
    """Load AMBER inputs and assemble the MACE-Polar hybrid ML/MM OpenMM system."""
    import openmm
    from openmm import app, unit
    from openmmml import MLPotential

    for key in ("prmtop", "inpcrd", "eq_npt_state"):
        if not paths[key].exists():
            raise FileNotFoundError(
                f"Missing required input {paths[key]}; run cmda prep and eq first"
            )

    prmtop = app.AmberPrmtopFile(str(paths["prmtop"]))
    classical_sys = prmtop.createSystem(
        nonbondedMethod=app.PME,
        nonbondedCutoff=1.0 * unit.nanometer,
        constraints=app.HBonds,
        rigidWater=True,
        ewaldErrorTolerance=0.0005,
    )
    strip_barostat(classical_sys)

    nb = next(f for f in classical_sys.getForces() if isinstance(f, openmm.NonbondedForce))
    ml_atoms, ml_charge, site, atp_bonds = select_ml_region(prmtop.topology, nb)
    sanitized_top = sanitize_topology_for_ml(prmtop.topology, ml_atoms)

    _ensure_mace_polar_volume_batch()
    potential = MLPotential(model_name)
    info = potential.createMixedSystem(
        sanitized_top,
        classical_sys,
        ml_atoms,
        removeConstraints=False,
        embedding="mechanical",
        precision="single",
        charge=ml_charge,
        multiplicity=1,
        returnInfo=True,
    )
    mixed_sys = info["system"]
    strip_barostat(mixed_sys)
    solute_top, solute_idx = build_solute_topology(prmtop.topology)
    old_to_new = info["oldToNew"]
    solute_idx_mixed = [old_to_new[i] for i in solute_idx]
    plat, props = select_openmm_platform(mixed_sys)

    return {
        "prmtop": prmtop,
        "system": mixed_sys,
        "old_to_new": old_to_new,
        "solute_top": solute_top,
        "solute_idx": solute_idx_mixed,
        "ml_atoms": ml_atoms,
        "ml_charge": ml_charge,
        "site": site,
        "atp_bonds": atp_bonds,
        "dof": system_dof(mixed_sys),
        "platform": plat,
        "platform_props": props,
    }


def _run_mlmm_equilibration(
    bundle: dict,
    paths: dict[str, Path],
    eq_ps: float,
    dt_fs: float,
    seed: int,
) -> None:
    """Run short local minimization + NVT ML/MM relaxation if not already saved."""
    import openmm
    from openmm import app, unit

    if not paths["npt_state"].exists():
        paths["npt_state"].parent.mkdir(parents=True, exist_ok=True)
        paths["npt_state"].write_text(
            paths["eq_npt_state"].read_text(encoding="utf-8"),
            encoding="utf-8",
        )

    if paths["mlip_eq_state"].exists() and paths["mlip_eq_pdb"].exists():
        append_log(paths["sim_log"], ["Reusing completed ML/MM NVT equilibration state."])
        return

    paths["mlip_eq_dir"].mkdir(parents=True, exist_ok=True)
    init_state = openmm.XmlSerializer.deserialize(paths["npt_state"].read_text(encoding="utf-8"))
    dt_ps = dt_fs / 1000.0
    n_steps = max(10, int(round(eq_ps / dt_ps)))
    log_stride = max(1, min(n_steps, int(round(0.05 / dt_ps))))

    integ = openmm.LangevinMiddleIntegrator(
        300.0 * unit.kelvin, 5.0 / unit.picosecond, dt_ps * unit.picosecond
    )
    integ.setRandomNumberSeed(seed)
    ctx = openmm.Context(bundle["system"], integ, bundle["platform"], bundle["platform_props"])
    ctx.setPeriodicBoxVectors(*init_state.getPeriodicBoxVectors())
    ctx.setPositions(init_state.getPositions())
    openmm.LocalEnergyMinimizer.minimize(ctx, maxIterations=50)
    ctx.setVelocitiesToTemperature(300.0 * unit.kelvin, seed)

    rows = []
    step = 0
    while step <= n_steps:
        st = ctx.getState(getPositions=True, getEnergy=True)
        pos_nm = st.getPositions(asNumpy=True).value_in_unit(unit.nanometer)
        ep = st.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)
        ek = st.getKineticEnergy().value_in_unit(unit.kilojoule_per_mole)
        temp_k = 2.0 * ek / (bundle["dof"] * GAS_CONST_KJ)
        sb = measure_active_site(pos_nm, bundle["site"], bundle["atp_bonds"], bundle["old_to_new"])
        rows.append([step, round(step * dt_ps, 6), ep, ek, ep + ek, temp_k, *sb, 0.0])
        if step >= n_steps:
            break
        advance = min(log_stride, n_steps - step)
        integ.step(advance)
        step += advance

    fin_st = ctx.getState(getPositions=True, getVelocities=True, getEnergy=True)
    fin_pos = fin_st.getPositions(asNumpy=True).value_in_unit(unit.nanometer)
    with paths["mlip_eq_pdb"].open("w", encoding="utf-8") as handle:
        app.PDBFile.writeFile(
            bundle["solute_top"],
            fin_pos[bundle["solute_idx"]] * unit.nanometer,
            handle,
            keepIds=True,
        )
    atomic_write_text(paths["mlip_eq_state"], openmm.XmlSerializer.serialize(fin_st))
    del ctx
    del integ

    with paths["mlip_eq_log"].open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(THERMO_HEADER)
        writer.writerows(rows)

    append_log(
        paths["sim_log"],
        [
            f"ML/MM NVT equilibration finished: {n_steps * dt_ps:.3f} ps "
            f"(dt={dt_fs} fs, platform={bundle['platform'].getName()})"
        ],
    )


def _completed_chunks(chunks_dir: Path) -> int:
    count = 0
    while True:
        tag = f"{count + 1:04d}"
        if (chunks_dir / f"{tag}.dcd").exists() and (chunks_dir / f"{tag}.log").exists():
            count += 1
        else:
            return count


def _run_production_chunks(
    bundle: dict,
    paths: dict[str, Path],
    settings: dict,
    dt_fs: float,
    seed: int,
) -> float:
    """Run auto-resuming chunked ML/MM production MD and return mean ns/day."""
    import openmm
    from openmm import app, unit

    paths["chunks_dir"].mkdir(parents=True, exist_ok=True)
    dt_ps = dt_fs / 1000.0
    total_steps = max(1, int(round(settings["total_ps"] / dt_ps)))
    chunk_steps = max(1, int(round(settings["chunk_ps"] / dt_ps)))
    traj_steps = max(1, int(round(settings["traj_ps"] / dt_ps)))
    mon_steps = max(1, int(round(settings["monitor_ps"] / dt_ps)))
    n_chunks = (total_steps + chunk_steps - 1) // chunk_steps

    done_chunks = _completed_chunks(paths["chunks_dir"])
    if done_chunks >= n_chunks:
        print(f"[MLIP] Production already complete ({done_chunks}/{n_chunks} chunks).")
        return _read_last_speed(paths["chunks_dir"], done_chunks)

    if done_chunks > 0 and paths["state_xml"].exists():
        resume_source = paths["state_xml"]
        print(f"[MLIP] Resuming from chunk {done_chunks:04d} ({paths['state_xml'].name}).")
    else:
        done_chunks = 0
        resume_source = paths["mlip_eq_state"]

    start_state = openmm.XmlSerializer.deserialize(resume_source.read_text(encoding="utf-8"))
    integ = openmm.LangevinMiddleIntegrator(
        300.0 * unit.kelvin, 1.0 / unit.picosecond, dt_ps * unit.picosecond
    )
    integ.setRandomNumberSeed(seed + done_chunks)
    ctx = openmm.Context(bundle["system"], integ, bundle["platform"], bundle["platform_props"])
    ctx.setPeriodicBoxVectors(*start_state.getPeriodicBoxVectors())
    ctx.setPositions(start_state.getPositions())
    if start_state.getVelocities() is not None:
        ctx.setVelocities(start_state.getVelocities())

    last_speed = 0.0
    for chunk_idx in range(done_chunks + 1, n_chunks + 1):
        tag = f"{chunk_idx:04d}"
        steps_before = (chunk_idx - 1) * chunk_steps
        steps_in_chunk = min(chunk_steps, total_steps - steps_before)
        dcd_tmp = paths["chunks_dir"] / f".{tag}.dcd.tmp"
        log_tmp = paths["chunks_dir"] / f".{tag}.log.tmp"
        dcd_fin = paths["chunks_dir"] / f"{tag}.dcd"
        log_fin = paths["chunks_dir"] / f"{tag}.log"

        t0 = perf_counter()
        rows = []
        with dcd_tmp.open("wb") as dcd_f:
            dcd = app.DCDFile(dcd_f, bundle["solute_top"], dt_ps * traj_steps * unit.picosecond)
            step = 0
            next_mon = mon_steps
            next_traj = traj_steps
            while step < steps_in_chunk:
                next_step = min(next_mon, next_traj, steps_in_chunk)
                integ.step(next_step - step)
                step = next_step
                global_step = steps_before + step
                need_mon = step == next_mon or step == steps_in_chunk
                need_traj = step == next_traj or step == steps_in_chunk
                st = ctx.getState(getPositions=True, getEnergy=need_mon)
                pos_nm = st.getPositions(asNumpy=True).value_in_unit(unit.nanometer)
                if need_mon:
                    ep = st.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)
                    ek = st.getKineticEnergy().value_in_unit(unit.kilojoule_per_mole)
                    temp_k = 2.0 * ek / (bundle["dof"] * GAS_CONST_KJ)
                    sb = measure_active_site(
                        pos_nm,
                        bundle["site"],
                        bundle["atp_bonds"],
                        bundle["old_to_new"],
                    )
                    elapsed_s = max(perf_counter() - t0, 1e-6)
                    ns_per_day = ((step * dt_ps) / 1000.0) / (elapsed_s / 86400.0)
                    last_speed = ns_per_day
                    rows.append(
                        [
                            global_step,
                            round(global_step * dt_ps, 6),
                            ep,
                            ek,
                            ep + ek,
                            temp_k,
                            *sb,
                            ns_per_day,
                        ]
                    )
                    if step == next_mon:
                        next_mon += mon_steps
                if need_traj:
                    dcd.writeModel(pos_nm[bundle["solute_idx"]] * unit.nanometer)
                    if step == next_traj:
                        next_traj += traj_steps

        with log_tmp.open("w", newline="", encoding="utf-8") as csv_f:
            writer = csv.writer(csv_f)
            writer.writerow(THERMO_HEADER)
            writer.writerows(rows)

        chk_state = ctx.getState(getPositions=True, getVelocities=True, getEnergy=True)
        atomic_write_text(paths["state_xml"], openmm.XmlSerializer.serialize(chk_state))
        os.replace(dcd_tmp, dcd_fin)
        os.replace(log_tmp, log_fin)
        msg = (
            f"Chunk {tag}/{n_chunks:04d} committed "
            f"({(steps_before + steps_in_chunk) * dt_ps:.3f} ps | {last_speed:.2f} ns/day)"
        )
        print(f"[MLIP] {msg}")
        append_log(paths["sim_log"], [msg])

    del ctx
    del integ
    return last_speed


def _read_last_speed(chunks_dir: Path, n_chunks: int) -> float:
    import pandas as pd

    speeds = []
    for idx in range(1, n_chunks + 1):
        df = pd.read_csv(chunks_dir / f"{idx:04d}.log")
        if "ns_per_day" in df and not df["ns_per_day"].empty:
            speeds.append(float(df["ns_per_day"].iloc[-1]))
    return float(np.mean(speeds)) if speeds else 0.0


def _merge_and_analyze(
    bundle: dict,
    paths: dict[str, Path],
    ns_per_day: float,
    model_name: str,
) -> None:
    """Merge solute chunk DCDs and compute RMSD, active-site CSVs, and PNGs."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import MDAnalysis as mda
    import pandas as pd
    from MDAnalysis.analysis import align
    from openmm import app, unit

    paths["merge_dir"].mkdir(parents=True, exist_ok=True)
    paths["tables_dir"].mkdir(parents=True, exist_ok=True)
    paths["figures_dir"].mkdir(parents=True, exist_ok=True)

    chunk_dcds = sorted(paths["chunks_dir"].glob("*.dcd"))
    chunk_logs = sorted(paths["chunks_dir"].glob("*.log"))
    if not chunk_dcds or not chunk_logs:
        raise FileNotFoundError(f"No chunk outputs found in {paths['chunks_dir']}")

    paths["merged_pdb"].write_text(
        paths["mlip_eq_pdb"].read_text(encoding="utf-8"), encoding="utf-8"
    )
    u_chunks = mda.Universe(str(paths["merged_pdb"]), [str(p) for p in chunk_dcds])
    dt_ps = float(u_chunks.trajectory.dt)
    merged_tmp = paths["merged_dcd"].with_name(".stripped.dcd.tmp")
    with merged_tmp.open("wb") as handle:
        dcd_writer = app.DCDFile(handle, bundle["solute_top"], max(dt_ps, 0.001) * unit.picosecond)
        for ts in u_chunks.trajectory:
            dcd_writer.writeModel((ts.positions / 10.0) * unit.nanometer)
    os.replace(merged_tmp, paths["merged_dcd"])

    thermo_df = pd.concat([pd.read_csv(p) for p in chunk_logs], ignore_index=True)
    thermo_df.to_csv(paths["active_site_csv"], index=False)

    u = mda.Universe(str(paths["merged_pdb"]), str(paths["merged_dcd"]))
    ref = mda.Universe(str(paths["merged_pdb"]))
    lig_name = str(bundle["site"].get("ligand_resname") or "ATP")
    ca, ref_ca = u.select_atoms("name CA"), ref.select_atoms("name CA")
    atp = u.select_atoms(f"resname {lig_name} and not name H*")
    ref_atp = ref.select_atoms(f"resname {lig_name} and not name H*")
    ref_ca_pos = ref_ca.positions - ref_ca.center_of_mass()
    ref_atp_pos = ref_atp.positions - ref_ca.center_of_mass() if len(ref_atp) else np.empty((0, 3))

    rmsd_rows = []
    for idx, _ts in enumerate(u.trajectory):
        t_ps = round((idx + 1) * max(dt_ps, 1e-6), 6)
        ca_com = ca.center_of_mass()
        rot, ca_rmsd_a = align.rotation_matrix(ca.positions - ca_com, ref_ca_pos)
        if len(atp):
            atp_aligned = (atp.positions - ca_com) @ rot.T
            atp_rmsd_nm = (
                float(np.sqrt(np.mean(np.sum((atp_aligned - ref_atp_pos) ** 2, axis=-1)))) / 10.0
            )
        else:
            atp_rmsd_nm = float("nan")
        rmsd_rows.append(
            {
                "frame": idx + 1,
                "time_ps": t_ps,
                "ca_rmsd_nm": float(ca_rmsd_a) / 10.0,
                "ca_rg_nm": float(ca.radius_of_gyration()) / 10.0,
                "atp_rmsd_nm": atp_rmsd_nm,
            }
        )

    rmsd_df = pd.DataFrame(rmsd_rows)
    rmsd_df.to_csv(paths["rmsd_csv"], index=False)

    summary_row = {
        "model": model_name,
        "frames": len(rmsd_df),
        "total_ps": float(thermo_df["time_ps"].max()),
        "temp_mean_K": float(thermo_df["temp_K"].mean()),
        "temp_std_K": float(thermo_df["temp_K"].std(ddof=0)),
        "ca_rmsd_mean_nm": float(rmsd_df["ca_rmsd_nm"].mean()),
        "ca_rg_mean_nm": float(rmsd_df["ca_rg_nm"].mean()),
        "atp_rmsd_mean_nm": float(rmsd_df["atp_rmsd_nm"].mean()),
        "mg_min_o_atp_nm": float(thermo_df["mg_min_o_atp_nm"].mean()),
        "mg_d153_od_nm": float(thermo_df["mg_d153_od_nm"].mean()),
        "k42_e60_nz_cd_nm": float(thermo_df["k42_e60_nz_cd_nm"].mean()),
        "max_atp_bond_nm": float(thermo_df["max_atp_bond_nm"].max()),
        "ns_per_day": ns_per_day,
    }
    pd.DataFrame([summary_row]).to_csv(paths["summary_csv"], index=False)

    summary_text = "\n".join(
        [
            f"model={model_name}",
            f"ligand={lig_name}",
            f"platform={bundle['platform'].getName()}",
            f"ml_atoms={len(bundle['ml_atoms'])}",
            f"ml_charge={bundle['ml_charge']}",
            f"frames={summary_row['frames']}",
            f"total_ps={summary_row['total_ps']:.3f}",
            f"temp_mean_K={summary_row['temp_mean_K']:.2f}",
            f"ca_rmsd_mean_nm={summary_row['ca_rmsd_mean_nm']:.4f}",
            f"atp_rmsd_mean_nm={summary_row['atp_rmsd_mean_nm']:.4f}",
            f"mg_min_o_atp_nm={summary_row['mg_min_o_atp_nm']:.4f}",
            f"mg_d153_od_nm={summary_row['mg_d153_od_nm']:.4f}",
            f"k42_e60_nz_cd_nm={summary_row['k42_e60_nz_cd_nm']:.4f}",
            f"max_atp_bond_nm={summary_row['max_atp_bond_nm']:.4f}",
            f"ns_per_day={summary_row['ns_per_day']:.2f}",
        ]
    )
    atomic_write_text(paths["summary_txt"], summary_text + "\n")

    # Figure 1: Temperature, C-alpha RMSD, and nucleotide heavy-atom RMSD
    fig, axes = plt.subplots(1, 3, figsize=(13.5, 4.0))
    axes[0].plot(thermo_df["time_ps"], thermo_df["temp_K"], lw=1.4, color="#2563eb")
    axes[0].axhline(300.0, color="#ef4444", ls="--", lw=1.0, label="Target 300 K")
    axes[0].set(xlabel="Time (ps)", ylabel="Temperature (K)", title="NVT Temperature")
    axes[0].legend(fontsize=8)
    axes[1].plot(rmsd_df["time_ps"], rmsd_df["ca_rmsd_nm"], lw=1.5, color="#1e293b")
    axes[1].set(xlabel="Time (ps)", ylabel="CA RMSD (nm)", title="Backbone CA RMSD")
    axes[2].plot(rmsd_df["time_ps"], rmsd_df["atp_rmsd_nm"], lw=1.5, color="#0f766e")
    axes[2].set(
        xlabel="Time (ps)", ylabel=f"{lig_name} RMSD (nm)", title=f"{lig_name} Pocket Stability"
    )
    fig.tight_layout()
    fig.savefig(paths["fig_thermo_rmsd"], dpi=300)
    plt.close(fig)

    # Figure 2: Mg2+ to nucleotide phosphate coordination
    fig, axes = plt.subplots(1, 3, figsize=(13.5, 4.0))
    has_pg = thermo_df["mg_pg_nm"].notna().any()
    mg_panels = (
        (
            ("mg_pa_nm", "Mg2+ - P_alpha"),
            ("mg_pb_nm", "Mg2+ - P_beta"),
            ("mg_pg_nm", "Mg2+ - P_gamma"),
        )
        if has_pg
        else (
            ("mg_pa_nm", "Mg2+ - P_alpha"),
            ("mg_pb_nm", "Mg2+ - P_beta"),
            ("mg_min_o_atp_nm", f"Mg2+ - {lig_name} O (min)"),
        )
    )
    for ax, (col, label) in zip(axes, mg_panels):
        ax.plot(thermo_df["time_ps"], thermo_df[col], lw=1.4, color="#2563eb")
        ax.set(xlabel="Time (ps)", ylabel="Distance (nm)", title=label)
    fig.tight_layout()
    fig.savefig(paths["fig_mg_coord"], dpi=300)
    plt.close(fig)

    # Figure 3: Active-site coordination & ML geometry stability
    fig, axes = plt.subplots(1, 3, figsize=(13.5, 4.0))
    has_kinase_site = (
        thermo_df["mg_d153_od_nm"].notna().any() and thermo_df["k42_e60_nz_cd_nm"].notna().any()
    )
    if has_kinase_site:
        for ax, col, label in zip(
            axes,
            ("mg_min_o_atp_nm", "mg_d153_od_nm", "k42_e60_nz_cd_nm"),
            (f"Mg2+ - {lig_name} O", "Mg2+ - D153 OD", "K42 NZ - E60 CD"),
        ):
            ax.plot(thermo_df["time_ps"], thermo_df[col], lw=1.5, color="#7c3aed")
            ax.set(xlabel="Time (ps)", ylabel="Distance (nm)", title=label)
    else:
        axes[0].plot(thermo_df["time_ps"], thermo_df["mg_min_o_atp_nm"], lw=1.5, color="#7c3aed")
        axes[0].set(xlabel="Time (ps)", ylabel="Distance (nm)", title=f"Mg2+ - {lig_name} O")
        axes[1].plot(thermo_df["time_ps"], thermo_df["max_atp_bond_nm"], lw=1.5, color="#0f766e")
        axes[1].set(
            xlabel="Time (ps)", ylabel="Bond length (nm)", title=f"Max {lig_name} Covalent Bond"
        )
        axes[2].plot(rmsd_df["time_ps"], rmsd_df["ca_rg_nm"], lw=1.5, color="#1e293b")
        axes[2].set(xlabel="Time (ps)", ylabel="Rg (nm)", title="Backbone Radius of Gyration")
    fig.tight_layout()
    fig.savefig(paths["fig_active_site"], dpi=300)
    plt.close(fig)

    append_log(paths["ana_log"], [summary_text])


def run_workflow() -> dict[str, Path]:
    """Execute ML/MM setup, NVT relaxation, chunked MD, merge, and analysis."""
    settings = load_settings()
    paths = resolve_paths()
    bundle = _build_mixed_bundle(paths, MODEL)
    append_log(
        paths["sim_log"],
        [
            f"MLIP start: state={STATE} variant={VARIANT} run={RUN} model={MODEL}",
            f"ml_atoms={len(bundle['ml_atoms'])} ml_charge={bundle['ml_charge']} "
            f"platform={bundle['platform'].getName()}",
        ],
    )
    _run_mlmm_equilibration(bundle, paths, settings["eq_ps"], DT_FS, SEED)
    speed = _run_production_chunks(bundle, paths, settings, DT_FS, SEED)
    _merge_and_analyze(bundle, paths, speed, MODEL)
    append_log(
        paths["sim_log"],
        [
            f"MLIP complete: state={STATE} variant={VARIANT} run={RUN} model={MODEL}",
            f"ml_charge={bundle['ml_charge']} total_ps={settings['total_ps']:.3f} "
            f"platform={bundle['platform'].getName()} summary={paths['summary_txt']}",
        ],
    )
    print(f"[MLIP] Complete. Summary written to {paths['summary_txt']}")
    return paths


if __name__ == "__main__":
    run_workflow()
