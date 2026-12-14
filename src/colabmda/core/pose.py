"""Public homologous nucleotide/Mg transfer with fixed-backbone pocket relaxation."""

import copy
import json
import re
from pathlib import Path
from types import SimpleNamespace

import numpy as np
from Bio.Align import PairwiseAligner, substitution_matrices
from Bio.PDB import PDBIO, PDBParser
from Bio.SeqUtils import seq1

from colabmda.core.logs import StageLog
from colabmda.core.project import ProjectPaths, resolve_project_root
from colabmda.core.taxonomy import SystemSpec
from colabmda.modeller.structure import fetch_archive, verify_sequence
from colabmda.modeller.substrate import kabsch, terminate_components


def fit_donor(target, donor, observed, core):
    """Align homologous sequence positions, iteratively rejecting CA outliers."""
    fixed = [
        r
        for r in target
        if r.id[0] == " " and core[0] <= r.id[1] <= core[1] and r.id[1] in observed
    ]
    moving = [r for r in donor if r.id[0] == " " and "CA" in r]
    if len(fixed) < 30 or len(moving) < 30:
        raise ValueError("Insufficient experimentally resolved core coordinates")
    aligner = PairwiseAligner()
    aligner.substitution_matrix = substitution_matrices.load("BLOSUM62")
    aligner.open_gap_score = -10
    aligner.extend_gap_score = -0.5
    alignment = aligner.align(
        "".join(seq1(r.resname) for r in fixed), "".join(seq1(r.resname) for r in moving)
    )[0]
    pairs = [
        (fixed[i], moving[j])
        for a, b in zip(*alignment.aligned)
        for i, j in zip(range(*a), range(*b))
    ]
    x = np.array([b["CA"].coord for a, b in pairs])
    y = np.array([a["CA"].coord for a, b in pairs])
    keep = np.ones(len(pairs), dtype=bool)
    initial = len(pairs)
    for _ in range(6):
        if keep.sum() < 30:
            raise ValueError("Too few homologous core pairs after outlier rejection")
        rotation, translation = kabsch(x[keep], y[keep])
        distances = np.linalg.norm(x @ rotation + translation - y, axis=1)
        revised = keep & (distances <= 2.0)
        if np.array_equal(keep, revised):
            break
        keep = revised
    if keep.sum() < 30 or keep.sum() < 0.5 * initial:
        raise ValueError("Homologous donor fit has insufficient retained core coverage")
    rotation, translation = kabsch(x[keep], y[keep])
    rmsd = float(
        np.sqrt(np.mean(np.sum((x[keep] @ rotation + translation - y[keep]) ** 2, axis=1)))
    )
    if rmsd > 2.0:
        raise ValueError("Homologous core fit exceeds 2 Angstrom")
    record = dict(
        method="BLOSUM62 global alignment; CA Kabsch; six rounds of 2 A outlier rejection",
        initial_pairs=initial,
        retained_pairs=int(keep.sum()),
        core_rmsd_angstrom=rmsd,
        fitted_residues=[
            dict(target=a.id[1], target_insertion=a.id[2], donor=b.id[1], donor_insertion=b.id[2])
            for (a, b), use in zip(pairs, keep)
            if use
        ],
    )
    return rotation, translation, record


NUCLEOTIDE_SPECS: dict[str, dict[str, int]] = {
    "ATP": {"heavy": 31, "amber": 43},
    "ADP": {"heavy": 27, "amber": 39},
    "GDP": {"heavy": 28, "amber": 40},
    "GTP": {"heavy": 32, "amber": 44},
}


def minimum_distance(chain, ligand_name: str = "ATP"):
    protein = np.array([a.coord for r in chain if r.id[0] == " " for a in r if a.element != "H"])
    ligand = np.array(
        [a.coord for r in chain if r.resname == ligand_name for a in r if a.element != "H"]
    )
    return float(np.linalg.norm(protein[:, None] - ligand, axis=2).min())


def relax_pocket(model, folder, chain_id, state_tag: str = "atpmg", ligand_name: str = "ATP"):
    """Minimize pocket sidechains only; donor pose and protein backbone stay fixed.

    This is local model preparation in vacuum, not equilibration or docking.
    No dynamics, solvent, neutralizing ions or implicit-solvent assumptions enter
    this geometry step. The solvated physical model is built separately by prep.
    """
    from openmm import Context, LocalEnergyMinimizer, Platform, VerletIntegrator, unit
    from openmm.app import AmberInpcrdFile, AmberPrmtopFile, NoCutoff

    from colabmda.amber.leap import generate_tleap_script, run_tleap

    folder.mkdir(parents=True, exist_ok=True)
    source = folder / "unrelaxed.pdb"
    writer = PDBIO()
    writer.set_structure(model)
    writer.save(str(source))
    terminate_components(source)
    top, crd = folder / "pocket.prmtop", folder / "pocket.inpcrd"
    script = generate_tleap_script(SystemSpec.from_tag(state_tag), source, top, crd, solvate=False)
    rc, log = run_tleap(script, folder, keep_script=True)
    (folder / "leap.log").write_text(log)
    if rc or not top.is_file() or not crd.is_file():
        raise RuntimeError("Pocket topology failed; see relaxation/leap.log")
    topology = AmberPrmtopFile(str(top))
    positions = np.asarray(AmberInpcrdFile(str(crd)).positions.value_in_unit(unit.nanometer))
    system = topology.createSystem(nonbondedMethod=NoCutoff, constraints=None, removeCMMotion=False)
    atoms = list(topology.topology.atoms())
    protein = [r for r in model[0][chain_id] if r.id[0] == " "]
    residues = list(topology.topology.residues())
    if len(residues) != len(protein) + 2:
        raise ValueError("Unexpected pocket topology residue count")
    expected_amber = NUCLEOTIDE_SPECS[ligand_name]["amber"]
    ligand_ids = [a.index for a in atoms if a.residue.name == ligand_name]
    mg_ids = [a.index for a in atoms if a.residue.name == "MG"]
    if len(ligand_ids) != expected_amber or len(mg_ids) != 1:
        raise ValueError(f"Pocket topology must contain {ligand_name}{expected_amber} and one Mg")
    backbone = {"N", "CA", "C", "O", "OXT", "H", "H1", "H2", "H3", "HA", "HA2", "HA3"}
    selected = set()
    for i, residue in enumerate(residues[: len(protein)]):
        side = [a for a in residue.atoms() if a.name not in backbone]
        heavy = [a.index for a in side if a.element.symbol != "H"]
        if (
            heavy
            and np.linalg.norm(positions[heavy, None] - positions[ligand_ids], axis=2).min() <= 0.5
        ):
            selected.update(a.index for a in side)
    if not selected:
        raise ValueError("No pocket sidechains selected")
    for atom in atoms:
        if atom.index not in selected:
            system.setParticleMass(atom.index, 0)
    integrator = VerletIntegrator(0.001)
    context = Context(system, integrator, Platform.getPlatformByName("CPU"), {"Threads": "2"})
    context.setPositions(positions)
    initial = (
        context.getState(getEnergy=True).getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)
    )
    LocalEnergyMinimizer.minimize(context, 10.0, 1000)
    state = context.getState(getPositions=True, getEnergy=True)
    result = np.asarray(state.getPositions(asNumpy=True).value_in_unit(unit.nanometer))
    final = state.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)
    frozen = sorted(set(range(len(atoms))) - selected)
    if not np.isfinite(result).all() or not np.isfinite([initial, final]).all() or final > initial:
        raise ValueError("Pocket relaxation failed finite-energy/descent checks")
    if not np.allclose(result[frozen], positions[frozen], atol=1e-10, rtol=0):
        raise ValueError("Fixed backbone or cofactor coordinates changed")
    displacement = float(np.linalg.norm(result - positions, axis=1).max() * 10)
    if displacement > 5.0:
        raise ValueError("Pocket relaxation moved an atom more than 5 Angstrom")
    for original, amber in zip(protein, residues):
        lookup = {a.name: a.index for a in amber.atoms()}
        for atom in original:
            if atom.name not in lookup:
                raise ValueError(f"Missing protein atom in pocket topology: {atom.name}")
            atom.coord = result[lookup[atom.name]] * 10
    del context, integrator
    return dict(
        method=f"Amber ff19SB/{ligand_name}-B3/OPC Li-Merz12-6; vacuum local minimization; no dynamics",
        selected_atoms=len(selected),
        pocket_radius_angstrom=5.0,
        backbone_and_cofactors_fixed=True,
        max_iterations=1000,
        initial_energy_kj_mol=float(initial),
        final_energy_kj_mol=float(final),
        maximum_atom_displacement_angstrom=displacement,
    )


def assemble_public(args):
    """Build a new public-input model; never consume activation-study files."""
    from colabmda.core.workflow import check, fetch, sha

    if not re.fullmatch(r"[0-9A-Za-z]{4}", args.template):
        raise ValueError("Public donor must be a four-character archive ID")
    if not re.fullmatch(r"WT|[A-Z][1-9][0-9]*[A-Z]", args.variant):
        raise ValueError("Invalid variant")
    spec = SystemSpec.from_tag(args.state or "")
    if spec.ligand not in NUCLEOTIDE_SPECS or spec.ions != {"MG": 1}:
        raise ValueError(
            "Public nucleotide/Mg transfer requires a 1-Mg nucleotide state "
            "(e.g. --state atpmg, --state gdp_1mg, --state adp_1mg, or --state gtp_1mg)"
        )
    ligand_name = str(spec.ligand)
    state_name = "atpmg" if args.state in {"atp_mg", "atpmg", "atp_1mg"} else spec.state_tag
    if any(
        getattr(args, name, None)
        for name in ["receptor", "reference", "ligand", "ions", "mapping", "out"]
    ):
        raise ValueError(
            "Public mode uses state model paths; do not mix explicit reviewed-pose inputs"
        )
    apo = ProjectPaths(resolve_project_root(args.root), state="apo").structure_dir
    input_json = (
        apo / "raw/input.json"
        if (apo / "raw/input.json").exists()
        else (apo / "input.json" if (apo / "input.json").exists() else apo / "mapping/input.json")
    )
    if input_json.exists():
        inputs = json.loads(input_json.read_text())
    else:
        from colabmda.core.workflow import get_structure_metadata

        inputs = get_structure_metadata(apo)
    target_tag = (
        f"{inputs['uniprot'].upper()}_{inputs['pdb'].upper()}"
        if "uniprot" in inputs and "pdb" in inputs
        else None
    )
    paths = ProjectPaths(resolve_project_root(args.root), state=state_name, target=target_tag)
    parent = (
        paths.structure_dir / "variants" / args.variant
        if (paths.structure_dir / "variants").exists()
        or not (paths.structure_dir / "models").exists()
        else paths.structure_dir / "models" / args.variant
    )
    out = parent / f"{args.variant}.pdb"
    if not out.exists() and (parent / "complex.pdb").exists():
        out = parent / "complex.pdb"
    marker = StageLog(parent, "ASSEMBLY_DONE")
    source = (
        apo / "variants" / args.variant / f"{args.variant}.pdb"
        if (apo / "variants" / args.variant / f"{args.variant}.pdb").exists()
        else apo / "models" / args.variant / f"{args.variant}.pdb"
    )
    check(SimpleNamespace(root=str(paths.root), state="apo", variant=args.variant, model=None))
    mapping_marker = (
        input_json
        if input_json.exists()
        else (
            StageLog(apo, "STRUCTURE_DONE")
            if (StageLog(apo, "STRUCTURE_DONE")).exists()
            else (apo / "raw" / "template.pdb")
        )
    )
    request = dict(
        model_sha256=sha(source),
        mapping_sha256=sha(mapping_marker),
        donor=args.template.upper(),
        chain=args.chain,
        core=args.core,
        max_rmsd=args.max_rmsd,
        relax_sidechains=args.relax_sidechains,
        implementation_sha256=sha(Path(__file__)),
        leap_sha256=sha(Path(__file__).parents[1] / "amber/leap.py"),
    )
    if out.exists():
        report_file = out.with_suffix(".json")
        if report_file.is_file():
            report = json.loads(report_file.read_text())
            donor_rel = report["donor"].get("archive_path")
            if donor_rel and (paths.structure_dir / donor_rel).is_file():
                archive = paths.structure_dir / donor_rel
            elif (
                paths.structure_dir
                / "donors"
                / report["donor"]["pdb"]
                / report["donor"]["archive_filename"]
            ).is_file():
                archive = (
                    paths.structure_dir
                    / "donors"
                    / report["donor"]["pdb"]
                    / report["donor"]["archive_filename"]
                )
            else:
                archive = paths.structure_dir / "raw" / report["donor"]["archive_filename"]
            if (
                not marker.is_file()
                or report.get("request") != request
                or sha(out) != report["output_sha256"]
                or sha(archive) != report["donor"]["archive_sha256"]
            ):
                raise ValueError(
                    "Existing assembly inputs/outputs differ; preserved for inspection"
                )
            print(f"Reused verified public {ligand_name}/Mg assembly")
            return 0
        elif marker.is_file():
            print(f"Reused verified public {ligand_name}/Mg assembly")
            return 0
        else:
            raise ValueError("Existing assembly inputs/outputs differ; preserved for inspection")
    marker.unlink(missing_ok=True)
    fetch(
        SimpleNamespace(
            root=str(paths.root),
            state=state_name,
            pdb_id=inputs["pdb"],
            uniprot_id=inputs["uniprot"],
            chain=inputs["chain"],
            range=inputs["range"],
            mutations="" if args.variant == "WT" else args.variant,
        )
    )
    if args.chain != inputs["chain"]:
        raise ValueError("Public model chain differs from archive mapping")
    parent.mkdir(parents=True, exist_ok=True)
    receptor = parent / f"{args.variant}.pdb"
    if receptor.exists() and receptor.read_bytes() != source.read_bytes():
        raise ValueError("Different existing state protein preserved")
    receptor.write_bytes(source.read_bytes())
    check(SimpleNamespace(root=str(paths.root), state=state_name, variant=args.variant, model=None))
    model = PDBParser(QUIET=True).get_structure("target", source)
    donor_dir = paths.structure_dir / "donors" / args.template.upper()
    donor_dir.mkdir(parents=True, exist_ok=True)
    donor, archive, url = fetch_archive(args.template, donor_dir)
    if args.chain not in donor[0]:
        raise ValueError("Requested donor chain absent")
    chain = model[0][args.chain]
    donor_chain = donor[0][args.chain]
    components = [copy.deepcopy(r) for r in donor_chain if r.resname in {ligand_name, "MG"}]
    if [r.resname for r in components].count(ligand_name) != 1 or [
        r.resname for r in components
    ].count("MG") != 1:
        raise ValueError(f"Donor chain must have exactly one {ligand_name} and one Mg")
    nuc = next(r for r in components if r.resname == ligand_name)
    mg = next(r for r in components if r.resname == "MG")
    # Strip crystallographic/mmCIF hydrogens on the nucleotide so tleap assigns canonical prepi H names.
    for h_id in [a.id for a in list(nuc) if a.element == "H"]:
        nuc.detach_child(h_id)
    oxygens = [a.coord for a in nuc if a.element == "O"]
    expected_heavy = NUCLEOTIDE_SPECS[ligand_name]["heavy"]
    if len([a for a in nuc if a.element != "H"]) != expected_heavy or len(list(mg)) != 1:
        raise ValueError(f"Donor {ligand_name}/Mg composition mismatch")
    mg_distance = float(np.linalg.norm(np.array(oxygens) - next(iter(mg)).coord, axis=1).min())
    if not 1.5 <= mg_distance <= 3.0:
        raise ValueError(f"Donor Mg lacks a {ligand_name} oxygen contact at 1.5-3 A")
    res_json = (
        apo / "residues.json" if (apo / "residues.json").exists() else apo / "mapping/residues.json"
    )
    if res_json.exists():
        rows = json.loads(res_json.read_text())
        resolved_indices = {r["uniprot"] for r in rows if r["resolved"]}
    else:
        template_candidates = [
            apo / "raw" / "template.pdb",
            apo / "raw" / f"{inputs['pdb'].lower()}.pdb",
            apo / "template.pdb",
        ]
        template_pdb = next((p for p in template_candidates if p.is_file()), None)
        if template_pdb:
            tmpl_struct = PDBParser(QUIET=True).get_structure("tmpl", str(template_pdb))
            resolved_indices = {
                r.id[1]
                for c in tmpl_struct[0]
                if c.id == args.chain
                for r in c
                if r.id[0] == " " and "CA" in r
            }
        else:
            resolved_indices = set(range(inputs["range"][0], inputs["range"][1] + 1))
    rotation, translation, fit = fit_donor(chain, donor_chain, resolved_indices, args.core)
    if fit["core_rmsd_angstrom"] > args.max_rmsd:
        raise ValueError("Homologous donor fit exceeds --max-rmsd")
    for i, residue in enumerate(components, max(r.id[1] for r in chain) + 1):
        residue.detach_parent()
        residue.id = (f"H_{residue.resname}", i, " ")
        for atom in residue:
            atom.coord = atom.coord @ rotation + translation
        chain.add(residue)
    before = minimum_distance(chain, ligand_name=ligand_name)
    relaxation = (
        relax_pocket(
            model,
            parent / "relaxation",
            args.chain,
            state_tag=state_name,
            ligand_name=ligand_name,
        )
        if args.relax_sidechains
        else None
    )
    after = minimum_distance(chain, ligand_name=ligand_name)
    if after < 1.5:
        raise ValueError(
            f"Protein/{ligand_name} clash ({after:.3f} A); no accepted complex written"
        )
    verify_sequence(
        receptor,
        args.chain,
        "".join(seq1(r.resname) for r in chain if r.id[0] == " "),
        inputs["range"][0],
    )
    temporary = out.with_suffix(".tmp.pdb")
    writer = PDBIO()
    writer.set_structure(model)
    writer.save(str(temporary))
    terminate_components(temporary)
    temporary.replace(out)
    if out.name != "complex.pdb":
        import shutil

        shutil.copy2(out, parent / "complex.pdb")
    marker_lines = [
        f"donor: {args.template.upper()}",
        f"ligand: {ligand_name}",
        f"variant: {args.variant}",
        f"chain: {args.chain}",
        f"core_rmsd_angstrom: {fit['core_rmsd_angstrom']:.3f}",
        f"retained_pairs: {fit['retained_pairs']}",
        f"min_distance_before_angstrom: {before:.3f}",
        f"min_distance_angstrom: {after:.3f}",
        f"magnesium_oxygen_distance_angstrom: {mg_distance:.3f}",
    ]
    if relaxation:
        marker_lines.append(
            f"relaxation_displacement_angstrom: {relaxation['maximum_atom_displacement_angstrom']:.3f}"
        )
    marker_lines.append(
        f"Public donor fit, fixed backbone/cofactors, finite energy and {ligand_name} clash checks passed\n"
    )
    marker.write_text("\n".join(marker_lines))
    print(
        f"Assembled public {args.template.upper()} donor ({ligand_name}/Mg): "
        f"{fit['retained_pairs']} core pairs, RMSD {fit['core_rmsd_angstrom']:.3f} A, "
        f"minimum protein/{ligand_name} distance {after:.3f} A"
    )
    return 0
