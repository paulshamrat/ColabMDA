"""CLI registration and lazy dispatch for `cmda screen` subcommands."""

from __future__ import annotations

import argparse

ROOT_HELP = "Override project root (defaults to current working directory)"


def register_screen_subparser(subparsers: argparse._SubParsersAction) -> None:
    """Register `cmda screen` subcommands without importing heavy libraries."""
    p_screen = subparsers.add_parser(
        "screen",
        help="Small-molecule virtual screening workflows",
    )
    sub_screen = p_screen.add_subparsers(dest="screen_cmd", required=True)

    # 1. dataset
    p_ds = sub_screen.add_parser(
        "dataset",
        help="Ingest, normalize, tag, and deduplicate any small-molecule dataset on CPU",
    )
    p_ds.add_argument("--name", required=True, help="Dataset name under data/libraries/<name>")
    p_ds.add_argument(
        "--input",
        dest="inputs",
        action="append",
        default=[],
        help="Local .smi/.csv/.tsv/.sdf/.mol2 file, directory, or archive (repeatable)",
    )
    p_ds.add_argument(
        "--url",
        dest="urls",
        action="append",
        default=[],
        help="Direct HTTP(S) download URL for any library file (repeatable)",
    )
    p_ds.add_argument(
        "--manifest",
        default=None,
        help="ZINC20 tranche manifest (.uri, .wget, or .curl file with URLs)",
    )
    p_ds.add_argument(
        "--preset",
        choices=["smoke", "chembridge", "chemdiv", "enamine", "fda"],
        default=None,
        help="Optional built-in public library preset",
    )
    p_ds.add_argument(
        "--vendor",
        default=None,
        help="Vendor tag recorded in id_map.csv (default: auto-inferred or custom)",
    )
    p_ds.add_argument(
        "--purchasability",
        choices=["in_stock", "make_on_demand", "approved_drug", "reference", "unknown"],
        default=None,
        help="Purchasability tier recorded in provenance tables",
    )
    p_ds.add_argument("--smiles-col", default=None, help="SMILES column name for CSV/TSV inputs")
    p_ds.add_argument("--id-col", default=None, help="ID column name for CSV/TSV inputs")
    p_ds.add_argument("--id-prop", default=None, help="SDF property name for molecule IDs")
    p_ds.add_argument(
        "--salt-mode",
        choices=["largest-organic", "reject-multi", "keep"],
        default="largest-organic",
        help="Salt/multi-fragment policy (default: largest-organic)",
    )
    p_ds.add_argument(
        "--dedup",
        choices=["canonical-smiles", "inchikey-14", "none"],
        default="canonical-smiles",
        help="Deduplication mode; preserves all vendor aliases in id_map.csv",
    )
    p_ds.add_argument(
        "--allow-elements",
        default=None,
        help="Comma-separated allowed element symbols (default: B,Br,C,Cl,F,H,I,N,O,P,S)",
    )
    p_ds.add_argument(
        "--max-heavy-atoms",
        type=int,
        default=150,
        help="Reject molecules exceeding this heavy-atom count (default: 150)",
    )
    p_ds.add_argument(
        "--keep-3d",
        action="store_true",
        help="Retain valid pre-existing 3D coordinates from SDF/MOL2 inputs (e.g., ZINC20 3D)",
    )
    p_ds.add_argument(
        "--limit",
        type=int,
        default=None,
        help="Maximum raw records to ingest (useful for fast pilot tests)",
    )
    p_ds.add_argument("--force", action="store_true", help="Re-run even if verified log exists")
    p_ds.add_argument("--root", "--project", dest="root", default=None, help=ROOT_HELP)

    # 2. prep
    p_prep = sub_screen.add_parser(
        "prep",
        help="Compute descriptors, apply boil-down, run pre-GPU QC, and chunk on CPU",
    )
    p_prep.add_argument("--name", required=True, help="Normalized dataset name")
    p_prep.add_argument(
        "--profile",
        choices=["none", "drug-like", "lead-like", "cns"],
        default="drug-like",
        help="Upstream medchem boil-down profile (default: drug-like; use 'none' for FDA/HPC)",
    )
    p_prep.add_argument(
        "--diverse",
        action="store_true",
        help="Select diverse scaffolds via Bemis-Murcko + Morgan Tanimoto sphere exclusion",
    )
    p_prep.add_argument(
        "--max-ligands",
        type=int,
        default=None,
        help="Cap number of prepared molecules (combines cleanly with --diverse)",
    )
    p_prep.add_argument(
        "--tanimoto",
        type=float,
        default=0.65,
        help="Tanimoto threshold for --diverse selection (default: 0.65)",
    )
    p_prep.add_argument(
        "--chunk-size",
        type=int,
        default=250,
        help="Standard drug-like ligands per GPU chunk (default: 250 for balance; 500 for fast)",
    )
    p_prep.add_argument(
        "--flex-chunk-size",
        type=int,
        default=25,
        help="Small chunk size for isolated flexible ligands (RotB > 10 or heavy > 50; default: 25)",
    )
    p_prep.add_argument(
        "--format",
        dest="output_format",
        choices=["pdbqt", "sdf", "both"],
        default="pdbqt",
        help="Chunk archive format: pdbqt (default for Uni-Dock), sdf, or both",
    )
    p_prep.add_argument(
        "--keep-3d",
        action="store_true",
        help="Reuse pre-existing 3D coordinates saved by `dataset --keep-3d`",
    )
    p_prep.add_argument(
        "--cpus",
        type=int,
        default=None,
        help="CPU worker processes for 3D/PDBQT preparation (default: auto up to 8)",
    )
    p_prep.add_argument(
        "--seed",
        type=int,
        default=20260715,
        help="Deterministic seed for 3D conformer generation (default: 20260715)",
    )
    p_prep.add_argument("--force", action="store_true", help="Rebuild all chunks from scratch")
    p_prep.add_argument("--root", "--project", dest="root", default=None, help=ROOT_HELP)

    # 3. box
    p_box = sub_screen.add_parser(
        "box",
        help="Prepare receptor PDBQT (ATP/Mg safe) and define docking search box on CPU",
    )
    p_box.add_argument("--state", required=True, help="State tag (e.g. apo, atpmg)")
    p_box.add_argument("--variant", default="WT", help="Variant name (default: WT)")
    p_box.add_argument("--site", default="pocket", help="Binding site label (e.g. hinge, tey)")
    p_box.add_argument(
        "--receptor",
        default=None,
        help="Explicit receptor .pdb or .pdbqt (default: auto-discover eq.pdb)",
    )
    p_box.add_argument(
        "--residues",
        default=None,
        help="Comma-separated residue numbers/ranges to center the box (e.g. 93,143)",
    )
    p_box.add_argument("--chain", default=None, help="Optional chain ID filter for --residues")
    p_box.add_argument(
        "--autobox-ligand",
        default=None,
        help="Reference ligand .pdb/.sdf/.pdbqt to center and size the box around",
    )
    p_box.add_argument(
        "--whole",
        action="store_true",
        help="Build a blind whole-receptor bounding box around all heavy atoms",
    )
    p_box.add_argument(
        "--center",
        nargs=3,
        type=float,
        metavar=("X", "Y", "Z"),
        default=None,
        help="Explicit box center coordinates in Angstrom",
    )
    p_box.add_argument(
        "--size",
        nargs="+",
        type=float,
        default=None,
        help="Box size in Angstrom: 1 value (cubic, e.g. 30) or 3 values (SX SY SZ)",
    )
    p_box.add_argument(
        "--pad",
        type=float,
        default=None,
        help="Padding in Angstrom for --autobox-ligand (default: 4) or --whole (default: 10)",
    )
    p_box.add_argument(
        "--keep-resname",
        dest="keep_resnames",
        action="append",
        default=[],
        help="Additional residue name to preserve during solvent stripping (repeatable)",
    )
    p_box.add_argument(
        "--template",
        dest="templates",
        action="append",
        default=[],
        help="Custom Meeko receptor template RES:path.sdf (repeatable; ATP auto-handled)",
    )
    p_box.add_argument("--force", action="store_true", help="Rebuild receptor and box files")
    p_box.add_argument("--root", "--project", dest="root", default=None, help=ROOT_HELP)

    # 4. dock
    p_dock = sub_screen.add_parser(
        "dock",
        help="Run single-GPU chunked Uni-Dock screening with automatic disconnect resume",
    )
    p_dock.add_argument("--state", required=True, help="State tag (e.g. apo, atpmg)")
    p_dock.add_argument("--variant", default="WT", help="Variant name (default: WT)")
    p_dock.add_argument("--site", default="pocket", help="Prepared binding site label")
    p_dock.add_argument("--library", "--name", dest="library", required=True, help="Library name")
    p_dock.add_argument(
        "--search-mode",
        choices=["fast", "balance", "detail"],
        default="balance",
        help="Uni-Dock GPU search mode (default: balance; use fast for broad triage)",
    )
    p_dock.add_argument(
        "--scoring",
        choices=["vina", "vinardo", "ad4"],
        default="vina",
        help="Scoring function (default: vina)",
    )
    p_dock.add_argument(
        "--num-modes",
        type=int,
        default=1,
        help="Binding modes saved per ligand (default: 1)",
    )
    p_dock.add_argument("--seed", type=int, default=20260715, help="Deterministic random seed")
    p_dock.add_argument(
        "--chunk",
        default=None,
        help="Run only one specific chunk ID (e.g. 1 or 0001; useful for Slurm arrays)",
    )
    p_dock.add_argument(
        "--chunk-range",
        default=None,
        help="Run an inclusive 1-based range of chunks (e.g. 1:10)",
    )
    p_dock.add_argument(
        "--limit-chunks",
        type=int,
        default=None,
        help="Cap number of chunks processed (useful for short pilots)",
    )
    p_dock.add_argument(
        "--gpu-batch-size",
        type=int,
        default=None,
        help="Override max ligands per GPU launch (default: auto-tuned to VRAM)",
    )
    p_dock.add_argument(
        "--chunk-timeout",
        type=int,
        default=600,
        help="Per-batch timeout in seconds before backoff retry (default: 600)",
    )
    p_dock.add_argument(
        "--rescore-gnina",
        action="store_true",
        help="Run optional GNINA --score_only CNN rescoring on each chunk's poses",
    )
    p_dock.add_argument(
        "--software-test",
        action="store_true",
        help="Fast single-chunk smoke check (sets --search-mode fast --limit-chunks 1)",
    )
    p_dock.add_argument("--force", action="store_true", help="Re-dock already committed chunks")
    p_dock.add_argument("--root", "--project", dest="root", default=None, help=ROOT_HELP)

    # 5. collect (alias: analyze)
    p_collect = sub_screen.add_parser(
        "collect",
        aliases=["analyze"],
        help="Merge chunk scores into ranked_hits.csv, order_sheet.csv, top poses, and QC plot",
    )
    p_collect.add_argument("--state", required=True, help="State tag (e.g. apo, atpmg)")
    p_collect.add_argument("--variant", default="WT", help="Variant name (default: WT)")
    p_collect.add_argument("--site", default="pocket", help="Binding site label")
    p_collect.add_argument(
        "--library", "--name", dest="library", required=True, help="Library name"
    )
    p_collect.add_argument(
        "--top-k", type=int, default=50, help="Number of top hits for order_sheet & poses (50)"
    )
    p_collect.add_argument(
        "--medchem-only",
        action="store_true",
        help="Restrict order_sheet.csv to pass_medchem==1 ligands (ranked_hits.csv keeps all)",
    )
    p_collect.add_argument(
        "--diverse",
        action="store_true",
        help="Deduplicate top-K selection by Morgan Tanimoto similarity",
    )
    p_collect.add_argument(
        "--tanimoto",
        type=float,
        default=0.65,
        help="Tanimoto threshold for --diverse top-K selection (default: 0.65)",
    )
    p_collect.add_argument(
        "--rank-by",
        choices=["vina_score", "cnn_vs", "cnn_affinity", "le"],
        default="vina_score",
        help="Primary ranking metric (default: vina_score)",
    )
    p_collect.add_argument("--force", action="store_true", help="Rebuild tables, poses, and plots")
    p_collect.add_argument("--root", "--project", dest="root", default=None, help=ROOT_HELP)


def dispatch_screen(args: argparse.Namespace) -> int:
    """Dispatch `cmda screen <subcommand>` with lazy module imports."""
    if args.screen_cmd == "dataset":
        from colabmda.screen.dataset import ingest_dataset

        ingest_dataset(
            name=args.name,
            root=args.root,
            inputs=args.inputs,
            urls=args.urls,
            manifest=args.manifest,
            preset=args.preset,
            vendor=args.vendor,
            purchasability=args.purchasability,
            smiles_col=args.smiles_col,
            id_col=args.id_col,
            id_prop=args.id_prop,
            salt_mode=args.salt_mode,
            dedup=args.dedup,
            allow_elements=args.allow_elements,
            max_heavy_atoms=args.max_heavy_atoms,
            keep_3d=args.keep_3d,
            limit=args.limit,
            force=args.force,
        )
        return 0

    if args.screen_cmd == "prep":
        from colabmda.screen.prep import prepare_library

        prepare_library(
            name=args.name,
            root=args.root,
            profile=args.profile,
            diverse=args.diverse,
            max_ligands=args.max_ligands,
            tanimoto=args.tanimoto,
            chunk_size=args.chunk_size,
            flex_chunk_size=args.flex_chunk_size,
            output_format=args.output_format,
            keep_3d=args.keep_3d,
            cpus=args.cpus,
            seed=args.seed,
            force=args.force,
        )
        return 0

    if args.screen_cmd == "box":
        from colabmda.screen.box import define_box

        box_size = None
        if args.size is not None:
            if len(args.size) == 1:
                v = float(args.size[0])
                box_size = (v, v, v)
            elif len(args.size) == 3:
                box_size = (float(args.size[0]), float(args.size[1]), float(args.size[2]))
            else:
                raise SystemExit("ERROR: --size expects 1 value (cubic) or 3 values (SX SY SZ).")

        define_box(
            root=args.root,
            state=args.state,
            variant=args.variant,
            site=args.site,
            receptor=args.receptor,
            residues=args.residues,
            chain=args.chain,
            autobox_ligand=args.autobox_ligand,
            whole=args.whole,
            center=tuple(args.center) if args.center is not None else None,
            size=box_size,
            pad=args.pad,
            keep_resnames=args.keep_resnames,
            templates=args.templates,
            force=args.force,
        )
        return 0

    if args.screen_cmd == "dock":
        from colabmda.screen.dock import dock_library

        dock_library(
            root=args.root,
            state=args.state,
            variant=args.variant,
            site=args.site,
            library=args.library,
            search_mode=args.search_mode,
            scoring=args.scoring,
            num_modes=args.num_modes,
            seed=args.seed,
            chunk=args.chunk,
            chunk_range=args.chunk_range,
            limit_chunks=args.limit_chunks,
            gpu_batch_size=args.gpu_batch_size,
            chunk_timeout_s=args.chunk_timeout,
            rescore_gnina=args.rescore_gnina,
            software_test=args.software_test,
            force=args.force,
        )
        return 0

    if args.screen_cmd in {"collect", "analyze"}:
        from colabmda.screen.collect import collect_screening

        collect_screening(
            root=args.root,
            state=args.state,
            variant=args.variant,
            site=args.site,
            library=args.library,
            top_k=args.top_k,
            medchem_only=args.medchem_only,
            diverse=args.diverse,
            tanimoto=args.tanimoto,
            rank_by=args.rank_by,
            force=args.force,
        )
        return 0

    raise SystemExit(f"Unknown screen subcommand: {args.screen_cmd}")
