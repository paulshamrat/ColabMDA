#!/usr/bin/env python3
import subprocess
import sys
from importlib import resources


def _py():
    return sys.executable


def _run(argv: list[str]):
    script = resources.files("colabmda.modeller").joinpath("engine.py")
    if not script.exists():
        raise SystemExit(
            "ERROR: bundled modeller6.py not found.\n"
            "This indicates an incomplete install. Reinstall with:\n"
            "  pip install -U colabmda\n"
        )
    cmd = [_py(), str(script)] + argv
    print("\n[RUN]", " ".join(cmd), "\n")
    raise SystemExit(subprocess.call(cmd))


def modeller_build(args):
    argv = [args.pdb_id, args.uniprot_id]
    for flag in ("template", "sequence"):
        if getattr(args, flag, None):
            argv += ["--" + flag, getattr(args, flag)]
    if args.chain:
        argv += ["--chain", args.chain]
    if args.range:
        argv += ["--range", str(args.range[0]), str(args.range[1])]
    if args.truncate:
        argv += ["--truncate"]
    if args.uniprot_numbering:
        argv += ["--uniprot-numbering"]
    if args.mut:
        argv += ["--mut", args.mut]
    if args.list:
        argv += ["--list", args.list]
    if args.outdir:
        argv += ["--outdir", args.outdir]
    if args.outdir_mut:
        argv += ["--outdir-mut", args.outdir_mut]
    if args.seed is not None:
        argv += ["--seed", str(args.seed)]
    if args.logfile:
        argv += ["--logfile", args.logfile]
    if args.verbose:
        argv += ["--verbose"]
    _run(argv)


def modeller_mutate(args):
    argv = ["--pdb-in", args.pdb_in, "--chain", args.chain]
    if args.mut:
        argv += ["--mut", args.mut]
    if args.list:
        argv += ["--list", args.list]
    if args.outdir_mut:
        argv += ["--outdir-mut", args.outdir_mut]
    if args.seed is not None:
        argv += ["--seed", str(args.seed)]
    if args.logfile:
        argv += ["--logfile", args.logfile]
    if args.verbose:
        argv += ["--verbose"]
    _run(argv)
