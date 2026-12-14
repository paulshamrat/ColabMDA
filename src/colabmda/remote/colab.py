from __future__ import annotations

import argparse
import getpass
import hashlib
import json
import os
import shlex
import subprocess
import sys
import tempfile
import uuid
import zipfile
from pathlib import Path


def _bool_env(value: bool) -> str:
    return "1" if value else "0"


def _should_zip(path: Path, repo_root: Path) -> bool:
    rel = path.relative_to(repo_root)
    parts = set(rel.parts)
    if parts & {
        ".git",
        "data",
        ".ruff_cache",
        ".agents",
        ".codex",
        "__pycache__",
        ".pytest_cache",
    }:
        return False
    if rel.parts[:2] == ("docs", "_build"):
        return False
    if path.name == "ColabMDA-upload.zip":
        return False
    if path.suffix in {
        ".pyc",
        ".pyo",
        ".dcd",
        ".xtc",
        ".trr",
        ".nc",
        ".chk",
        ".log",
        ".pdb",
    }:
        return False
    return True


def _make_source_zip(repo_root: Path) -> Path:
    """Export committed runtime files, excluding private instructions and build copies."""

    def git(*args):
        return subprocess.check_output(["git", "-C", str(repo_root), *args])

    git("rev-parse", "--verify", "HEAD")  # Any clean committed branch or release tag.
    allowed = [
        "src",
        "examples",
        "scripts/setup.sh",
        "pyproject.toml",
        "README.md",
        "docs",
        "LICENSE",
        "environment.yml",
    ]
    if git("status", "--porcelain", "--", *allowed).strip():
        raise RuntimeError("Commit runtime changes before deploying to Colab")
    commit = git("rev-parse", "HEAD").decode().strip()
    files = git("ls-tree", "-r", "--name-only", "HEAD", "--", *allowed).decode().splitlines()
    tmp = tempfile.NamedTemporaryFile(suffix=".zip", delete=False)
    tmp.close()
    record = {"commit": commit, "files": {}}
    with zipfile.ZipFile(tmp.name, "w", compression=zipfile.ZIP_DEFLATED) as archive:
        for name in files:
            payload = git("show", f"HEAD:{name}")
            archive.writestr(name, payload)
            record["files"][name] = hashlib.sha256(payload).hexdigest()
        archive.writestr("SNAPSHOT.json", json.dumps(record, indent=2) + "\n")
    return Path(tmp.name)


def _session_args(session: str | None) -> list[str]:
    return ["-s", session] if session else []


def _execute_remote(session, code, timeout):
    """Stream output and require a success sentinel; kernel errors can exit CLI zero."""
    marker = "COLABMDA_REMOTE_OK_" + uuid.uuid4().hex
    command = ["colab", "exec", *_session_args(session), "--timeout", str(timeout)]
    process = subprocess.Popen(
        command, stdin=subprocess.PIPE, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True
    )
    process.stdin.write(code + f"\nprint({marker!r})\n")
    process.stdin.close()
    succeeded = False
    for line in process.stdout:
        print(line, end="", flush=True)
        if line.strip() == marker:
            succeeded = True
    status = process.wait()
    return status if status else (0 if succeeded else 1)


def colab_push(
    session: str | None = "cmda",
    root: str | Path | None = None,
    project: str | None = None,
    timeout: float = 300,
    ephemeral: bool = False,
) -> int:
    """Push scientific data and mirrored stage logs to Colab."""
    import tarfile

    local_root = Path(root or os.getcwd()).resolve()
    data_dir = local_root / "data"
    if not data_dir.is_dir():
        print(f"[ERROR] No 'data/' directory found in {local_root}")
        print("Run local modeling first (cmda fetch, cmda model) before pushing to Colab.")
        return 1

    project_name = project or local_root.name
    if project_name in {"research", "projects", "ColabMDA"}:
        project_name = "cmda-example"
    remote_base = (
        f"/content/{project_name}"
        if ephemeral
        else f"/content/drive/MyDrive/research/projects/{project_name}"
    )

    print(f"[INFO] Packaging local data/ and logs/ from {local_root}...")
    tmp_tar = tempfile.NamedTemporaryFile(suffix=".tar.gz", delete=False)
    tmp_tar.close()
    try:
        with tarfile.open(tmp_tar.name, "w:gz") as tar:
            tar.add(str(data_dir), arcname="data")
            if (local_root / "logs").is_dir():
                tar.add(str(local_root / "logs"), arcname="logs")

        session_name = session or "cmda"
        print(f"[INFO] Uploading project archive to Colab session '{session_name}'...")
        remote_tar = "/content/_cmda_push.tar.gz"
        upload_cmd = ["colab", "upload", *_session_args(session), tmp_tar.name, remote_tar]
        res = subprocess.call(upload_cmd)
        if res != 0:
            print("[ERROR] colab upload failed. Ensure the session is running and authenticated.")
            return res

        target_desc = "ephemeral disk" if ephemeral else "Google Drive"
        print(f"[INFO] Extracting directly into {target_desc}: {remote_base}/data/ ...")
        if ephemeral:
            remote_script = (
                "import os, tarfile\n"
                f"dest = {remote_base!r}\n"
                "os.makedirs(dest, exist_ok=True)\n"
                f"with tarfile.open({remote_tar!r}, 'r:gz') as tar:\n"
                "    tar.extractall(dest)\n"
                f"if os.path.exists({remote_tar!r}):\n"
                f"    os.remove({remote_tar!r})\n"
                f"print('[OK] Synchronized data/ to {{dest}}/data')\n"
            )
        else:
            remote_script = (
                "import os, tarfile\n"
                "drive_base = '/content/drive/MyDrive'\n"
                "if not os.path.exists(drive_base):\n"
                "    raise RuntimeError('Google Drive is not mounted! Run: colab drivemount --session <name>')\n"
                f"dest = {remote_base!r}\n"
                "os.makedirs(dest, exist_ok=True)\n"
                f"with tarfile.open({remote_tar!r}, 'r:gz') as tar:\n"
                "    tar.extractall(dest)\n"
                f"if os.path.exists({remote_tar!r}):\n"
                f"    os.remove({remote_tar!r})\n"
                f"print('[OK] Synchronized data/ to {{dest}}/data')\n"
            )
        status = _execute_remote(session, remote_script, timeout=timeout)
        if status == 0:
            if ephemeral:
                print("✔ Successfully pushed local models and structures to ephemeral disk:")
                print(f"  • Colab Linux Path:   {remote_base}/data/")
            else:
                print("✔ Successfully pushed local models and structures to Google Drive:")
                print(f"  • Colab Linux Path:   {remote_base}/data/")
                print(
                    f"  • Google Drive Web:   My Drive > research > projects > {project_name} > data/"
                )
        return status
    finally:
        Path(tmp_tar.name).unlink(missing_ok=True)


def colab_pull(
    session: str | None = "cmda",
    root: str | Path | None = None,
    project: str | None = None,
    path: str | None = None,
    stage: str | None = None,
    variant: str | None = None,
    state: str | None = None,
    replica: str | None = None,
    traj: bool = False,
    all_files: bool = False,
    timeout: float = 300,
    ephemeral: bool = False,
) -> int:
    """Download analysis figures and reports (or full data) from Google Drive back locally."""
    import tarfile

    local_root = Path(root or os.getcwd()).resolve()
    project_name = project or local_root.name
    if project_name in {"research", "projects", "ColabMDA"}:
        project_name = "cmda-example"
    remote_base = (
        f"/content/{project_name}"
        if ephemeral
        else f"/content/drive/MyDrive/research/projects/{project_name}"
    )
    remote_tar = "/content/_cmda_pull.tar.gz"

    session_name = session or "cmda"

    # Fast-path: single known file direct download
    known_exts = (
        ".png",
        ".txt",
        ".pdb",
        ".pdbqt",
        ".sdf",
        ".sdf.gz",
        ".smi",
        ".conf",
        ".pml",
        ".csv",
        ".dcd",
        ".xml",
        ".chk",
        ".log",
        ".prmtop",
        ".inpcrd",
    )
    if (
        path
        and any(path.endswith(ext) for ext in known_exts)
        and not any(k in path for k in ("*", "?"))
    ):
        if path.startswith("/content/drive/"):
            remote_file = path
            rel_part = path.split("/data/", 1)[-1] if "/data/" in path else Path(path).name
            local_file = local_root / "data" / rel_part
        elif path.startswith("logs/"):
            remote_file = f"{remote_base}/{path}"
            local_file = local_root / path
        elif path.startswith("data/"):
            remote_file = f"{remote_base}/{path}"
            local_file = local_root / path
        else:
            remote_file = f"{remote_base}/data/{path}"
            local_file = local_root / "data" / path

        local_file.parent.mkdir(parents=True, exist_ok=True)
        print(f"[INFO] Direct download: {remote_file} -> {local_file}")
        download_cmd = ["colab", "download", *_session_args(session), remote_file, str(local_file)]
        res = subprocess.call(download_cmd)
        if res == 0:
            print(f"✔ Successfully pulled {local_file}")
            return 0
        print("[INFO] Direct download did not complete, falling back to archive packaging...")

    print(f"[INFO] Packaging results from Colab session '{session_name}' ({remote_base}/data)...")

    remote_script = (
        "import os, tarfile\n"
        f"project_root = {remote_base!r}\n"
        "src = os.path.join(project_root, 'data')\n"
        "if not os.path.exists(src):\n"
        "    raise FileNotFoundError(f'Remote directory not found: {src}')\n"
        f"subpath = {path!r}\n"
        f"stage = {stage!r}\n"
        f"variant = {variant!r}\n"
        f"state = {state!r}\n"
        f"replica = {replica!r}\n"
        f"traj = {traj!r}\n"
        f"all_files = {all_files!r}\n"
        "\n"
        "stage_map = {'prep': ['01_prep', 'prep'], 'eq': ['02_eq', 'eq'], 'md': ['03_md', 'md'], 'analysis': ['analysis', 'qc'], 'screening': ['screening'], 'libraries': ['libraries']}\n"
        "target_stages = stage_map.get(stage.lower(), [stage.lower()]) if stage else None\n"
        "\n"
        "matched_files = []\n"
        "for root, dirs, files in os.walk(project_root):\n"
        "    if root == project_root:\n"
        "        dirs[:] = [d for d in dirs if d in {'data', 'logs'}]\n"
        "    for f in sorted(files):\n"
        "        full_path = os.path.join(root, f)\n"
        "        rel_path = os.path.relpath(full_path, project_root)\n"
        "        parts = rel_path.split(os.sep)\n"
        "        if parts[0] not in {'data', 'logs'}:\n"
        "            continue\n"
        "        selected = subpath.removeprefix('data/').removeprefix('logs/') if subpath else None\n"
        "        if selected and selected not in os.path.join(*parts[1:]):\n"
        "            continue\n"
        "        if variant and variant not in parts:\n"
        "            continue\n"
        "        if state and state not in parts:\n"
        "            continue\n"
        "        if replica and replica not in parts:\n"
        "            continue\n"
        "        if target_stages and not any(s in parts for s in target_stages):\n"
        "            continue\n"
        "        if not all_files:\n"
        "            if f.endswith(('.chk', '.inpcrd', '.poses.tar.gz', '.pdbqt.tar.gz')):\n"
        "                continue\n"
        "            if f.endswith('.dcd'):\n"
        "                if not traj:\n"
        "                    continue\n"
        "                if 'chunks' in parts or 'raw' in parts or 'prod_raw' in f:\n"
        "                    continue\n"
        "        matched_files.append((full_path, rel_path))\n"
        "\n"
        "if not matched_files:\n"
        "    print('[WARN] No deliverables matched the specified filter criteria.')\n"
        f"    if os.path.exists({remote_tar!r}): os.remove({remote_tar!r})\n"
        "else:\n"
        f"    with tarfile.open({remote_tar!r}, 'w:gz') as tar:\n"
        "        for full_p, arc_p in matched_files:\n"
        "            tar.add(full_p, arcname=arc_p)\n"
        f"    print(f'[OK] Packaged {{len(matched_files)}} deliverables to {remote_tar}')\n"
    )
    status = _execute_remote(session, remote_script, timeout=timeout)
    if status != 0:
        print("[ERROR] Failed to package remote results.")
        return status

    tmp_tar = tempfile.NamedTemporaryFile(suffix=".tar.gz", delete=False)
    tmp_tar.close()
    try:
        print(f"[INFO] Downloading results from Colab session '{session_name}'...")
        download_cmd = ["colab", "download", *_session_args(session), remote_tar, tmp_tar.name]
        res = subprocess.call(download_cmd)
        if res != 0:
            print("[ERROR] colab download failed.")
            return res

        print(f"[INFO] Extracting data and logs into {local_root}/ ...")
        count = 0
        with tarfile.open(tmp_tar.name, "r:gz") as tar:
            members = tar.getmembers()
            if hasattr(tarfile, "data_filter"):
                tar.extractall(local_root, filter="data")
            else:
                tar.extractall(local_root)
            count = sum(1 for m in members if m.isfile())

        cleanup_cmd = f"import os\nif os.path.exists({remote_tar!r}): os.remove({remote_tar!r})\n"
        _execute_remote(session, cleanup_cmd, timeout=30)
        print(f"✔ Successfully pulled {count} deliverable(s) to {local_root}/")
        print(f"  • Local Path:         {local_root}/")
        print(f"  • Retrieved From:     {remote_base}/ (data/ and logs/)")
        return 0
    finally:
        Path(tmp_tar.name).unlink(missing_ok=True)


def colab_manager_cli(argv: list[str] | None = None) -> int:
    """CLI handler for `cmda colab`."""
    repo_root = Path(__file__).resolve().parents[3]
    if not (repo_root / "scripts" / "setup.sh").is_file():
        for candidate in [
            Path.cwd(),
            Path.home() / "ColabMDA",
            Path(__file__).resolve().parents[4],
        ]:
            if (candidate / "scripts" / "setup.sh").is_file():
                repo_root = candidate
                break

    parser = argparse.ArgumentParser(
        description="Remote Google Colab VM provisioning and execution manager."
    )
    sub = parser.add_subparsers(dest="colab_action")

    # Status / Whoami
    sub.add_parser("whoami", help="Check Google Colab authentication status")

    # Start new VM session
    p_new = sub.add_parser("new", help="Start a new Colab GPU instance")
    p_new.add_argument(
        "-s",
        "--session",
        default=None,
        help="Session name (default: auto-detected if omitted)",
    )
    p_new.add_argument(
        "--gpu",
        default="T4",
        help="Request GPU instance (e.g. T4, L4, A100; default: T4)",
    )

    # Stop session
    p_stop = sub.add_parser("stop", help="Stop and terminate a Colab VM session")
    p_stop.add_argument(
        "-s",
        "--session",
        default=None,
        help="Session name to terminate (default: auto-detected if omitted)",
    )

    # Exec arbitrary command or script
    p_exec = sub.add_parser("exec", help="Execute command or script inside remote Colab VM")
    p_exec.add_argument(
        "-s",
        "--session",
        default=None,
        help="Target session name (default: auto-detected if omitted)",
    )
    p_exec.add_argument(
        "--timeout",
        type=float,
        default=7200,
        help="Timeout in seconds (default: 7200)",
    )
    p_exec.add_argument("cmd", nargs="*", help="Command string to run remotely")

    # Bootstrap setup.sh
    p_boot = sub.add_parser("setup", help="Bootstrap and install ColabMDA on remote VM")
    p_boot.add_argument(
        "-s",
        "--session",
        default=None,
        help="Target session name (default: auto-detected if omitted)",
    )
    p_boot.add_argument(
        "--local-source",
        action="store_true",
        default=True,
        help="Upload local ColabMDA source zip and install editable",
    )
    p_boot.add_argument(
        "--timeout",
        type=float,
        default=7200,
        help="Timeout in seconds (default: 7200)",
    )

    p_boot.add_argument(
        "--modeller",
        action="store_true",
        help="Install MODELLER; securely prompt for a key if needed",
    )
    p_boot.add_argument(
        "--no-modeller", action="store_true", help="Skip the optional interactive MODELLER question"
    )

    # Push data/ to Google Drive
    p_push = sub.add_parser("push", help="Push local data/ to remote Google Drive via Colab")
    p_push.add_argument(
        "-s",
        "--session",
        default="cmda",
        help="Session name (default: cmda)",
    )
    p_push.add_argument(
        "--root",
        default=None,
        help="Local project root (default: current working directory)",
    )
    p_push.add_argument(
        "--project",
        default=None,
        help="Remote project folder name in Google Drive (default: directory name or cmda-example)",
    )
    p_push.add_argument(
        "--timeout",
        type=float,
        default=300,
        help="Push timeout in seconds (default: 300)",
    )

    # Pull results from Google Drive
    p_pull = sub.add_parser("pull", help="Pull results from remote Google Drive via Colab")
    p_pull.add_argument(
        "path",
        nargs="?",
        default=None,
        help="Optional specific remote file or subfolder to pull",
    )
    p_pull.add_argument(
        "-s",
        "--session",
        default="cmda",
        help="Session name (default: cmda)",
    )
    p_pull.add_argument(
        "--root",
        default=None,
        help="Local project root (default: current working directory)",
    )
    p_pull.add_argument(
        "--project",
        default=None,
        help="Remote project folder name in Google Drive (default: directory name or cmda-example)",
    )
    p_pull.add_argument(
        "--stage",
        default=None,
        help="Filter deliverables by simulation stage (prep, eq, md, analysis)",
    )
    p_pull.add_argument(
        "--variant",
        default=None,
        help="Filter deliverables by variant (e.g. WT, G12D)",
    )
    p_pull.add_argument(
        "--state",
        default=None,
        help="Filter deliverables by state (e.g. apo, atp_2mg)",
    )
    p_pull.add_argument(
        "--replica",
        default=None,
        help="Filter deliverables by replica (e.g. r1, r2)",
    )
    p_pull.add_argument(
        "--traj",
        action="store_true",
        help="Download post-processed stripped trajectories (stripped.dcd) while skipping raw chunks",
    )
    p_pull.add_argument(
        "--all",
        dest="all_files",
        action="store_true",
        help="Download all files including heavy trajectories (.dcd)",
    )
    p_pull.add_argument(
        "--timeout",
        type=float,
        default=300,
        help="Pull timeout in seconds (default: 300)",
    )

    args = parser.parse_args(argv)

    if not args.colab_action:
        parser.print_help()
        return 0

    if args.colab_action == "whoami":
        return subprocess.call(["colab", "whoami"])

    if args.colab_action == "new":
        cmd = ["colab", "new"] + _session_args(args.session)
        if args.gpu:
            cmd.extend(["--gpu", args.gpu])
        return subprocess.call(cmd)

    if args.colab_action == "stop":
        return subprocess.call(["colab", "stop"] + _session_args(args.session))

    if args.colab_action == "exec":
        full_cmd = " ".join(args.cmd) if args.cmd else "!nvidia-smi"
        if "\n" in full_cmd and not full_cmd.startswith(("%", "import", "print")):
            # A notebook ! escape handles only one line. IPython.system streams
            # output; a Bash cell magic buffers it until the long job finishes.
            shell = full_cmd.removeprefix("!")
            command = "bash -lc " + shlex.quote(shell)
            code = (
                f"get_ipython().system({command!r})\n"
                "if get_ipython().user_ns.get('_exit_code', 0) != 0: "
                "raise RuntimeError('Remote command failed')"
            )
            return _execute_remote(args.session, code, args.timeout)
        if (
            not full_cmd.startswith("!")
            and not full_cmd.startswith("%")
            and not full_cmd.startswith("import")
            and not full_cmd.startswith("print")
        ):
            full_cmd = f"!{full_cmd}"
        if full_cmd.startswith(("!", "%")):
            full_cmd += "\nif get_ipython().user_ns.get('_exit_code', 0) != 0: raise RuntimeError('Remote command failed')"
        return _execute_remote(args.session, full_cmd, args.timeout)

    if args.colab_action == "setup":
        setup_script = repo_root / "scripts" / "setup.sh"
        if not setup_script.exists():
            raise FileNotFoundError(f"Setup script not found: {setup_script}")

        source_zip: Path | None = None
        license_path = None
        use_modeller = args.modeller or os.environ.get("WITH_MODELLER") == "1"
        if args.modeller and args.no_modeller:
            raise ValueError("Choose --modeller or --no-modeller")
        if not use_modeller and not args.no_modeller and sys.stdin.isatty():
            use_modeller = input("Install MODELLER as well? [y/N]: ").strip().lower() in {
                "y",
                "yes",
            }
        key = None
        placeholders = {
            "YOUR_MODELLER_KEY",
            "YOUR_LICENSE_KEY",
            "YOUR_KEY",
            "<YOUR_MODELLER_KEY>",
            "<YOUR_LICENSE_KEY>",
        }
        if use_modeller:
            key = os.environ.get("KEY_MODELLER") or os.environ.get("MODELLER_LICENSE")
            if key in placeholders:
                key = None
            if not key and sys.stdin.isatty():
                key = getpass.getpass("Enter MODELLER license key: ")
            if not key or key in placeholders:
                raise ValueError("MODELLER requires KEY_MODELLER or an interactive key prompt")
        try:
            if key:
                with tempfile.NamedTemporaryFile(
                    mode="w", prefix="colabmda-license-", delete=False
                ) as secret:
                    secret.write(key)
                    license_path = Path(secret.name)
                subprocess.check_call(
                    [
                        "colab",
                        "upload",
                        *_session_args(args.session),
                        str(license_path),
                        "/content/.colabmda-license",
                    ]
                )
                license_path.unlink()
                license_path = None
            if args.local_source:
                source_zip = _make_source_zip(repo_root)
                print("[INFO] Uploading local ColabMDA source zip to /content/ColabMDA-upload.zip")
                subprocess.check_call(
                    ["colab", "upload"]
                    + _session_args(args.session)
                    + [
                        str(source_zip),
                        "/content/ColabMDA-upload.zip",
                    ]
                )

            # Upload setup.sh
            print("[INFO] Uploading scripts/setup.sh to /content/setup.sh")
            subprocess.check_call(
                ["colab", "upload"]
                + _session_args(args.session)
                + [
                    str(setup_script),
                    "/content/setup.sh",
                ]
            )

            license_setup = ""
            if use_modeller:
                license_setup = "chmod 600 /content/.colabmda-license; export WITH_MODELLER=1; export KEY_MODELLER=\"$(cat /content/.colabmda-license)\"; trap 'rm -f /content/.colabmda-license' EXIT; "
            remote_cmd = (
                "set -e; " + license_setup + "if [ -f /content/ColabMDA-upload.zip ]; then "
                "mkdir -p /content/ColabMDA; "
                "unzip -oq /content/ColabMDA-upload.zip -d /content/ColabMDA; "
                "fi; "
                "chmod +x /content/setup.sh; "
                "COLABMDA_SOURCE=/content/ColabMDA /content/setup.sh </dev/null"
            )
            session_desc = args.session if args.session else "active"
            print(f"[INFO] Executing setup on {session_desc} session...")
            code = f"!{remote_cmd}\nif get_ipython().user_ns.get('_exit_code', 0) != 0: raise RuntimeError('Remote setup failed')"
            return _execute_remote(args.session, code, args.timeout)
        finally:
            if license_path is not None:
                license_path.unlink(missing_ok=True)
            if source_zip is not None:
                source_zip.unlink(missing_ok=True)

    if args.colab_action == "push":
        return colab_push(
            session=args.session,
            root=args.root,
            project=args.project,
            timeout=args.timeout,
        )

    if args.colab_action == "pull":
        return colab_pull(
            session=args.session,
            root=args.root,
            project=args.project,
            path=args.path,
            stage=args.stage,
            variant=args.variant,
            state=args.state,
            replica=args.replica,
            traj=args.traj,
            all_files=args.all_files,
            timeout=args.timeout,
        )

    return 0
