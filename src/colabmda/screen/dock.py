"""Single-GPU chunked Uni-Dock engine with local-scratch staging and automatic resume.

Runs one GPU near full capacity on pre-built ligand chunks (`data/libraries/<lib>/chunks/`),
staging each chunk onto fast local scratch (`$SLURM_TMPDIR` -> `/tmp`) and committing only
three atomic files per chunk onto durable project storage (Google Drive, local disk, or HPC):

    <project>/data/<state>/screening/<variant>/dock/<site>/<lib>/chunks/
        0001.poses.tar.gz
        0001.scores.csv
        0001.log
        0001_failed.csv      # created only when a ligand is quarantined

Re-running the exact same `cmda screen dock` command after any Colab disconnect, Slurm
walltime signal, or Ctrl-C automatically skips committed chunks and resumes cleanly.
"""

from __future__ import annotations

import csv
import os
import re
import shutil
import signal
import subprocess
import tarfile
import tempfile
import time
from pathlib import Path

from colabmda.core.logs import StageLog
from colabmda.core.project import resolve_project_root
from colabmda.screen.box import _canonical_state, _validate_tag, parse_box_conf
from colabmda.screen.dataset import _atomic_write_csv, _atomic_write_text, validate_library_name

SEARCH_MODES = ("fast", "balance", "detail")
SCORING_FUNCTIONS = ("vina", "vinardo", "ad4")

_COMPOUND_ID_RE = re.compile(r"^REMARK\s+COMPOUND_ID\s*=\s*(\S+)")
_VINA_RESULT_RE = re.compile(r"^REMARK\s+VINA\s+RESULT:\s*([+-]?\d+(?:\.\d+)?)")
_GNINA_SCORE_RE = re.compile(r"CNNscore:\s*([+-]?\d+(?:\.\d+)?)")
_GNINA_AFF_RE = re.compile(r"CNNaffinity:\s*([+-]?\d+(?:\.\d+)?)")
_GNINA_VINA_RE = re.compile(r"Affinity:\s*([+-]?\d+(?:\.\d+)?)")


def _detect_gpu_vram_mib() -> int | None:
    """Return total VRAM in MiB for GPU 0 via nvidia-smi, or None if unavailable."""
    exe = shutil.which("nvidia-smi")
    if not exe:
        return None
    proc = subprocess.run(
        [exe, "--query-gpu=memory.total", "--format=csv,noheader,nounits"],
        capture_output=True,
        text=True,
        check=False,
    )
    if proc.returncode != 0 or not proc.stdout.strip():
        return None
    try:
        return int(proc.stdout.strip().splitlines()[0].strip())
    except ValueError:
        return None


def recommend_batch_limit(vram_mib: int | None, search_mode: str) -> int:
    """Choose a VRAM-safe max in-flight ligand batch size for one GPU."""
    if vram_mib is None:
        return 100
    if search_mode == "fast":
        if vram_mib >= 24000:
            return 1000
        if vram_mib >= 14000:
            return 500
        return 250
    if search_mode == "balance":
        if vram_mib >= 24000:
            return 500
        if vram_mib >= 14000:
            return 250
        return 125
    # detail mode
    if vram_mib >= 24000:
        return 250
    if vram_mib >= 14000:
        return 125
    return 64


def _local_scratch_base() -> Path:
    for env_key in ("SLURM_TMPDIR", "TMPDIR"):
        val = os.environ.get(env_key)
        if val and Path(val).is_dir() and os.access(val, os.W_OK):
            return Path(val)
    return Path(tempfile.gettempdir())


def _find_binary(explicit: str | None, default_name: str, env_override: str) -> str:
    candidate = explicit or os.environ.get(env_override) or default_name
    resolved = shutil.which(candidate)
    if resolved:
        return resolved
    if Path(candidate).is_file() and os.access(candidate, os.X_OK):
        return str(Path(candidate).resolve())
    raise FileNotFoundError(
        f"Executable '{candidate}' not found on PATH. "
        f"Activate the `screen` conda environment or set {env_override}."
    )


def _extract_compound_id(pdbqt_path: Path, ligand_id: str) -> str:
    for line in pdbqt_path.read_text(encoding="utf-8", errors="replace").splitlines()[:20]:
        match = _COMPOUND_ID_RE.match(line.strip())
        if match:
            return match.group(1)
    # Fallback: strip leading 0001_ chunk row prefix if present.
    if len(ligand_id) > 5 and ligand_id[:4].isdigit() and ligand_id[4] == "_":
        return ligand_id[5:]
    return ligand_id


def _parse_pose_best_score(pose_path: Path) -> float | None:
    for line in pose_path.read_text(encoding="utf-8", errors="replace").splitlines():
        match = _VINA_RESULT_RE.match(line.strip())
        if match:
            return float(match.group(1))
    return None


def _run_unidock_batch(
    *,
    unidock_bin: str,
    receptor_pdbqt: Path,
    ligand_paths: list[Path],
    out_dir: Path,
    box: dict[str, str],
    scoring: str,
    search_mode: str,
    num_modes: int,
    seed: int,
    timeout_s: int,
) -> tuple[int, str]:
    """Run one Uni-Dock batch on local scratch and return (returncode, combined_output)."""
    out_dir.mkdir(parents=True, exist_ok=True)
    idx_file = out_dir.parent / f"index_{out_dir.name}.txt"
    idx_file.write_text("\n".join(str(p) for p in ligand_paths) + "\n", encoding="utf-8")

    cmd = [
        unidock_bin,
        "--receptor",
        str(receptor_pdbqt),
        "--ligand_index",
        str(idx_file),
        "--dir",
        str(out_dir),
        "--center_x",
        str(box["CENTER_X"]),
        "--center_y",
        str(box["CENTER_Y"]),
        "--center_z",
        str(box["CENTER_Z"]),
        "--size_x",
        str(box["SIZE_X"]),
        "--size_y",
        str(box["SIZE_Y"]),
        "--size_z",
        str(box["SIZE_Z"]),
        "--scoring",
        scoring,
        "--search_mode",
        search_mode,
        "--num_modes",
        str(num_modes),
        "--seed",
        str(seed),
    ]
    try:
        proc = subprocess.run(
            cmd,
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            text=True,
            timeout=timeout_s,
            check=False,
        )
        return proc.returncode, proc.stdout
    except subprocess.TimeoutExpired as exc:
        partial = exc.stdout if isinstance(exc.stdout, str) else ""
        return 124, partial + f"\n[TIMEOUT] Uni-Dock batch exceeded {timeout_s}s\n"


def _locate_pose_file(out_dir: Path, ligand_path: Path) -> Path | None:
    stem = ligand_path.stem
    for candidate in (
        out_dir / f"{stem}_out.pdbqt",
        out_dir / f"{stem}.pdbqt",
    ):
        if candidate.is_file() and candidate.stat().st_size > 0:
            return candidate
    return None


def _execute_with_backoff(
    *,
    unidock_bin: str,
    receptor_pdbqt: Path,
    ligand_paths: list[Path],
    work_dir: Path,
    box: dict[str, str],
    scoring: str,
    search_mode: str,
    num_modes: int,
    seed: int,
    timeout_s: int,
    depth: int = 0,
    counter: list[int] | None = None,
) -> tuple[list[tuple[Path, Path]], list[tuple[Path, str]], list[str]]:
    """Run Uni-Dock on a batch; recursively halve on OOM/error to isolate poison ligands.

    Returns (succeeded[(in_path, pose_path)], failed[(in_path, reason)], log_lines).
    """
    if counter is None:
        counter = [0]
    counter[0] += 1
    sub_out = work_dir / f"run_{depth}_{counter[0]}"
    rc, output = _run_unidock_batch(
        unidock_bin=unidock_bin,
        receptor_pdbqt=receptor_pdbqt,
        ligand_paths=ligand_paths,
        out_dir=sub_out,
        box=box,
        scoring=scoring,
        search_mode=search_mode,
        num_modes=num_modes,
        seed=seed,
        timeout_s=timeout_s,
    )
    logs = [f"--- batch depth={depth} n={len(ligand_paths)} rc={rc} ---\n{output}"]

    succeeded: list[tuple[Path, Path]] = []
    missing: list[Path] = []
    for lp in ligand_paths:
        pose = _locate_pose_file(sub_out, lp)
        if pose is not None and _parse_pose_best_score(pose) is not None:
            succeeded.append((lp, pose))
        else:
            missing.append(lp)

    if rc == 0 and not missing:
        return succeeded, [], logs

    # If a single ligand failed, quarantine it with a descriptive reason code.
    if len(ligand_paths) == 1:
        low = output.lower()
        if rc == 124 or "timeout" in low:
            reason = "timeout"
        elif "out of memory" in low or "oom" in low:
            reason = "cuda_oom"
        elif "atom type" in low or "unknown atom" in low:
            reason = "unsupported_atom"
        else:
            reason = f"unidock_rc_{rc}"
        return succeeded, [(ligand_paths[0], reason)], logs

    # Retry only the missing ligands in two smaller halves so completed poses are preserved.
    retry_list = missing if missing else ligand_paths
    if len(retry_list) == 1:
        s1, f1, l1 = _execute_with_backoff(
            unidock_bin=unidock_bin,
            receptor_pdbqt=receptor_pdbqt,
            ligand_paths=retry_list,
            work_dir=work_dir,
            box=box,
            scoring=scoring,
            search_mode=search_mode,
            num_modes=num_modes,
            seed=seed,
            timeout_s=timeout_s,
            depth=depth + 1,
            counter=counter,
        )
        return succeeded + s1, f1, logs + l1

    mid = len(retry_list) // 2
    s_left, f_left, l_left = _execute_with_backoff(
        unidock_bin=unidock_bin,
        receptor_pdbqt=receptor_pdbqt,
        ligand_paths=retry_list[:mid],
        work_dir=work_dir,
        box=box,
        scoring=scoring,
        search_mode=search_mode,
        num_modes=num_modes,
        seed=seed,
        timeout_s=timeout_s,
        depth=depth + 1,
        counter=counter,
    )
    s_right, f_right, l_right = _execute_with_backoff(
        unidock_bin=unidock_bin,
        receptor_pdbqt=receptor_pdbqt,
        ligand_paths=retry_list[mid:],
        work_dir=work_dir,
        box=box,
        scoring=scoring,
        search_mode=search_mode,
        num_modes=num_modes,
        seed=seed,
        timeout_s=timeout_s,
        depth=depth + 1,
        counter=counter,
    )
    return succeeded + s_left + s_right, f_left + f_right, logs + l_left + l_right


def _atomic_pack_poses_tar_gz(dest: Path, pose_pairs: list[tuple[str, Path]]) -> None:
    dest.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(
        "wb", dir=dest.parent, delete=False, prefix=f".{dest.name}.", suffix=".tmp"
    ) as raw_tmp:
        tmp_path = Path(raw_tmp.name)
        with tarfile.open(fileobj=raw_tmp, mode="w:gz") as tf:
            for ligand_id, pose_path in pose_pairs:
                tf.add(pose_path, arcname=f"{ligand_id}.pdbqt")
        raw_tmp.flush()
        os.fsync(raw_tmp.fileno())
    try:
        tmp_path.replace(dest)
    finally:
        tmp_path.unlink(missing_ok=True)


def _select_manifest_chunks(
    manifest_rows: list[dict[str, str]],
    *,
    chunk: str | None = None,
    chunk_range: str | None = None,
    limit_chunks: int | None = None,
) -> tuple[list[dict[str, str]], bool]:
    """Select chunks to process and return (selected_rows, is_full_campaign)."""
    if chunk is not None and chunk_range is not None:
        raise ValueError("Pass either --chunk or --chunk-range, not both.")

    if chunk is not None:
        target = f"{int(chunk):04d}" if str(chunk).isdigit() else str(chunk).strip()
        picked = [r for r in manifest_rows if r["chunk_id"] == target]
        if not picked:
            raise ValueError(f"Chunk '{chunk}' not found in manifest.")
        return picked, len(picked) == len(manifest_rows)

    if chunk_range is not None:
        if ":" not in chunk_range:
            raise ValueError("--chunk-range must use START:END (1-based inclusive, e.g., 1:10).")
        s_str, e_str = chunk_range.split(":", 1)
        start_i, end_i = int(s_str), int(e_str)
        picked = [r for r in manifest_rows if start_i <= int(r["chunk_id"]) <= end_i]
        if not picked:
            raise ValueError(f"No chunks matched range '{chunk_range}'.")
        return picked, len(picked) == len(manifest_rows)

    if limit_chunks is not None:
        picked = manifest_rows[: max(1, int(limit_chunks))]
        return picked, len(picked) == len(manifest_rows)

    return manifest_rows, True


def rescore_poses_with_gnina(
    *,
    receptor_pdb: Path,
    pose_pairs: list[tuple[str, str, Path]],
    gnina_bin: str | None = None,
    device: int = 0,
    no_gpu: bool = False,
) -> dict[str, dict[str, float]]:
    """Run GNINA --score_only on a batch of docked PDBQT poses and return CNN metrics.

    Returns mapping ligand_id -> {cnn_score, cnn_affinity, cnn_vs, gnina_vina}.
    """
    exe = _find_binary(gnina_bin, "gnina", "COLABMDA_GNINA_BIN")
    if not pose_pairs:
        return {}

    results: dict[str, dict[str, float]] = {}
    with tempfile.TemporaryDirectory(prefix="cmda_gnina_", dir=_local_scratch_base()) as tmp_str:
        merged = Path(tmp_str) / "poses.pdbqt"
        ordered_ids: list[str] = []
        with merged.open("w", encoding="utf-8") as fh:
            for idx, (ligand_id, _cid, pose_path) in enumerate(pose_pairs, start=1):
                ordered_ids.append(ligand_id)
                fh.write(f"MODEL {idx}\n")
                for ln in pose_path.read_text(encoding="utf-8", errors="replace").splitlines():
                    if not ln.startswith(("MODEL", "ENDMDL")):
                        fh.write(ln + "\n")
                fh.write("ENDMDL\n")

        cmd = [exe, "--score_only", "-r", str(receptor_pdb), "-l", str(merged)]
        if no_gpu:
            cmd.append("--no_gpu")
        else:
            cmd.extend(["--device", str(device)])
        proc = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
        if proc.returncode != 0:
            raise RuntimeError(
                f"GNINA --score_only failed (rc={proc.returncode}):\n{proc.stdout[-800:]}"
            )

        cnn_scores = [float(m) for m in _GNINA_SCORE_RE.findall(proc.stdout)]
        cnn_affs = [float(m) for m in _GNINA_AFF_RE.findall(proc.stdout)]
        vina_affs = [float(m) for m in _GNINA_VINA_RE.findall(proc.stdout)]

        for idx, ligand_id in enumerate(ordered_ids):
            c_score = cnn_scores[idx] if idx < len(cnn_scores) else 0.0
            c_aff = cnn_affs[idx] if idx < len(cnn_affs) else 0.0
            g_vina = vina_affs[idx] if idx < len(vina_affs) else 0.0
            results[ligand_id] = {
                "cnn_score": round(c_score, 4),
                "cnn_affinity": round(c_aff, 4),
                "cnn_vs": round(c_score * c_aff, 4),
                "gnina_vina": round(g_vina, 4),
            }
    return results


def dock_library(
    *,
    root: str | Path | None = None,
    state: str,
    variant: str = "WT",
    site: str = "pocket",
    library: str,
    search_mode: str = "balance",
    scoring: str = "vina",
    num_modes: int = 1,
    seed: int = 20260715,
    chunk: str | None = None,
    chunk_range: str | None = None,
    limit_chunks: int | None = None,
    gpu_batch_size: int | None = None,
    chunk_timeout_s: int = 600,
    rescore_gnina: bool = False,
    unidock_bin: str | None = None,
    gnina_bin: str | None = None,
    software_test: bool = False,
    force: bool = False,
) -> dict[str, object]:
    """Run single-GPU chunked Uni-Dock screening with local-scratch staging and auto-resume."""
    state_name = _canonical_state(state)
    var_name = _validate_tag(variant, "variant")
    site_name = _validate_tag(site, "site")
    lib_name = validate_library_name(library)

    if search_mode not in SEARCH_MODES:
        raise ValueError(f"Unsupported --search-mode '{search_mode}'. Choose from: {SEARCH_MODES}")
    if scoring not in SCORING_FUNCTIONS:
        raise ValueError(f"Unsupported --scoring '{scoring}'. Choose from: {SCORING_FUNCTIONS}")
    if software_test:
        search_mode = "fast"
        if limit_chunks is None and chunk is None and chunk_range is None:
            limit_chunks = 1

    project_root = resolve_project_root(root)
    lib_dir = project_root / "data" / "libraries" / lib_name
    manifest_path = lib_dir / "chunks" / "manifest.csv"
    if not manifest_path.is_file():
        raise FileNotFoundError(
            f"Prepared library manifest not found: {manifest_path}. Run `cmda screen prep` first."
        )

    receptor_pdbqt = (
        project_root / "data" / state_name / "screening" / var_name / "receptor" / "receptor.pdbqt"
    )
    receptor_pdb = receptor_pdbqt.with_suffix(".pdb")
    box_conf = (
        project_root
        / "data"
        / state_name
        / "screening"
        / var_name
        / "sites"
        / site_name
        / "box.conf"
    )
    if not receptor_pdbqt.is_file():
        raise FileNotFoundError(
            f"Receptor PDBQT not found: {receptor_pdbqt}. Run `cmda screen box` first."
        )
    if not box_conf.is_file():
        raise FileNotFoundError(
            f"Site box.conf not found: {box_conf}. Run `cmda screen box` first."
        )

    box = parse_box_conf(box_conf)
    with manifest_path.open("r", encoding="utf-8") as handle:
        manifest_rows = list(csv.DictReader(handle))
    if not manifest_rows:
        raise ValueError(f"Manifest is empty: {manifest_path}")

    selected_rows, _ = _select_manifest_chunks(
        manifest_rows, chunk=chunk, chunk_range=chunk_range, limit_chunks=limit_chunks
    )

    dock_dir = (
        project_root / "data" / state_name / "screening" / var_name / "dock" / site_name / lib_name
    )
    out_chunks_dir = dock_dir / "chunks"
    out_chunks_dir.mkdir(parents=True, exist_ok=True)
    stage_log = StageLog(dock_dir, "SCREEN_DOCK_DONE")

    if stage_log.exists() and not force and chunk is None and chunk_range is None:
        print(
            f"[SKIP] Screening '{state_name}/{var_name}/{site_name}/{lib_name}' already verified."
        )
        return {"dock_dir": str(dock_dir), "skipped": True}

    exe = _find_binary(unidock_bin, "unidock", "COLABMDA_UNIDOCK_BIN")
    vram_mib = _detect_gpu_vram_mib()
    batch_limit = (
        max(1, int(gpu_batch_size))
        if gpu_batch_size is not None
        else recommend_batch_limit(vram_mib, search_mode)
    )

    interrupted = False
    prev_sigterm = signal.getsignal(signal.SIGTERM)

    def _handle_sigterm(signum, frame):
        nonlocal interrupted
        interrupted = True
        raise KeyboardInterrupt("Received SIGTERM; stopping cleanly after current state.")

    if os.name == "posix":
        signal.signal(signal.SIGTERM, _handle_sigterm)

    completed_now = 0
    resumed_chunks = 0
    total_docked = 0
    total_failed = 0

    try:
        for row in selected_rows:
            tag = row["chunk_id"]
            archive_name = row.get("pdbqt_file") or ""
            if not archive_name:
                raise ValueError(
                    f"Chunk {tag} has no pdbqt_file in {manifest_path}. "
                    "Re-run `cmda screen prep --format pdbqt`."
                )
            archive_path = lib_dir / "chunks" / archive_name
            if not archive_path.is_file():
                raise FileNotFoundError(f"Missing prepared chunk archive: {archive_path}")

            poses_out = out_chunks_dir / f"{tag}.poses.tar.gz"
            scores_out = out_chunks_dir / f"{tag}.scores.csv"
            log_out = out_chunks_dir / f"{tag}.log"
            failed_out = out_chunks_dir / f"{tag}_failed.csv"

            # Zero-tweak disconnect auto-resume: skip chunks with committed poses + scores.
            if (
                not force
                and poses_out.is_file()
                and poses_out.stat().st_size > 0
                and scores_out.is_file()
                and scores_out.stat().st_size > 0
            ):
                resumed_chunks += 1
                with scores_out.open("r", encoding="utf-8") as fh:
                    total_docked += max(0, sum(1 for _ in fh) - 1)
                continue

            chunk_t0 = time.perf_counter()
            scratch_base = _local_scratch_base()
            with tempfile.TemporaryDirectory(prefix=f"cmda_dock_{tag}_", dir=scratch_base) as tmp_s:
                tmp_dir = Path(tmp_s)
                in_dir = tmp_dir / "in"
                in_dir.mkdir()
                with tarfile.open(archive_path, "r:gz") as tf:
                    tf.extractall(in_dir, filter="data")

                lig_files = sorted(in_dir.rglob("*.pdbqt"))
                if not lig_files:
                    raise ValueError(f"Chunk archive contains no PDBQT files: {archive_path}")

                # Respect VRAM-safe in-flight sub-batch limit inside the chunk.
                all_ok: list[tuple[Path, Path]] = []
                all_fail: list[tuple[Path, str]] = []
                all_logs: list[str] = []
                for start in range(0, len(lig_files), batch_limit):
                    sub_ligs = lig_files[start : start + batch_limit]
                    s_ok, s_fail, s_logs = _execute_with_backoff(
                        unidock_bin=exe,
                        receptor_pdbqt=receptor_pdbqt,
                        ligand_paths=sub_ligs,
                        work_dir=tmp_dir,
                        box=box,
                        scoring=scoring,
                        search_mode=search_mode,
                        num_modes=num_modes,
                        seed=seed,
                        timeout_s=chunk_timeout_s,
                    )
                    all_ok.extend(s_ok)
                    all_fail.extend(s_fail)
                    all_logs.extend(s_logs)

                chunk_dt = time.perf_counter() - chunk_t0
                per_lig_s = chunk_dt / max(len(lig_files), 1)

                pose_triples: list[tuple[str, str, Path]] = []
                for in_p, pose_p in all_ok:
                    lig_id = in_p.stem
                    cid = _extract_compound_id(in_p, lig_id)
                    pose_triples.append((lig_id, cid, pose_p))

                cnn_map: dict[str, dict[str, float]] = {}
                if rescore_gnina and pose_triples:
                    cnn_map = rescore_poses_with_gnina(
                        receptor_pdb=receptor_pdb,
                        pose_pairs=pose_triples,
                        gnina_bin=gnina_bin,
                        no_gpu=(vram_mib is None),
                    )

                score_rows: list[dict[str, object]] = []
                for lig_id, cid, pose_p in pose_triples:
                    best_score = _parse_pose_best_score(pose_p)
                    row_data: dict[str, object] = {
                        "chunk_id": tag,
                        "ligand_id": lig_id,
                        "compound_id": cid,
                        "vina_score": f"{best_score:.3f}" if best_score is not None else "",
                        "runtime_s": f"{per_lig_s:.3f}",
                    }
                    if rescore_gnina:
                        cinfo = cnn_map.get(lig_id, {})
                        row_data["cnn_score"] = cinfo.get("cnn_score", "")
                        row_data["cnn_affinity"] = cinfo.get("cnn_affinity", "")
                        row_data["cnn_vs"] = cinfo.get("cnn_vs", "")
                    score_rows.append(row_data)

                score_fields = ["chunk_id", "ligand_id", "compound_id", "vina_score", "runtime_s"]
                if rescore_gnina:
                    score_fields.extend(["cnn_score", "cnn_affinity", "cnn_vs"])

                # Atomic 3-file commit onto durable storage.
                _atomic_pack_poses_tar_gz(
                    poses_out, [(lig_id, pose_p) for lig_id, _, pose_p in pose_triples]
                )
                _atomic_write_csv(scores_out, score_fields, score_rows)
                _atomic_write_text(
                    log_out,
                    f"chunk_id: {tag}\n"
                    f"search_mode: {search_mode}\n"
                    f"scoring: {scoring}\n"
                    f"ligands_total: {len(lig_files)}\n"
                    f"docked: {len(pose_triples)}\n"
                    f"failed: {len(all_fail)}\n"
                    f"wall_s: {chunk_dt:.2f}\n"
                    f"speed_lig_s: {len(pose_triples) / max(chunk_dt, 1e-6):.2f}\n\n"
                    + "\n".join(all_logs),
                )
                if all_fail:
                    fail_rows = [
                        {
                            "chunk_id": tag,
                            "ligand_id": lp.stem,
                            "compound_id": _extract_compound_id(lp, lp.stem),
                            "reason": reason,
                        }
                        for lp, reason in all_fail
                    ]
                    _atomic_write_csv(
                        failed_out,
                        ["chunk_id", "ligand_id", "compound_id", "reason"],
                        fail_rows,
                    )
                else:
                    failed_out.unlink(missing_ok=True)

                completed_now += 1
                total_docked += len(pose_triples)
                total_failed += len(all_fail)
                print(
                    f"[CHUNK {tag}] docked={len(pose_triples)}/{len(lig_files)} "
                    f"failed={len(all_fail)} wall={chunk_dt:.1f}s "
                    f"({len(pose_triples) / max(chunk_dt, 1e-6):.1f} lig/s)"
                )
    except KeyboardInterrupt:
        # Clean up any stray hidden .tmp files in out_chunks_dir; committed chunks stay intact.
        for leftover in out_chunks_dir.glob(".*.tmp"):
            leftover.unlink(missing_ok=True)
        print(
            f"[INTERRUPTED] Saved {completed_now} new chunk(s) (+{resumed_chunks} resumed). "
            "Re-run the exact same command to resume seamlessly."
        )
        return {
            "dock_dir": str(dock_dir),
            "interrupted": True,
            "completed_chunks": completed_now,
            "resumed_chunks": resumed_chunks,
            "docked": total_docked,
            "failed": total_failed,
        }
    finally:
        if os.name == "posix":
            signal.signal(signal.SIGTERM, prev_sigterm)

    # Mark campaign complete in mirrored logs/ once every manifest chunk is committed.
    all_tags = [r["chunk_id"] for r in manifest_rows]
    all_committed = all(
        (out_chunks_dir / f"{t}.poses.tar.gz").is_file()
        and (out_chunks_dir / f"{t}.scores.csv").is_file()
        for t in all_tags
    )
    if all_committed and not interrupted:
        stage_log.write_text(
            f"state: {state_name}\n"
            f"variant: {var_name}\n"
            f"site: {site_name}\n"
            f"library: {lib_name}\n"
            f"search_mode: {search_mode}\n"
            f"scoring: {scoring}\n"
            f"chunks_total: {len(all_tags)}\n"
            f"rescore_gnina: {rescore_gnina}\n"
        )

    print(
        f"[OK] Screening '{state_name}/{var_name}/{site_name}/{lib_name}': "
        f"chunks_done={completed_now} resumed={resumed_chunks} "
        f"docked={total_docked} failed={total_failed} -> {dock_dir}"
    )
    return {
        "dock_dir": str(dock_dir),
        "skipped": False,
        "interrupted": False,
        "completed_chunks": completed_now,
        "resumed_chunks": resumed_chunks,
        "docked": total_docked,
        "failed": total_failed,
        "all_committed": all_committed,
    }
