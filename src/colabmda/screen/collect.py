"""Collect chunked screening outputs into ranked tables, order sheet, poses, and QC plot.

Produces lean, standard screening deliverables under ColabMDA's analysis layout:

    <project>/data/<state>/analysis/<variant>/screening/<site>/<lib>/
        tables/
            ranked_hits.csv     # all docked compounds sorted by score + vendor & descriptor metadata
            order_sheet.csv     # top-K hits with vendor SKUs, purchasability & cross-vendor aliases
            summary.csv         # score quantiles and counts
        view/
            top_hits.pdbqt      # multi-MODEL 3D docked poses of the top-K hits
            hits.pml            # PyMOL review script (receptor + box + top_hits.pdbqt)
        figures/
            scores.png          # 300-DPI score distribution & MW-bias QC figure

Verified completion is written to mirrored `logs/` via `StageLog`.
"""

from __future__ import annotations

import csv
import statistics
import tarfile
from pathlib import Path

from colabmda.core.logs import StageLog
from colabmda.core.project import resolve_project_root
from colabmda.screen.box import _canonical_state, _validate_tag, parse_box_conf
from colabmda.screen.dataset import _atomic_write_csv, _atomic_write_text, validate_library_name


def _load_id_map(
    lib_dir: Path,
) -> tuple[dict[str, dict[str, str]], dict[str, list[str]]]:
    """Load primary metadata and cross-vendor alias list keyed by compound_id."""
    primary: dict[str, dict[str, str]] = {}
    aliases: dict[str, list[str]] = {}
    id_map_path = lib_dir / "normalized" / "id_map.csv"
    if not id_map_path.is_file():
        return primary, aliases
    with id_map_path.open("r", encoding="utf-8") as fh:
        for row in csv.DictReader(fh):
            cid = row.get("compound_id", "")
            if not cid:
                continue
            status = row.get("status", "")
            if status == "accepted" and cid not in primary:
                primary[cid] = dict(row)
            elif status == "duplicate":
                vendor = row.get("vendor", "custom")
                source_id = row.get("source_id", "")
                tier = row.get("purchasability", "unknown")
                if source_id:
                    aliases.setdefault(cid, []).append(f"{vendor}:{source_id}({tier})")
    return primary, aliases


def _load_descriptors(lib_dir: Path) -> dict[str, dict[str, str]]:
    desc_path = lib_dir / "normalized" / "descriptors.csv"
    if not desc_path.is_file():
        return {}
    out: dict[str, dict[str, str]] = {}
    with desc_path.open("r", encoding="utf-8") as fh:
        for row in csv.DictReader(fh):
            cid = row.get("compound_id", "")
            if cid:
                out[cid] = dict(row)
    return out


def _select_diverse_top(
    rows: list[dict[str, object]],
    *,
    top_k: int,
    tanimoto: float,
) -> list[dict[str, object]]:
    """Select top-K hits deduplicated by Morgan Tanimoto similarity (greedy rank-ordered)."""
    from rdkit import Chem, DataStructs
    from rdkit.Chem import rdFingerprintGenerator

    gen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
    selected: list[dict[str, object]] = []
    fps = []
    for row in rows:
        smi = str(row.get("canonical_smiles", "")).strip()
        mol = Chem.MolFromSmiles(smi) if smi else None
        if mol is None:
            selected.append(row)
            if len(selected) >= top_k:
                break
            continue
        fp = gen.GetFingerprint(mol)
        if fps and max(DataStructs.BulkTanimotoSimilarity(fp, fps)) >= tanimoto:
            continue
        selected.append(row)
        fps.append(fp)
        if len(selected) >= top_k:
            break
    return selected


def _extract_top_poses_pdbqt(
    dock_chunks_dir: Path,
    top_rows: list[dict[str, object]],
    dest_pdbqt: Path,
) -> int:
    """Extract docked PDBQT poses for the top-K hits from committed chunk archives."""
    wanted_by_chunk: dict[str, list[tuple[int, str, str, str]]] = {}
    for rank, row in enumerate(top_rows, start=1):
        cid_chunk = str(row["chunk_id"])
        wanted_by_chunk.setdefault(cid_chunk, []).append(
            (rank, str(row["ligand_id"]), str(row["compound_id"]), str(row["vina_score"]))
        )

    extracted: dict[int, str] = {}
    for chunk_id, items in wanted_by_chunk.items():
        archive = dock_chunks_dir / f"{chunk_id}.poses.tar.gz"
        if not archive.is_file():
            continue
        lookup = {
            f"{lig_id}.pdbqt": (rank, lig_id, cid, score) for rank, lig_id, cid, score in items
        }
        with tarfile.open(archive, "r:gz") as tf:
            for member in tf.getmembers():
                base = Path(member.name).name
                if base not in lookup:
                    continue
                rank, lig_id, cid, score = lookup[base]
                fh = tf.extractfile(member)
                if fh is None:
                    continue
                raw = fh.read().decode("utf-8", errors="replace")
                body_lines = [
                    ln for ln in raw.splitlines() if not ln.startswith(("MODEL", "ENDMDL"))
                ]
                extracted[rank] = (
                    f"MODEL {rank}\n"
                    f"REMARK  RANK = {rank}  COMPOUND_ID = {cid}  SCORE = {score}\n"
                    + "\n".join(body_lines)
                    + "\nENDMDL\n"
                )

    ordered = [extracted[r] for r in sorted(extracted)]
    _atomic_write_text(dest_pdbqt, "".join(ordered) if ordered else "REMARK No poses extracted\n")
    return len(ordered)


def _build_hits_pml(
    *,
    receptor_rel: str,
    poses_rel: str,
    box: dict[str, str] | None,
) -> str:
    box_block = ""
    if box and all(
        k in box for k in ("CENTER_X", "CENTER_Y", "CENTER_Z", "SIZE_X", "SIZE_Y", "SIZE_Z")
    ):
        cx, cy, cz = float(box["CENTER_X"]), float(box["CENTER_Y"]), float(box["CENTER_Z"])
        hx, hy, hz = (
            float(box["SIZE_X"]) / 2.0,
            float(box["SIZE_Y"]) / 2.0,
            float(box["SIZE_Z"]) / 2.0,
        )
        box_block = (
            "python\n"
            "from pymol import cmd\n"
            "from pymol.cgo import BEGIN, COLOR, END, LINES, VERTEX\n"
            f"x0, x1 = {cx - hx:.3f}, {cx + hx:.3f}\n"
            f"y0, y1 = {cy - hy:.3f}, {cy + hy:.3f}\n"
            f"z0, z1 = {cz - hz:.3f}, {cz + hz:.3f}\n"
            "edges = [\n"
            "  ((x0,y0,z0),(x1,y0,z0)), ((x0,y1,z0),(x1,y1,z0)), ((x0,y0,z1),(x1,y0,z1)), ((x0,y1,z1),(x1,y1,z1)),\n"
            "  ((x0,y0,z0),(x0,y1,z0)), ((x1,y0,z0),(x1,y1,z0)), ((x0,y0,z1),(x0,y1,z1)), ((x1,y0,z1),(x1,y1,z1)),\n"
            "  ((x0,y0,z0),(x0,y0,z1)), ((x1,y0,z0),(x1,y0,z1)), ((x0,y1,z0),(x0,y1,z1)), ((x1,y1,z0),(x1,y1,z1)),\n"
            "]\n"
            "obj = [BEGIN, LINES, COLOR, 0.1, 0.8, 0.2]\n"
            "for a, b in edges:\n"
            "    obj.extend([VERTEX, *a, VERTEX, *b])\n"
            "obj.append(END)\n"
            "cmd.load_cgo(obj, 'docking_box')\n"
            "python end\n"
        )
    return (
        f"load {receptor_rel}, receptor\n"
        f"load {poses_rel}, top_hits\n"
        "hide everything\n"
        "show cartoon, receptor\n"
        "color slate, receptor\n"
        "select cofactors, receptor and resn ATP+ADP+GTP+GDP+MG+ZN\n"
        "show sticks, cofactors and not resn MG+ZN\n"
        "show spheres, cofactors and resn MG+ZN\n"
        "set sphere_scale, 0.35, cofactors\n"
        "show sticks, top_hits\n"
        "color tv_orange, top_hits and elem C\n"
        f"{box_block}"
        "zoom top_hits, 8\n"
    )


def _quantile(sorted_vals: list[float], q: float) -> float:
    if not sorted_vals:
        return 0.0
    pos = max(0, min(len(sorted_vals) - 1, int(round(q * (len(sorted_vals) - 1)))))
    return sorted_vals[pos]


def collect_screening(
    *,
    root: str | Path | None = None,
    state: str,
    variant: str = "WT",
    site: str = "pocket",
    library: str,
    top_k: int = 50,
    medchem_only: bool = False,
    diverse: bool = False,
    tanimoto: float = 0.65,
    rank_by: str = "vina_score",
    force: bool = False,
) -> dict[str, object]:
    """Merge docked chunks into ranked_hits.csv, order_sheet.csv, top poses, PyMOL, and QC plot."""
    state_name = _canonical_state(state)
    var_name = _validate_tag(variant, "variant")
    site_name = _validate_tag(site, "site")
    lib_name = validate_library_name(library)
    if rank_by not in {"vina_score", "cnn_vs", "cnn_affinity", "le"}:
        raise ValueError("Unsupported --rank-by. Choose from: vina_score, cnn_vs, cnn_affinity, le")

    project_root = resolve_project_root(root)
    lib_dir = project_root / "data" / "libraries" / lib_name
    dock_chunks_dir = (
        project_root
        / "data"
        / state_name
        / "screening"
        / var_name
        / "dock"
        / site_name
        / lib_name
        / "chunks"
    )
    score_files = sorted(dock_chunks_dir.glob("*.scores.csv"))
    if not score_files:
        raise FileNotFoundError(
            f"No committed chunk scores found in {dock_chunks_dir}. Run `cmda screen dock` first."
        )

    out_dir = (
        project_root
        / "data"
        / state_name
        / "analysis"
        / var_name
        / "screening"
        / site_name
        / lib_name
    )
    tables_dir = out_dir / "tables"
    figures_dir = out_dir / "figures"
    view_dir = out_dir / "view"
    tables_dir.mkdir(parents=True, exist_ok=True)
    figures_dir.mkdir(parents=True, exist_ok=True)
    view_dir.mkdir(parents=True, exist_ok=True)

    stage_log = StageLog(out_dir, "SCREEN_ANALYSIS_DONE")
    if stage_log.exists() and not force:
        print(f"[SKIP] Screening deliverables already verified ({stage_log.path}).")
        return {"analysis_dir": str(out_dir), "skipped": True}

    primary_map, alias_map = _load_id_map(lib_dir)
    desc_map = _load_descriptors(lib_dir)

    # Deduplicate protomers/repeats by keeping best-scoring entry per compound_id.
    best_by_cid: dict[str, dict[str, object]] = {}
    has_cnn = False
    for sf in score_files:
        with sf.open("r", encoding="utf-8") as fh:
            for row in csv.DictReader(fh):
                cid = (row.get("compound_id") or "").strip()
                sc_str = (row.get("vina_score") or "").strip()
                if not cid or not sc_str:
                    continue
                try:
                    vina_score = float(sc_str)
                except ValueError:
                    continue

                cnn_score = row.get("cnn_score", "")
                cnn_aff = row.get("cnn_affinity", "")
                cnn_vs = row.get("cnn_vs", "")
                if cnn_vs not in ("", None):
                    has_cnn = True

                id_info = primary_map.get(cid, {})
                desc = desc_map.get(cid, {})
                n_heavy_s = desc.get("n_heavy", "")
                le_val = ""
                if n_heavy_s not in ("", None):
                    try:
                        nh = int(n_heavy_s)
                        if nh > 0:
                            le_val = round(-vina_score / nh, 4)
                    except ValueError:
                        pass

                merged: dict[str, object] = {
                    "compound_id": cid,
                    "ligand_id": row.get("ligand_id", ""),
                    "chunk_id": row.get("chunk_id", ""),
                    "source_id": id_info.get("source_id", cid),
                    "vendor": id_info.get("vendor", "custom"),
                    "purchasability": id_info.get("purchasability", "unknown"),
                    "tranche": id_info.get("tranche", ""),
                    "other_vendors": ";".join(alias_map.get(cid, [])),
                    "vina_score": round(vina_score, 3),
                    "le": le_val,
                    "cnn_score": cnn_score,
                    "cnn_affinity": cnn_aff,
                    "cnn_vs": cnn_vs,
                    "mw": desc.get("mw", ""),
                    "clogp": desc.get("clogp", ""),
                    "rotb": desc.get("rotb", ""),
                    "n_heavy": n_heavy_s,
                    "qed": desc.get("qed", ""),
                    "cns_mpo": desc.get("cns_mpo", ""),
                    "pains": desc.get("pains", ""),
                    "brenk": desc.get("brenk", ""),
                    "pass_medchem": desc.get("pass_medchem", ""),
                    "canonical_smiles": id_info.get(
                        "canonical_smiles", desc.get("canonical_smiles", "")
                    ),
                }

                prev = best_by_cid.get(cid)
                if prev is None or vina_score < float(prev["vina_score"]):
                    best_by_cid[cid] = merged

    if not best_by_cid:
        raise ValueError(f"No valid docking scores found in {dock_chunks_dir}")

    ranked_rows = list(best_by_cid.values())

    def _sort_key(r: dict[str, object]):
        if rank_by == "cnn_vs" and r["cnn_vs"] != "":
            return (-float(r["cnn_vs"]), float(r["vina_score"]), str(r["compound_id"]))
        if rank_by == "cnn_affinity" and r["cnn_affinity"] != "":
            return (-float(r["cnn_affinity"]), float(r["vina_score"]), str(r["compound_id"]))
        if rank_by == "le" and r["le"] != "":
            return (-float(r["le"]), float(r["vina_score"]), str(r["compound_id"]))
        return (float(r["vina_score"]), str(r["compound_id"]))

    ranked_rows.sort(key=_sort_key)

    # Compute robust Z-score on vina_score (MAD-scaled) for size/library normalization.
    all_scores = [float(r["vina_score"]) for r in ranked_rows]
    med = statistics.median(all_scores)
    mad = statistics.median([abs(s - med) for s in all_scores])
    scale = 1.4826 * mad
    for rank_idx, row in enumerate(ranked_rows, start=1):
        row["rank"] = rank_idx
        row["z_robust"] = (
            round((float(row["vina_score"]) - med) / scale, 3) if scale > 1e-9 else 0.0
        )

    ranked_fields = [
        "rank",
        "compound_id",
        "source_id",
        "vendor",
        "purchasability",
        "tranche",
        "other_vendors",
        "vina_score",
        "z_robust",
        "le",
        "cnn_score",
        "cnn_affinity",
        "cnn_vs",
        "mw",
        "clogp",
        "rotb",
        "n_heavy",
        "qed",
        "cns_mpo",
        "pains",
        "brenk",
        "pass_medchem",
        "chunk_id",
        "ligand_id",
        "canonical_smiles",
    ]
    _atomic_write_csv(tables_dir / "ranked_hits.csv", ranked_fields, ranked_rows)

    candidate_pool = ranked_rows
    if medchem_only:
        candidate_pool = [
            r for r in ranked_rows if str(r.get("pass_medchem", "")) in {"1", "True", ""}
        ]
    if diverse:
        top_rows = _select_diverse_top(candidate_pool, top_k=top_k, tanimoto=tanimoto)
    else:
        top_rows = candidate_pool[:top_k]

    order_rows = []
    for order_rank, r in enumerate(top_rows, start=1):
        order_rows.append(
            {
                "order_rank": order_rank,
                "global_rank": r["rank"],
                "compound_id": r["compound_id"],
                "source_id": r["source_id"],
                "vendor": r["vendor"],
                "purchasability": r["purchasability"],
                "other_vendors": r["other_vendors"],
                "tranche": r["tranche"],
                "vina_score": r["vina_score"],
                "le": r["le"],
                "cnn_score": r["cnn_score"],
                "cnn_vs": r["cnn_vs"],
                "mw": r["mw"],
                "clogp": r["clogp"],
                "rotb": r["rotb"],
                "qed": r["qed"],
                "cns_mpo": r["cns_mpo"],
                "pass_medchem": r["pass_medchem"],
                "canonical_smiles": r["canonical_smiles"],
            }
        )
    _atomic_write_csv(
        tables_dir / "order_sheet.csv",
        [
            "order_rank",
            "global_rank",
            "compound_id",
            "source_id",
            "vendor",
            "purchasability",
            "other_vendors",
            "tranche",
            "vina_score",
            "le",
            "cnn_score",
            "cnn_vs",
            "mw",
            "clogp",
            "rotb",
            "qed",
            "cns_mpo",
            "pass_medchem",
            "canonical_smiles",
        ],
        order_rows,
    )

    sorted_scores = sorted(all_scores)
    summary_rows = [
        {
            "state": state_name,
            "variant": var_name,
            "site": site_name,
            "library": lib_name,
            "chunks_merged": len(score_files),
            "docked_unique": len(ranked_rows),
            "selected_top_k": len(order_rows),
            "best_score": f"{sorted_scores[0]:.3f}",
            "p01_score": f"{_quantile(sorted_scores, 0.01):.3f}",
            "p05_score": f"{_quantile(sorted_scores, 0.05):.3f}",
            "median_score": f"{med:.3f}",
            "has_cnn": int(has_cnn),
            "medchem_only": int(medchem_only),
            "diverse": int(diverse),
        }
    ]
    _atomic_write_csv(
        tables_dir / "summary.csv",
        list(summary_rows[0].keys()),
        summary_rows,
    )

    poses_extracted = _extract_top_poses_pdbqt(
        dock_chunks_dir, top_rows, view_dir / "top_hits.pdbqt"
    )

    box_conf_path = (
        project_root
        / "data"
        / state_name
        / "screening"
        / var_name
        / "sites"
        / site_name
        / "box.conf"
    )
    box_cfg = parse_box_conf(box_conf_path) if box_conf_path.is_file() else None
    receptor_rel = f"../../../../../../screening/{var_name}/receptor/receptor.pdb"
    _atomic_write_text(
        view_dir / "hits.pml",
        _build_hits_pml(receptor_rel=receptor_rel, poses_rel="top_hits.pdbqt", box=box_cfg),
    )

    from colabmda.screen.figures import plot_screening_qc

    plot_screening_qc(
        ranked_rows=ranked_rows,
        top_ids={str(r["compound_id"]) for r in top_rows},
        out_png=figures_dir / "scores.png",
        title=f"{state_name}/{var_name} — {site_name} × {lib_name}",
    )

    stage_log.write_text(
        f"state: {state_name}\n"
        f"variant: {var_name}\n"
        f"site: {site_name}\n"
        f"library: {lib_name}\n"
        f"docked_unique: {len(ranked_rows)}\n"
        f"selected_top_k: {len(order_rows)}\n"
        f"poses_extracted: {poses_extracted}\n"
        f"best_score: {sorted_scores[0]:.3f}\n"
    )

    print(
        f"[OK] Collected '{state_name}/{var_name}/{site_name}/{lib_name}': "
        f"docked={len(ranked_rows)}, best={sorted_scores[0]:.3f} kcal/mol, "
        f"top_k={len(order_rows)} -> {out_dir}"
    )
    return {
        "analysis_dir": str(out_dir),
        "skipped": False,
        "docked_unique": len(ranked_rows),
        "selected_top_k": len(order_rows),
        "poses_extracted": poses_extracted,
        "best_score": sorted_scores[0],
    }
