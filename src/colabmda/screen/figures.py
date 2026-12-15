"""Standalone 300-DPI Agg Matplotlib QC plots for virtual screening deliverables.

Kept strictly separate from numerical calculation modules per ColabMDA architecture rules.
"""

from __future__ import annotations

import os
import tempfile
from pathlib import Path


def plot_screening_qc(
    *,
    ranked_rows: list[dict[str, object]],
    top_ids: set[str],
    out_png: Path,
    title: str = "Virtual Screening Score QC",
) -> Path:
    """Render a 2-panel 300-DPI PNG: score distribution + score vs molecular weight."""
    os.environ["MPLBACKEND"] = "Agg"
    import matplotlib

    matplotlib.use("Agg", force=True)
    import matplotlib.pyplot as plt

    scores: list[float] = []
    mw_all: list[float] = []
    sc_mw_all: list[float] = []
    mw_top: list[float] = []
    sc_mw_top: list[float] = []

    for row in ranked_rows:
        try:
            sc = float(row["vina_score"])
        except (KeyError, TypeError, ValueError):
            continue
        scores.append(sc)
        mw_raw = row.get("mw", "")
        if mw_raw not in ("", None):
            try:
                mw = float(mw_raw)
            except (TypeError, ValueError):
                continue
            mw_all.append(mw)
            sc_mw_all.append(sc)
            if str(row.get("compound_id", "")) in top_ids:
                mw_top.append(mw)
                sc_mw_top.append(sc)

    fig, axes = plt.subplots(1, 2, figsize=(10.5, 4.2), dpi=300)

    # Panel 1: Vina score histogram (focus on favorable <= 0 kcal/mol when present)
    ax0 = axes[0]
    if scores:
        scores_sorted = sorted(scores)
        median = scores_sorted[len(scores_sorted) // 2]
        favorable = [s for s in scores if s <= 0.0]
        plot_scores = favorable if favorable else scores
        omitted = len(scores) - len(plot_scores)
        bins = min(35, max(10, int(len(plot_scores) ** 0.5)))
        ax0.hist(
            plot_scores,
            bins=bins,
            color="#2b6cb0",
            alpha=0.82,
            edgecolor="white",
            linewidth=0.5,
        )
        ax0.axvline(
            median, color="#1a202c", linestyle="--", linewidth=1.2, label=f"Median ({median:.2f})"
        )
        ax0.axvline(
            scores_sorted[0],
            color="#c53030",
            linestyle=":",
            linewidth=1.3,
            label=f"Best ({scores_sorted[0]:.2f})",
        )
        if omitted:
            ax0.text(
                0.98,
                0.95,
                f"{omitted} clashed (>0) omitted",
                transform=ax0.transAxes,
                ha="right",
                va="top",
                fontsize=7.5,
                color="#4a5568",
            )
        ax0.legend(frameon=False, fontsize=8, loc="upper left")
    ax0.set_xlabel("Docking Score (kcal/mol)")
    ax0.set_ylabel("Ligand Count")
    ax0.set_title("Score Distribution")
    ax0.spines["top"].set_visible(False)
    ax0.spines["right"].set_visible(False)

    # Panel 2: Score vs Molecular Weight (size-bias check)
    ax1 = axes[1]
    if mw_all:
        fav_pairs = [(m, s) for m, s in zip(mw_all, sc_mw_all) if s <= 0.0]
        if fav_pairs:
            p_mw, p_sc = zip(*fav_pairs)
        else:
            p_mw, p_sc = mw_all, sc_mw_all
        ax1.scatter(p_mw, p_sc, s=14, alpha=0.45, color="#4a5568", label="All docked")
        if mw_top:
            ax1.scatter(mw_top, sc_mw_top, s=26, alpha=0.95, color="#c53030", label="Top hits")
        ax1.legend(frameon=False, fontsize=8)
        ax1.set_xlabel("Molecular Weight (Da)")
        ax1.set_ylabel("Docking Score (kcal/mol)")
        ax1.set_title("Score vs Molecular Weight")
    else:
        ax1.text(0.5, 0.5, "No MW descriptors available", ha="center", va="center")
        ax1.set_axis_off()
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)

    fig.suptitle(title, fontsize=11, y=0.99)
    fig.tight_layout()

    out_png.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(
        "wb", dir=out_png.parent, delete=False, prefix=f".{out_png.name}.", suffix=".tmp"
    ) as tmp:
        tmp_path = Path(tmp.name)
    try:
        fig.savefig(tmp_path, dpi=300, format="png")
        plt.close(fig)
        tmp_path.replace(out_png)
    finally:
        tmp_path.unlink(missing_ok=True)
    return out_png
