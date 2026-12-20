#!/usr/bin/env python3
"""
plot_coaccessibility_matrix.py — Shi Fig 2C cleanup.

Shi 2C shows a cell-type × condition correlation matrix of Cicero
co-accessibility. Our stratified Cicero is run per condition (not per
cell type), so the most-faithful condition-level matrix is degenerate
(2×2). We instead produce a richer comparison that exposes the same
structural question (does the regulatory network differ between
conditions?) using the data we have:

  - Pearson r of shared peak-pair coaccess between control and treatment
  - Hexbin density scatter of paired coaccess values (the existing plot)
  - r and shared-pair counts split by peak-pair biotype using the
    peak annotation file (Promoter-Distal, Distal-Distal, etc.)
  - r split by genomic distance bins (0-50 kb, 50-200 kb, 200-500 kb)

Inputs:
  --connections-ctrl     Cicero connections TSV (control)
  --connections-trt      Cicero connections TSV (treatment)
  --peak-annotation      peaks_annotated.tsv (peakType column required)

Outputs (in --outdir):
  coacc_correlation_matrix.{pdf,png,svg} — multi-panel summary figure (print-size house style)
  coacc_correlation_summary.tsv          — long table of r per stratum
"""

import argparse
import os
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import forge_plot_style as fps  # noqa: E402  (print-size house style; bin/forge_plot_style.py)
fps.apply()


DISTANCE_BINS = [(0, 50_000), (50_000, 200_000), (200_000, 500_000)]


def parse_args():
    p = argparse.ArgumentParser()
    p.add_argument("--connections-ctrl", required=True)
    p.add_argument("--connections-trt", required=True)
    p.add_argument("--peak-annotation", required=True)
    p.add_argument("--control-label", default="control")
    p.add_argument("--treatment-label", default="treatment")
    p.add_argument("--outdir", default=".")
    return p.parse_args()


def load_connections(path):
    df = pd.read_csv(path, sep="\t")
    cols = list(df.columns)
    df = df.rename(columns={cols[0]: "Peak1", cols[1]: "Peak2", cols[2]: "coaccess"})
    df["coaccess"] = pd.to_numeric(df["coaccess"], errors="coerce")
    return df.dropna(subset=["coaccess"])


def _peak_midpoint(peak_id):
    try:
        chrom, span = peak_id.split(":")
        start, end = span.split("-")
        return chrom, (int(start) + int(end)) // 2
    except Exception:
        return None, None


def main():
    args = parse_args()
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    ctrl = load_connections(args.connections_ctrl)
    trt = load_connections(args.connections_trt)

    # canonical pair key
    for d in (ctrl, trt):
        a = np.minimum(d["Peak1"], d["Peak2"])
        b = np.maximum(d["Peak1"], d["Peak2"])
        d["pair_key"] = a + "||" + b

    ctrl_d = ctrl.groupby("pair_key", as_index=False)["coaccess"].mean()
    trt_d = trt.groupby("pair_key", as_index=False)["coaccess"].mean()
    merged = ctrl_d.merge(trt_d, on="pair_key", suffixes=("_ctrl", "_trt"), how="inner")
    print(f"[2C] shared peak pairs: {len(merged):,}", flush=True)

    annot = pd.read_csv(args.peak_annotation, sep="\t")
    pt_map = dict(zip(annot["peak_id"].astype(str), annot["peakType"].astype(str)))

    pairs = merged["pair_key"].str.split("||", expand=True, regex=False)
    pairs.columns = ["Peak1", "Peak2"]
    merged["pt1"] = pairs["Peak1"].map(pt_map).fillna("Distal")
    merged["pt2"] = pairs["Peak2"].map(pt_map).fillna("Distal")
    merged["pair_type"] = merged.apply(
        lambda r: "-".join(sorted([r["pt1"], r["pt2"]])), axis=1)

    # Distance bin (skip pairs from different chromosomes)
    chr1, mid1 = zip(*pairs["Peak1"].map(_peak_midpoint))
    chr2, mid2 = zip(*pairs["Peak2"].map(_peak_midpoint))
    chr1 = pd.Series(chr1); chr2 = pd.Series(chr2)
    mid1 = pd.Series(mid1); mid2 = pd.Series(mid2)
    same_chr = (chr1 == chr2)
    distance = (mid2 - mid1).abs().where(same_chr, np.nan)
    merged["distance"] = distance.values

    # Stratified r values
    rows = []
    rows.append(_record("all", "all", merged))
    for pt, sub in merged.groupby("pair_type"):
        if len(sub) >= 50:
            rows.append(_record("pair_type", pt, sub))
    for lo, hi in DISTANCE_BINS:
        sub = merged[(merged["distance"] >= lo) & (merged["distance"] < hi)]
        if len(sub) >= 50:
            rows.append(_record("distance_kb", f"{lo//1000}-{hi//1000}", sub))

    summary = pd.DataFrame(rows)
    summary.to_csv(outdir / "coacc_correlation_summary.tsv", sep="\t", index=False)

    # Render multi-panel figure at print size. Panels are placed in mm (x, y from bottom-left, w, h).
    FW, FH = 174.0, 118.0                                    # Cell Press full width
    fig = plt.figure(figsize=(FW * fps.MM, FH * fps.MM))
    def _ax(x, y, w, h):
        return fig.add_axes([x / FW, y / FH, w / FW, h / FH])
    ax_hex  = _ax(14, 64, 40, 40)
    ax_mat  = _ax(72, 68, 32, 32)
    ax_pt   = _ax(14, 16, 44, 28)
    ax_dist = _ax(74, 16, 28, 28)
    ax_sum  = _ax(122, 8, 50, 96)

    # 1. Hexbin (rasterized: one hexagon per occupied bin would bloat the PDF)
    if len(merged) > 10:
        hb = ax_hex.hexbin(merged["coaccess_ctrl"], merged["coaccess_trt"],
                          gridsize=50, cmap="YlOrRd", mincnt=1, linewidths=0,
                          rasterized=True)
        fps.colorbar(fig, hb, ax_hex, label="count")
    r_all = summary.loc[summary["stratum"] == "all", "pearson_r"].iloc[0]
    ax_hex.set_xlabel(f"{args.control_label} coaccess")
    ax_hex.set_ylabel(f"{args.treatment_label} coaccess")
    lim = (min(ax_hex.get_xlim()[0], ax_hex.get_ylim()[0]),
           max(ax_hex.get_xlim()[1], ax_hex.get_ylim()[1]))
    ax_hex.plot(lim, lim, "--", color="gray", linewidth=0.5)
    fps.finish(ax_hex, f"All pairs — r = {r_all:.3f}")

    # 2. 2x2 condition matrix
    M = np.array([[1.0, r_all], [r_all, 1.0]])
    im = ax_mat.imshow(M, vmin=-1, vmax=1, cmap="RdBu_r")
    ax_mat.set_xticks([0, 1]); ax_mat.set_yticks([0, 1])
    ax_mat.set_xticklabels([args.control_label, args.treatment_label])
    ax_mat.set_yticklabels([args.control_label, args.treatment_label])
    for i in range(2):
        for j in range(2):
            ax_mat.text(j, i, f"{M[i, j]:.3f}", ha="center", va="center",
                       color="white" if abs(M[i, j]) > 0.6 else "black",
                       fontsize=fps.FS_TICK)
    for side in ("top", "right"):
        ax_mat.spines[side].set_visible(True)
    fps.finish(ax_mat, "Condition correlation matrix")
    cax_mat = _ax(106, 68, 2.2, 32)
    cb = fig.colorbar(im, cax=cax_mat)
    cb.set_label("Pearson r", fontsize=fps.FS_TICK)
    cb.ax.tick_params(labelsize=fps.FS_TICK, width=0.4, length=1.5)
    cb.outline.set_linewidth(0.4)

    # 3. Per-pair-type bar
    pt_rows = summary[summary["stratum"] == "pair_type"]
    if not pt_rows.empty:
        ax_pt.bar(pt_rows["value"], pt_rows["pearson_r"], color="#4c72b0",
                  linewidth=0)
        ax_pt.set_ylabel("Pearson r")
        ax_pt.tick_params(axis="x", rotation=30)
        for tl in ax_pt.get_xticklabels():
            tl.set_horizontalalignment("right")
            tl.set_rotation_mode("anchor")
        ax_pt.axhline(0, color="gray", linewidth=0.5)
        fps.finish(ax_pt, "Correlation by peak-pair biotype")
    else:
        ax_pt.set_axis_off()

    # 4. Per-distance bar
    dist_rows = summary[summary["stratum"] == "distance_kb"]
    if not dist_rows.empty:
        ax_dist.bar(dist_rows["value"], dist_rows["pearson_r"], color="#55a868",
                    linewidth=0)
        ax_dist.set_ylabel("Pearson r")
        ax_dist.axhline(0, color="gray", linewidth=0.5)
        fps.finish(ax_dist, "Correlation by genomic distance (kb)")
    else:
        ax_dist.set_axis_off()

    # 5. Summary table (the same numbers as coacc_correlation_summary.tsv)
    ax_sum.axis("off")
    table_rows = [["stratum", "value", "n_pairs", "Pearson r", "p"]]
    for _, r in summary.iterrows():
        table_rows.append([r["stratum"], str(r["value"]), f"{int(r['n_pairs']):,}",
                          f"{r['pearson_r']:.3f}", f"{r['pval']:.1e}"])
    tbl = ax_sum.table(cellText=table_rows[1:], colLabels=table_rows[0],
                      loc="center", cellLoc="left")
    tbl.auto_set_font_size(False); tbl.set_fontsize(fps.FS_ANNOT)
    # Column widths from the measured text (one uniform font size): auto_set_column_width
    # under-sized "value", so long pair types (e.g. Intronic-Promoter) ran into n_pairs.
    renderer = fig.canvas.get_renderer()
    ax_w_px = ax_sum.get_window_extent(renderer).width
    cells = tbl.get_celld()
    cell_pad = 0.04                                           # text inset, fraction of cell width (mpl default 0.1)
    gap_px = 0.6 * fps.FS_ANNOT * fig.dpi / 72.0              # extra breathing room per column
    widths = {}
    for (row, col), cell in cells.items():
        cell.PAD = cell_pad
        txt_w = cell.get_text().get_window_extent(renderer).width
        need = (txt_w + gap_px) / (1.0 - 2.0 * cell_pad)
        widths[col] = max(widths.get(col, 0.0), need / ax_w_px)
    total = sum(widths.values())
    if total > 1.0:                                           # never wider than its panel
        widths = {c: w / total for c, w in widths.items()}
    for (row, col), cell in cells.items():
        cell.set_width(widths[col])
    for cell in cells.values():
        cell.set_linewidth(0.3)
        cell.set_height(cell.get_height() * 1.3)

    fig.suptitle(f"Cicero co-accessibility — {args.control_label} vs {args.treatment_label}",
                 fontsize=fps.FS_TITLE + 1, fontweight="bold", y=(FH - 2) / FH)
    # Same published names (pdf + png); svg added for editable text.
    fps.save(fig, str(outdir / "coacc_correlation_matrix"))
    print(f"[2C] wrote multi-panel correlation summary "
          f"(n_strata={len(summary)})", flush=True)


def _record(stratum, value, sub):
    if len(sub) < 2:
        return {"stratum": stratum, "value": value, "n_pairs": len(sub),
                "pearson_r": np.nan, "pval": np.nan}
    r, p = stats.pearsonr(sub["coaccess_ctrl"], sub["coaccess_trt"])
    return {"stratum": stratum, "value": value, "n_pairs": int(len(sub)),
            "pearson_r": float(r), "pval": float(p)}


if __name__ == "__main__":
    main()
