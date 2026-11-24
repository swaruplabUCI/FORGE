#!/usr/bin/env python
"""
MultiVI Masking Sweep — Cell-level artificial unpairing benchmark.

Following Ashuach et al. (Nature Methods 2023): randomly unpair a fraction of
paired multiome cells, retrain MultiVI, then measure how well the model imputes
the held-out modality.  Sweeps over unpairing fractions {25%, 50%, 75%} with
multiple random seeds.

Metrics (matching the paper):
  RNA  — Spearman r (raw), Spearman r (smoothed via 50-NN)
  ATAC — AUPRC (raw), Spearman r (smoothed via 50-NN)
  Integration — LISI, ARI, silhouette
"""

import argparse
import json
import os
import warnings

import muon as mu
import numpy as np
import pandas as pd
import scanpy as sc
import scvi
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import seaborn as sns
from scipy.sparse import issparse
from scipy.stats import spearmanr
from sklearn.metrics import average_precision_score, silhouette_score
from sklearn.neighbors import NearestNeighbors
from scvi.model import MULTIVI

warnings.filterwarnings("ignore", category=FutureWarning)
warnings.filterwarnings("ignore", category=UserWarning)


def parse_args():
    p = argparse.ArgumentParser(description="MultiVI masking sweep benchmark")
    p.add_argument("--mudata", required=True, help="Pre-MultiVI integrated MuData (.h5mu)")
    p.add_argument("--output_dir", default="masking_sweep", help="Output directory")
    p.add_argument("--fractions", default="0.25,0.50,0.75", help="Comma-separated unpairing fractions")
    p.add_argument("--seeds", default="42,123,456", help="Comma-separated random seeds")
    p.add_argument("--n_epochs", type=int, default=200, help="Training epochs per run")
    p.add_argument("--batch_key", default="sample_id", help="Batch key in obs")
    p.add_argument("--cell_type_key", default="celltypist_prediction", help="Cell type key for stratification")
    p.add_argument("--n_latent", type=int, default=20, help="Latent space dimensionality")
    p.add_argument("--modality_weights", default="equal")
    p.add_argument("--modality_penalty", default="Jeffreys")
    return p.parse_args()


# ---------------------------------------------------------------------------
# Artificial unpairing
# ---------------------------------------------------------------------------

def artificially_unpair(mdata, fraction, seed):
    """
    Take a fully paired MuData and artificially unpair a fraction of cells.

    For each unpairing cell:
      - The cell appears twice: once as expression-only, once as accessibility-only.
      - The missing modality is zeroed out.

    Returns: (modified_mdata, held_out_rna, held_out_atac, unpaired_mask)
      held_out_rna:  dict {barcode: dense array} for RNA ground truth of ATAC-only cells
      held_out_atac: dict {barcode: dense array} for ATAC ground truth of RNA-only cells
    """
    import copy
    rng = np.random.RandomState(seed)

    n_cells = mdata.n_obs
    n_unpair = int(n_cells * fraction)
    unpair_idx = rng.choice(n_cells, n_unpair, replace=False)
    unpair_mask = np.zeros(n_cells, dtype=bool)
    unpair_mask[unpair_idx] = True

    barcodes = mdata.obs_names.values
    rna_X = mdata.mod["rna"].X.copy()
    atac_X = mdata.mod["atac"].X.copy()

    if issparse(rna_X):
        rna_X = rna_X.toarray()
    if issparse(atac_X):
        atac_X = atac_X.toarray()

    # Store ground truth for unpairing cells
    held_out_rna = {}
    held_out_atac = {}
    for idx in unpair_idx:
        bc = barcodes[idx]
        held_out_rna[bc] = rna_X[idx].copy()
        held_out_atac[bc] = atac_X[idx].copy()

    # Build the new dataset: paired cells + expression-only + accessibility-only
    # Paired cells (not unpairing)
    paired_idx = np.where(~unpair_mask)[0]

    # For unpairing cells, create two copies each
    # Expression-only copies: zero out ATAC
    rna_only_rna = rna_X[unpair_idx]
    rna_only_atac = np.zeros_like(atac_X[unpair_idx])

    # Accessibility-only copies: zero out RNA
    atac_only_rna = np.zeros_like(rna_X[unpair_idx])
    atac_only_atac = atac_X[unpair_idx]

    # Concatenate
    new_rna_X = np.vstack([rna_X[paired_idx], rna_only_rna, atac_only_rna])
    new_atac_X = np.vstack([atac_X[paired_idx], rna_only_atac, atac_only_atac])

    # Build new barcodes
    paired_bcs = barcodes[paired_idx]
    rna_only_bcs = np.array([f"{bc}_rna_only" for bc in barcodes[unpair_idx]])
    atac_only_bcs = np.array([f"{bc}_atac_only" for bc in barcodes[unpair_idx]])
    new_barcodes = np.concatenate([paired_bcs, rna_only_bcs, atac_only_bcs])

    # Build modality indicator
    modality = (
        ["paired"] * len(paired_idx)
        + ["expression"] * n_unpair
        + ["accessibility"] * n_unpair
    )

    # Propagate obs columns
    paired_obs = mdata.obs.iloc[paired_idx].copy()
    rna_only_obs = mdata.obs.iloc[unpair_idx].copy()
    atac_only_obs = mdata.obs.iloc[unpair_idx].copy()

    paired_obs.index = paired_bcs
    rna_only_obs.index = rna_only_bcs
    atac_only_obs.index = atac_only_bcs

    new_obs = pd.concat([paired_obs, rna_only_obs, atac_only_obs])
    new_obs["modality"] = modality

    # Build new AnnData objects for each modality
    import anndata as ad

    rna_adata = ad.AnnData(
        X=new_rna_X,
        obs=new_obs.copy(),
        var=mdata.mod["rna"].var.copy(),
    )
    rna_adata.obs_names = new_barcodes.copy()

    atac_adata = ad.AnnData(
        X=new_atac_X,
        obs=new_obs.copy(),
        var=mdata.mod["atac"].var.copy(),
    )
    atac_adata.obs_names = new_barcodes.copy()

    # Build MuData
    new_mdata = mu.MuData({"rna": rna_adata, "atac": atac_adata})
    new_mdata.obs["modality"] = modality

    # Propagate batch key to rna modality obs if needed
    if "sample_id" in mdata.mod["rna"].obs.columns:
        new_mdata.mod["rna"].obs["sample_id"] = new_obs["sample_id"].values if "sample_id" in new_obs.columns else "batch0"

    return new_mdata, held_out_rna, held_out_atac, unpair_mask


# ---------------------------------------------------------------------------
# Smoothed ground truth (50-NN average)
# ---------------------------------------------------------------------------

def compute_smoothed_ground_truth(*args, **kwargs):
    """
    REMOVED -- this built the evaluation target from the fitted MultiVI latent.

    The old implementation took `latent_key="X_MultiVI"`, built ONE shared
    neighbour graph from the model's own latent space, and was recomputed from
    the MASKED object at every masking level. The reference therefore moved
    with both the model and the masking level, so the metric measured the model
    against itself.

    Use `masking_reference.build_fixed_smoothed_reference(mdata_original)`,
    which builds two modality-specific graphs (PCA-30 on expression, LSA-30 on
    accessibility) once, from the original unmasked measurements, per Ashuach
    et al. 2023.

    This stub exists so that any surviving caller fails loudly instead of
    silently reproducing the defect.
    """
    raise NotImplementedError(
        "compute_smoothed_ground_truth() built the target from the MultiVI "
        "latent and from the masked object -- the circularity reviewer comment "
        "#5 was about. Call "
        "masking_reference.build_fixed_smoothed_reference(mdata_original) once "
        "before the sweep and index into it per masking level instead."
    )


# ---------------------------------------------------------------------------
# Metrics
# ---------------------------------------------------------------------------

#
# Reporting convention (stated here because the methods text has to match it):
#
#   expression    per-cell Spearman rho of imputed vs measured, ACROSS ALL
#                 GENES, aggregated as the median over cells.
#   accessibility per-cell AUPRC of imputed vs measured binarised at >0,
#                 aggregated as the median over cells, ALWAYS reported beside
#                 that cell's prevalence (the open fraction), which is the
#                 AUPRC a random ranker attains.
#   both          additionally a POOLED statistic over all (cell, feature)
#                 entries -- see `compute_pooled_metrics`. The pooled form is
#                 the only one comparable to the published MultiVI values,
#                 which are pooled across entries.
#
# Pearson is not used anywhere in this benchmark.
#
# Every metric is reported with its denominator: a cell whose metric is
# undefined stays in the table as NaN with a reason, and the evaluable fraction
# is reported alongside the score. At high masking the undefined cells are the
# hard ones, so dropping them silently raises the median for the wrong reason.
#

def compute_imputation_metrics(
    imputed, ground_truth, modality, cell_barcodes, cell_types=None
):
    """
    Per-cell imputation metrics against the RAW measured values.

    RNA  — Spearman rho across all genes.
    ATAC — AUPRC against ground truth binarised at >0, plus `atac_prevalence`
           (the per-cell open fraction = the random-ranker AUPRC) and
           `auprc_lift` (AUPRC / prevalence). The reviewer asked for AUPRC to
           carry a simple baseline; prevalence is that baseline, and without it
           an AUPRC is uninterpretable because it floats with how open a cell
           is.

    One row per cell, always — undefined metrics are NaN with a
    `*_undefined_reason`, never dropped.
    """
    records = []
    for i, bc in enumerate(cell_barcodes):
        gt = ground_truth[i]
        pred = imputed[i]

        rec = {"barcode": bc, "modality": modality}
        if cell_types is not None:
            rec["cell_type"] = cell_types[i]

        if modality == "rna":
            # Spearman correlation across genes
            if gt.std() <= 0:
                rec["spearman_r"] = np.nan
                rec["spearman_r_undefined_reason"] = "constant_ground_truth"
            elif pred.std() <= 0:
                rec["spearman_r"] = np.nan
                rec["spearman_r_undefined_reason"] = "constant_prediction"
            else:
                rec["spearman_r"] = spearmanr(gt, pred).correlation
                rec["spearman_r_undefined_reason"] = ""
        elif modality == "atac":
            # AUPRC: binarize ground truth at > 0
            gt_binary = (gt > 0).astype(np.int8)
            n_open = int(gt_binary.sum())
            n_feat = int(gt_binary.size)
            rec["n_open"] = n_open
            rec["n_regions"] = n_feat
            # Prevalence IS the random-ranker AUPRC for this cell.
            rec["atac_prevalence"] = n_open / n_feat if n_feat else np.nan
            if n_open == 0:
                rec["auprc"] = np.nan
                rec["auprc_undefined_reason"] = "no_open_regions"
            elif n_open == n_feat:
                rec["auprc"] = np.nan
                rec["auprc_undefined_reason"] = "all_regions_open"
            else:
                rec["auprc"] = average_precision_score(gt_binary, pred)
                rec["auprc_undefined_reason"] = ""
            if np.isfinite(rec.get("auprc", np.nan)) and rec["atac_prevalence"] > 0:
                rec["auprc_lift"] = rec["auprc"] / rec["atac_prevalence"]
            else:
                rec["auprc_lift"] = np.nan

        records.append(rec)

    return pd.DataFrame(records)


def compute_smoothed_metrics(imputed, smoothed_gt, modality, cell_barcodes):
    """
    Per-cell Spearman rho against the FIXED smoothed reference.

    `smoothed_gt` must come from
    `masking_reference.build_fixed_smoothed_reference`, i.e. modality-specific
    graphs built once from the original unmasked measurements. Passing a
    latent-derived or per-masking-level target reintroduces the circularity.
    """
    records = []
    for i, bc in enumerate(cell_barcodes):
        gt = smoothed_gt[i]
        pred = imputed[i]
        rec = {"barcode": bc, "modality": modality}
        if gt.std() <= 0:
            rec["spearman_r_smoothed"] = np.nan
            rec["spearman_r_smoothed_undefined_reason"] = "constant_reference"
        elif pred.std() <= 0:
            rec["spearman_r_smoothed"] = np.nan
            rec["spearman_r_smoothed_undefined_reason"] = "constant_prediction"
        else:
            rec["spearman_r_smoothed"] = spearmanr(gt, pred).correlation
            rec["spearman_r_smoothed_undefined_reason"] = ""
        records.append(rec)
    return pd.DataFrame(records)


def compute_pooled_metrics(imputed, ground_truth, modality, max_entries=20_000_000,
                           seed=0):
    """
    Pooled statistic over all (cell, feature) entries, matching the definition
    the MultiVI publication reports.

    The published values cannot be compared against a median of per-cell
    scores -- reviewer comment #5 is explicit about this -- so the caret
    comparison in Figure S6A needs this, not the per-cell median.

    Exact when the block has <= `max_entries` entries; otherwise computed on a
    uniform random subsample of that many entries, with `n_entries` and `seed`
    returned so the figure legend can state it. Pooled ATAC AUPRC over a
    600k-peak block is ~3e9 entries, which cannot be ranked exactly in memory.
    """
    n_entries = int(imputed.size)
    rng = np.random.RandomState(seed)
    exact = n_entries <= max_entries

    if exact:
        gt_flat = np.asarray(ground_truth).ravel()
        pred_flat = np.asarray(imputed).ravel()
    else:
        # Sample (row, col) coordinates directly, WITH replacement. Drawing
        # without replacement from a ~1e9-entry population would make numpy
        # materialise a permutation of the whole population (gigabytes, and
        # very slow); sampling with replacement is uniform over entries and the
        # duplicate rate at 2e7 draws from >=1e8 entries is negligible for a
        # rank correlation or an AUPRC.
        n_rows, n_cols = imputed.shape
        rows = rng.randint(0, n_rows, size=max_entries)
        cols = rng.randint(0, n_cols, size=max_entries)
        gt_flat = np.asarray(ground_truth)[rows, cols]
        pred_flat = np.asarray(imputed)[rows, cols]

    out = {
        "pooled_n_entries": int(gt_flat.size),
        "pooled_exact": bool(exact),
        "pooled_subsample_seed": None if exact else int(seed),
        "pooled_subsample_with_replacement": None if exact else True,
    }

    if modality == "rna":
        if gt_flat.std() > 0 and pred_flat.std() > 0:
            out["pooled_spearman_r"] = float(spearmanr(gt_flat, pred_flat).correlation)
        else:
            out["pooled_spearman_r"] = None
    elif modality == "atac":
        gt_binary = (gt_flat > 0).astype(np.int8)
        prevalence = float(gt_binary.mean())
        out["pooled_atac_prevalence"] = prevalence
        if 0 < gt_binary.sum() < gt_binary.size:
            auprc = float(average_precision_score(gt_binary, pred_flat))
            out["pooled_auprc"] = auprc
            out["pooled_auprc_lift"] = auprc / prevalence if prevalence > 0 else None
        else:
            out["pooled_auprc"] = None
            out["pooled_auprc_lift"] = None

    return out


def select_hvg_indices(mdata_original, n_top=3000):
    """
    Column indices of the top-`n_top` highly variable genes, computed ONCE from
    the ORIGINAL unmasked expression -- the same masking-invariance discipline
    as the evaluation reference.

    Why this exists. Matching the published MultiVI comparison needs the
    FEATURE SET matched, not only the statistic. Scoring a per-cell Spearman
    across all ~26k retained genes is not the same measurement as scoring it
    across a reduced set: most of those genes are zero in most cells, and that
    tied-zero mass in the ground truth drags the correlation down. An AUPRC is
    largely immune to the same dilution, because extra always-closed regions add
    true negatives that barely move average precision -- which is the likely
    reason our accessibility number reproduces the published value while our
    expression number sits well below it.

    The manuscript's own methods text claims "3,000 highly variable genes",
    which is where the default comes from. Reporting the all-genes and
    HVG-restricted numbers side by side makes the comparison auditable instead
    of resting on an unstated feature-set choice.
    """
    rna = mdata_original.mod["rna"]
    n_top = int(min(n_top, rna.n_vars))
    tmp = rna.copy()
    sc.pp.normalize_total(tmp, target_sum=1e4)
    sc.pp.log1p(tmp)
    sc.pp.highly_variable_genes(tmp, n_top_genes=n_top)
    idx = np.where(tmp.var["highly_variable"].values)[0]
    print(f"    HVG subset: {idx.size} genes of {rna.n_vars} "
          f"(requested top {n_top})")
    return idx


#: Fallbacks tried when `--cell_type_key` is absent from the object. `cell_type`
#: is what BUILD_MUDATA actually writes; the configs pass
#: `celltypist_prediction`, so the two disagree and the old lookup list did not
#: contain `cell_type` at all.
CELL_TYPE_FALLBACKS = ("cell_type", "celltypist_prediction", "atac_cell_type")


def resolve_cell_type_key(mdata, ct_key, required=False):
    """
    Find the cell-type column, LOUDLY.

    The previous inline lookup tried only
    [ct_key, f"rna:{ct_key}", "celltypist_prediction", "rna:celltypist_prediction"].
    With `--cell_type_key celltypist_prediction` (what the PBMC/kidney configs
    pass) against a MuData that stores the annotation as `cell_type` (what
    BUILD_MUDATA writes), NONE of those four match -- so cell types came back
    None, `silhouette` came back nan, and the per-cell-type panel (Figure S6B)
    was silently emitted empty. A missing annotation must announce itself rather
    than degrade into a nan.

    Returns the resolved column name, or None.
    """
    candidates = [ct_key, f"rna:{ct_key}"] if ct_key else []
    for fb in CELL_TYPE_FALLBACKS:
        candidates += [fb, f"rna:{fb}"]

    seen = set()
    for cand in candidates:
        if cand in seen or cand is None:
            continue
        seen.add(cand)
        if cand in mdata.obs.columns:
            if ct_key and cand != ct_key:
                print(f"  NOTE: --cell_type_key '{ct_key}' is absent; resolved "
                      f"the cell-type annotation to '{cand}' instead.")
            return cand

    available = [c for c in mdata.obs.columns if "type" in c.lower() or "cell" in c.lower()]
    msg = (f"cell-type annotation not found. Tried {sorted(seen)}. "
           f"Columns containing 'cell'/'type': {available}. "
           f"Per-cell-type breakdown (Figure S6B) and the silhouette score "
           f"will be absent.")
    if required:
        raise KeyError(msg)
    print(f"  WARNING: {msg}")
    return None


def evaluable_summary(df, modality, metrics):
    """
    Per-(modality, metric) denominators.

    `n_cells_total` is every cell eligible for the metric; `n_cells_evaluable`
    is those with a finite value. The metrics do not fail on the same cells, so
    each gets its own count. Any score reported without this alongside it is
    the defect reviewer comment #5 asked us to fix.
    """
    sub = df[df["modality"] == modality]
    out = {"modality": modality, "n_cells_total": int(len(sub))}
    for m in metrics:
        if m not in sub.columns:
            continue
        n_eval = int(sub[m].notna().sum())
        out[f"{m}_n_evaluable"] = n_eval
        out[f"{m}_frac_evaluable"] = (n_eval / len(sub)) if len(sub) else None
        reason_col = f"{m}_undefined_reason"
        if reason_col in sub.columns:
            reasons = (
                sub.loc[sub[m].isna(), reason_col]
                .replace("", np.nan)
                .dropna()
                .value_counts()
                .to_dict()
            )
            out[f"{m}_undefined_reasons"] = {k: int(v) for k, v in reasons.items()}
    return out


def compute_lisi(latent, labels, perplexity=30):
    """
    Compute the Local Inverse Simpson's Index for modality mixing.
    Simplified implementation using kNN.
    """
    from sklearn.neighbors import NearestNeighbors

    k = int(3 * perplexity)
    nn = NearestNeighbors(n_neighbors=k, metric="euclidean").fit(latent)
    _, indices = nn.kneighbors(latent)

    unique_labels = np.unique(labels)
    label_to_int = {l: i for i, l in enumerate(unique_labels)}
    int_labels = np.array([label_to_int[l] for l in labels])

    lisi_scores = []
    for i in range(len(latent)):
        neighbor_labels = int_labels[indices[i]]
        freqs = np.bincount(neighbor_labels, minlength=len(unique_labels)) / k
        simpson = np.sum(freqs**2)
        lisi_scores.append(1.0 / simpson if simpson > 0 else 1.0)

    return np.array(lisi_scores)


# ---------------------------------------------------------------------------
# Visualization
# ---------------------------------------------------------------------------

# Aggregation unit, stated once and used everywhere:
#
#   per-cell metric  ->  median over cells WITHIN a seed  ->  mean +/- SD
#   ACROSS SEEDS.
#
# The error bar is therefore the SD of the per-seed medians (n = number of
# seeds), i.e. seed-level uncertainty. It is NOT a confidence interval over
# cells. The previous implementation passed the raw per-cell values to
# seaborn with `ci=95`, which drew a bootstrap CI over cells pooled across
# seeds -- a band that shrinks with cell count and says nothing about run-to-run
# stability, while the figure legend claimed "the mean of three per-seed
# medians". Reviewer comment #5 asked for seed-level uncertainty and for the
# error bars to be defined; this is that definition.

EVALUABLE_FLOOR = 0.80  # below this a point is drawn hollow and must not be read as a score


def summarise_fits(all_results, integration_metrics=None):
    """
    Collapse per-cell rows into a tidy per-(modality, fraction, metric) table.

    One row per (modality, fraction, metric) with the per-seed medians, their
    mean and SD, the seed count, and the evaluable fraction -- so that no score
    can be plotted or quoted without its denominator and its spread.
    """
    metric_cols = {
        "rna": ["spearman_r", "spearman_r_smoothed",
                # Feature-set-matched variants, present only when
                # --rna_hvg_subset was used. Absent columns are skipped below.
                "spearman_r_hvg", "spearman_r_smoothed_hvg"],
        "atac": ["auprc", "spearman_r_smoothed", "atac_prevalence", "auprc_lift"],
    }

    rows = []
    for modality, metrics in metric_cols.items():
        mod_df = all_results[all_results["modality"] == modality]
        if not len(mod_df):
            continue
        for metric in metrics:
            if metric not in mod_df.columns:
                continue
            for fraction, frac_df in mod_df.groupby("fraction"):
                per_seed, per_seed_eval = {}, {}
                for seed, seed_df in frac_df.groupby("seed"):
                    vals = seed_df[metric]
                    n_total = len(seed_df)
                    n_eval = int(vals.notna().sum())
                    per_seed[int(seed)] = (
                        float(vals.median()) if n_eval else float("nan")
                    )
                    per_seed_eval[int(seed)] = (n_eval / n_total) if n_total else float("nan")

                medians = np.array([per_seed[s] for s in sorted(per_seed)], dtype=float)
                evals = np.array([per_seed_eval[s] for s in sorted(per_seed_eval)], dtype=float)
                finite = medians[np.isfinite(medians)]
                rows.append({
                    "modality": modality,
                    "fraction": float(fraction),
                    "metric": metric,
                    "n_seeds": int(len(medians)),
                    # float() not round() alone: round(np.float64) stays a
                    # np.float64 and pandas writes its repr into the CSV as
                    # "np.float64(0.174871)".
                    "per_seed_medians": [None if not np.isfinite(m) else float(round(m, 6))
                                         for m in medians],
                    "mean_of_seed_medians": float(finite.mean()) if finite.size else None,
                    # ddof=1: sample SD across seeds. Undefined for a single seed,
                    # which must then be reported as "n=1, no spread estimable"
                    # rather than as zero error.
                    "sd_of_seed_medians": (float(finite.std(ddof=1))
                                           if finite.size > 1 else None),
                    "mean_frac_evaluable": float(np.nanmean(evals)) if evals.size else None,
                    "min_frac_evaluable": float(np.nanmin(evals)) if evals.size else None,
                    "below_evaluable_floor": bool(
                        evals.size and np.nanmin(evals) < EVALUABLE_FLOOR
                    ),
                })

    return pd.DataFrame(rows)


def _plot_metric(ax, summary, modality, metric, color, label, published=None):
    """One score panel: mean of per-seed medians, SD error bars, hollow if sparse."""
    sub = summary[(summary["modality"] == modality) & (summary["metric"] == metric)]
    sub = sub.sort_values("fraction")
    if not len(sub):
        return
    x = sub["fraction"].to_numpy()
    y = sub["mean_of_seed_medians"].to_numpy(dtype=float)
    err = sub["sd_of_seed_medians"].to_numpy(dtype=float)
    hollow = sub["below_evaluable_floor"].to_numpy(dtype=bool)

    ax.errorbar(x, y, yerr=err, color=color, marker="none", ls="-",
                capsize=4, lw=1.5, label=label, zorder=2)
    # Solid where the metric is defined for >= EVALUABLE_FLOOR of masked cells,
    # hollow where it is not. A hollow point is not a score.
    for mask, face in ((~hollow, color), (hollow, "white")):
        if mask.any():
            ax.scatter(x[mask], y[mask], facecolors=face, edgecolors=color,
                       s=55, zorder=3, linewidths=1.5)

    if published is not None:
        ax.axhline(y=published, color="gray", ls="--", alpha=0.6, lw=1,
                   label=f"MultiVI published ({published})")


def extract_ceiling(integration_metrics):
    """
    Pull the self-reconstruction ceiling out of the paired-baseline fit(s).

    Averaged over seeds. Returned separately from the per-fraction summary
    because it is NOT a point on the masking curve: it scores cells with both
    modalities visible to the model, so it is the ceiling the curve is measured
    against, not a value of the curve at any x.
    """
    if not integration_metrics:
        return None
    vals = [m["self_reconstruction_ceiling"] for m in integration_metrics
            if m.get("self_reconstruction_ceiling")]
    if not vals:
        return None
    return {
        "n_seeds": len(vals),
        "rna_spearman_r": float(np.mean([v["rna_spearman_r_median"] for v in vals])),
        "atac_auprc": float(np.mean([v["atac_auprc_median"] for v in vals])),
    }


def plot_degradation_curves(all_results, output_dir, summary=None, ceiling=None):
    """
    The key masking-sweep figure.

    Four panels: the two raw-scale scores, the smoothed score, and -- new, and
    required -- the evaluable fraction that every other panel depends on.

    `ceiling` (from `extract_ceiling`) is drawn as a horizontal reference, never
    as an x-axis point.
    """
    if summary is None:
        summary = summarise_fits(all_results)

    fig, axes = plt.subplots(1, 4, figsize=(23, 5))

    # Panel 1: RNA Spearman (raw measured values)
    _plot_metric(axes[0], summary, "rna", "spearman_r", "steelblue", "RNA",
                 published=0.57)
    axes[0].set_title("Expression imputation vs measured\n(per-cell Spearman $\\rho$)")
    axes[0].set_ylabel("Spearman $\\rho$ (median over cells)")

    # Panel 2: ATAC AUPRC + its prevalence baseline. An AUPRC without the
    # prevalence it is competing against is uninterpretable.
    _plot_metric(axes[1], summary, "atac", "auprc", "coral", "AUPRC",
                 published=0.41)
    prev = summary[(summary["modality"] == "atac") &
                   (summary["metric"] == "atac_prevalence")].sort_values("fraction")
    if len(prev):
        axes[1].plot(prev["fraction"], prev["mean_of_seed_medians"],
                     color="dimgray", ls=":", marker="v", ms=5,
                     label="prevalence (random-ranker AUPRC)")
    axes[1].set_title("Accessibility imputation vs measured\n(per-cell AUPRC)")
    axes[1].set_ylabel("AUPRC (median over cells)")

    # Self-reconstruction ceiling: both modalities visible to the model, so NOT
    # a point on this curve. Drawn as a reference the curve is measured against.
    if ceiling:
        axes[0].axhline(y=ceiling["rna_spearman_r"], color="steelblue", ls="-.",
                        alpha=0.7, lw=1.2,
                        label="paired ceiling (not held out)")
        axes[1].axhline(y=ceiling["atac_auprc"], color="coral", ls="-.",
                        alpha=0.7, lw=1.2,
                        label="paired ceiling (not held out)")

    # Panel 3: smoothed reference, both modalities, common scale
    _plot_metric(axes[2], summary, "rna", "spearman_r_smoothed", "steelblue", "RNA")
    _plot_metric(axes[2], summary, "atac", "spearman_r_smoothed", "coral", "ATAC")
    axes[2].set_title("vs fixed smoothed reference\n(PCA-30 / LSA-30 graphs, "
                      "built pre-masking)")
    axes[2].set_ylabel("Spearman $\\rho$ (median over cells)")

    for ax in axes[:3]:
        ax.set_xlabel("Fraction of cells artificially unpaired")
        ax.set_ylim(0, 1)
        ax.legend(fontsize=8, loc="best")

    # Panel 4: the denominator behind every point above.
    for mod, color, metric, label in (
        ("rna", "steelblue", "spearman_r", "RNA Spearman (raw)"),
        ("rna", "navy", "spearman_r_smoothed", "RNA Spearman (smoothed)"),
        ("atac", "coral", "auprc", "ATAC AUPRC (raw)"),
        ("atac", "darkred", "spearman_r_smoothed", "ATAC Spearman (smoothed)"),
    ):
        sub = summary[(summary["modality"] == mod) &
                      (summary["metric"] == metric)].sort_values("fraction")
        if len(sub):
            axes[3].plot(sub["fraction"], 100 * sub["mean_frac_evaluable"],
                         marker="o", ms=5, color=color, label=label)
    axes[3].axhline(y=100 * EVALUABLE_FLOOR, color="gray", ls="--", alpha=0.6,
                    label=f"{100*EVALUABLE_FLOOR:.0f}% floor")
    axes[3].set_title("Evaluable fraction\n(cells with a defined metric)")
    axes[3].set_xlabel("Fraction of cells artificially unpaired")
    axes[3].set_ylabel("% of masked cells evaluable")
    axes[3].set_ylim(0, 102)
    axes[3].legend(fontsize=8, loc="best")

    fig.suptitle(
        "Points: mean of per-seed medians. Error bars: SD of per-seed medians "
        f"(seed-level, n seeds per point). Hollow: metric defined for "
        f"<{100*EVALUABLE_FLOOR:.0f}% of masked cells -- not a score. "
        "Smoothed reference built once from the original unmasked data on "
        "modality-specific graphs; the MultiVI latent is not used.",
        fontsize=8, y=1.02,
    )
    plt.tight_layout()
    plt.savefig(os.path.join(output_dir, "masking_degradation_curves.pdf"),
                dpi=150, bbox_inches="tight")
    plt.close()


def plot_celltype_breakdown(all_results, output_dir):
    """Per-cell-type metric breakdown at each fraction."""
    df = all_results.copy()

    for mod, metric in [("rna", "spearman_r"), ("atac", "auprc")]:
        mod_df = df[(df["modality"] == mod) & df["cell_type"].notna()].dropna(subset=[metric])
        if len(mod_df) == 0:
            continue

        fig, ax = plt.subplots(figsize=(12, 6))
        sns.boxplot(
            data=mod_df, x="cell_type", y=metric, hue="fraction",
            ax=ax, palette="viridis",
        )
        ax.set_title(f"{mod.upper()} Imputation by Cell Type")
        ax.set_xticklabels(ax.get_xticklabels(), rotation=45, ha="right")
        plt.tight_layout()
        plt.savefig(
            os.path.join(output_dir, f"masking_celltype_{mod}.pdf"), dpi=150
        )
        plt.close()


def plot_integration_quality(integration_metrics, output_dir):
    """
    Plot LISI and silhouette across fractions.

    Measured in the MultiVI latent, which is correct -- modality mixing is
    supposed to be assessed in the integrated space, and MultiVI assesses it the
    same way. Only the ground-truth smoothing was moved out of the latent.

    Paired-baseline fits are excluded: their training data contains no unpaired
    cells, so a modality-mixing score over the training latent has no
    unpaired population to mix and is not the same quantity as the x>0 points.
    Plotting it as an x=0 bar would invite exactly the apples-to-oranges
    reading we are correcting elsewhere.
    """
    df = pd.DataFrame(integration_metrics)
    if "lisi_mean" in df.columns:
        n_before = len(df)
        df = df[df["lisi_mean"].notna()]
        if len(df) < n_before:
            print(f"  (integration panel: excluded {n_before - len(df)} "
                  f"paired-baseline fit(s) -- no unpaired population to mix)")
    if not len(df):
        return

    fig, axes = plt.subplots(1, 2, figsize=(12, 5))

    sns.barplot(data=df, x="fraction", y="lisi_mean", hue="seed", ax=axes[0])
    axes[0].set_title("Modality LISI (higher = better mixing)")
    axes[0].set_ylabel("Mean LISI")

    sns.barplot(data=df, x="fraction", y="silhouette", hue="seed", ax=axes[1])
    axes[1].set_title("Cell Type Silhouette (higher = better separation)")
    axes[1].set_ylabel("Silhouette Score")

    plt.tight_layout()
    plt.savefig(os.path.join(output_dir, "masking_integration_quality.pdf"), dpi=150)
    plt.close()


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main():
    args = parse_args()
    os.makedirs(args.output_dir, exist_ok=True)

    fractions = [float(f) for f in args.fractions.split(",")]
    seeds = [int(s) for s in args.seeds.split(",")]

    print(f"Loading MuData from {args.mudata}...")
    mdata_orig = mu.read_h5mu(args.mudata)
    print(f"  Cells: {mdata_orig.n_obs}")
    print(f"  RNA features: {mdata_orig.mod['rna'].n_vars}")
    print(f"  ATAC features: {mdata_orig.mod['atac'].n_vars}")

    all_results = []
    integration_metrics = []

    for frac in fractions:
        for seed in seeds:
            print(f"\n{'='*60}")
            print(f"  Fraction: {frac}, Seed: {seed}")
            print(f"{'='*60}")

            # Step 1: Artificially unpair
            print("  Artificially unpairing cells...")
            new_mdata, held_out_rna, held_out_atac, _ = artificially_unpair(
                mdata_orig, frac, seed
            )
            n_paired = (np.array(new_mdata.obs["modality"]) == "paired").sum()
            n_rna_only = (np.array(new_mdata.obs["modality"]) == "expression").sum()
            n_atac_only = (np.array(new_mdata.obs["modality"]) == "accessibility").sum()
            print(f"  Paired: {n_paired}, RNA-only: {n_rna_only}, ATAC-only: {n_atac_only}")

            # Step 2: Register and train MultiVI
            print("  Setting up MultiVI...")
            batch_col = args.batch_key
            if batch_col not in new_mdata.mod["rna"].obs.columns:
                new_mdata.mod["rna"].obs[batch_col] = "batch0"

            MULTIVI.setup_mudata(
                new_mdata,
                rna_layer=None,
                atac_layer=None,
                protein_layer=None,
                batch_key=batch_col,
                modalities={
                    "rna_layer": "rna",
                    "atac_layer": "atac",
                    "protein_layer": None,
                    "batch_key": "rna",
                },
            )

            mvi = MULTIVI(
                new_mdata,
                modality_weights=args.modality_weights,
                modality_penalty=args.modality_penalty,
                n_latent=args.n_latent,
                region_factors=True,
                gene_likelihood="zinb",
                dispersion="gene",
                use_batch_norm="none",
                use_layer_norm="both",
                latent_distribution="normal",
            )

            print(f"  Training MultiVI for {args.n_epochs} epochs...")
            mvi.train(max_epochs=args.n_epochs, adversarial_mixing=True)

            # Step 3: Get latent representation and imputed values
            print("  Computing latent representation and imputations...")
            Z = mvi.get_latent_representation(modality="joint")
            new_mdata.obsm["X_MultiVI"] = Z

            expr_imputed = mvi.get_normalized_expression(return_numpy=True)
            acc_imputed = mvi.get_normalized_accessibility(return_numpy=True)

            # Step 4: Evaluate RNA imputation (ATAC-only cells -> imputed RNA)
            print("  Evaluating RNA imputation on ATAC-only cells...")
            atac_only_mask = np.array(new_mdata.obs["modality"]) == "accessibility"
            atac_only_bcs = new_mdata.obs_names[atac_only_mask]
            # Map back to original barcodes
            orig_bcs = [bc.replace("_atac_only", "") for bc in atac_only_bcs]

            rna_gt = np.array([held_out_rna[bc] for bc in orig_bcs])
            rna_imp = expr_imputed[atac_only_mask]

            # Cell types for stratification
            ct_key = args.cell_type_key
            cell_types = None
            for candidate in [ct_key, f"rna:{ct_key}", "celltypist_prediction", "rna:celltypist_prediction"]:
                if candidate in new_mdata.obs.columns:
                    cell_types = new_mdata.obs[candidate].values[atac_only_mask]
                    break

            rna_metrics = compute_imputation_metrics(
                rna_imp, rna_gt, "rna", atac_only_bcs.values, cell_types
            )
            rna_metrics["fraction"] = frac
            rna_metrics["seed"] = seed

            # Step 5: Evaluate ATAC imputation (RNA-only cells -> imputed ATAC)
            print("  Evaluating ATAC imputation on RNA-only cells...")
            rna_only_mask = np.array(new_mdata.obs["modality"]) == "expression"
            rna_only_bcs = new_mdata.obs_names[rna_only_mask]
            orig_bcs_atac = [bc.replace("_rna_only", "") for bc in rna_only_bcs]

            atac_gt = np.array([held_out_atac[bc] for bc in orig_bcs_atac])
            atac_imp = acc_imputed[rna_only_mask]

            cell_types_atac = None
            for candidate in [ct_key, f"rna:{ct_key}", "celltypist_prediction", "rna:celltypist_prediction"]:
                if candidate in new_mdata.obs.columns:
                    cell_types_atac = new_mdata.obs[candidate].values[rna_only_mask]
                    break

            atac_metrics = compute_imputation_metrics(
                atac_imp, atac_gt, "atac", rna_only_bcs.values, cell_types_atac
            )
            atac_metrics["fraction"] = frac
            atac_metrics["seed"] = seed

            # Step 6: Smoothed ground truth metrics
            print("  Computing smoothed ground truth (50-NN)...")
            smoothed_rna, smoothed_atac = compute_smoothed_ground_truth(
                new_mdata, latent_key="X_MultiVI", k=50
            )

            rna_smoothed_metrics = compute_smoothed_metrics(
                rna_imp, smoothed_rna[atac_only_mask], "rna", atac_only_bcs.values
            )
            atac_smoothed_metrics = compute_smoothed_metrics(
                atac_imp, smoothed_atac[rna_only_mask], "atac", rna_only_bcs.values
            )

            # Merge smoothed metrics
            rna_metrics = rna_metrics.merge(
                rna_smoothed_metrics[["barcode", "spearman_r_smoothed"]],
                on="barcode", how="left",
            )
            atac_metrics = atac_metrics.merge(
                atac_smoothed_metrics[["barcode", "spearman_r_smoothed"]],
                on="barcode", how="left",
            )

            all_results.append(rna_metrics)
            all_results.append(atac_metrics)

            # Step 7: Integration quality metrics
            print("  Computing integration quality metrics...")
            modality_labels = np.array(new_mdata.obs["modality"])
            lisi_scores = compute_lisi(Z, modality_labels)

            # Cell type silhouette (if available)
            sil = np.nan
            if cell_types is not None:
                ct_all = None
                for candidate in [ct_key, f"rna:{ct_key}", "celltypist_prediction", "rna:celltypist_prediction"]:
                    if candidate in new_mdata.obs.columns:
                        ct_all = new_mdata.obs[candidate].values
                        break
                if ct_all is not None:
                    valid = ~pd.isna(ct_all)
                    if valid.sum() > 100:
                        sil = silhouette_score(Z[valid], ct_all[valid])

            integration_metrics.append({
                "fraction": frac,
                "seed": seed,
                "lisi_mean": float(np.mean(lisi_scores)),
                "lisi_median": float(np.median(lisi_scores)),
                "silhouette": float(sil),
            })

            print(f"  RNA Spearman r (median): {rna_metrics['spearman_r'].median():.3f}")
            print(f"  ATAC AUPRC (median): {atac_metrics['auprc'].median():.3f}")
            if "spearman_r_smoothed" in rna_metrics.columns:
                print(f"  RNA Spearman r smoothed (median): {rna_metrics['spearman_r_smoothed'].median():.3f}")

    # Combine all results
    all_results_df = pd.concat(all_results, ignore_index=True)
    all_results_df.to_csv(
        os.path.join(args.output_dir, "masking_sweep_results.csv"), index=False
    )

    # Summary statistics
    summary = {"fractions": fractions, "seeds": seeds, "n_cells": int(mdata_orig.n_obs)}
    for frac in fractions:
        frac_df = all_results_df[all_results_df["fraction"] == frac]
        rna_df = frac_df[frac_df["modality"] == "rna"]
        atac_df = frac_df[frac_df["modality"] == "atac"]
        summary[f"frac_{frac}"] = {
            "rna_spearman_r_median": float(rna_df["spearman_r"].median()) if len(rna_df) > 0 else None,
            "rna_spearman_r_smoothed_median": float(rna_df["spearman_r_smoothed"].median()) if "spearman_r_smoothed" in rna_df.columns and len(rna_df) > 0 else None,
            "atac_auprc_median": float(atac_df["auprc"].median()) if len(atac_df) > 0 else None,
            "atac_spearman_r_smoothed_median": float(atac_df["spearman_r_smoothed"].median()) if "spearman_r_smoothed" in atac_df.columns and len(atac_df) > 0 else None,
        }
    summary["integration"] = integration_metrics

    with open(os.path.join(args.output_dir, "masking_sweep_summary.json"), "w") as f:
        json.dump(summary, f, indent=2)

    # Plots
    print("\nGenerating plots...")
    plot_degradation_curves(all_results_df, args.output_dir)
    if "cell_type" in all_results_df.columns:
        plot_celltype_breakdown(all_results_df, args.output_dir)
    plot_integration_quality(integration_metrics, args.output_dir)

    print(f"\nMasking sweep complete. Results in {args.output_dir}/")


if __name__ == "__main__":
    main()
