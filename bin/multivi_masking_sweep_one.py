#!/usr/bin/env python
"""
MultiVI Masking Sweep — single (fraction, seed) fit.

Runs one iteration of the artificial-unpairing benchmark, then writes three
small files to --output_dir:
  fit_frac{F}_seed{S}_rna.csv
  fit_frac{F}_seed{S}_atac.csv
  fit_frac{F}_seed{S}_integration.json

A separate aggregator (`multivi_masking_sweep_aggregate.py`) merges these into
the final `masking_sweep_results.csv` + `masking_sweep_summary.json` + plots.

Process isolation is the point: one fit per python invocation so the scvi-tools
MultiVI host-RAM leak cannot accumulate across fits.

Evaluation reference
--------------------
The smoothed target is built ONCE, from the ORIGINAL unmasked MuData, using two
modality-specific graphs (PCA-30 on expression, LSA-30 on accessibility) that
never touch the MultiVI latent -- see `masking_reference.py`. It is therefore
invariant to this fit's `--fraction`, `--seed` and trained model. The previous
implementation rebuilt the target from the fitted latent and from the masked
object at every masking level.

Only the rows that are actually scored are imputed (`indices=`), and the
ordering of those rows is verified against the full latent before any metric is
computed: a silent misalignment here would produce plausible, wrong numbers,
which is worse than a crash.
"""

import argparse
import json
import os
import resource
import sys
import time
import warnings

# Pin the thread pools BEFORE numpy/torch import, or the BLAS backends latch
# onto the machine's physical core count and ignore the cgroup. Oversubscribing
# a small allocation has been measured at a 41x slowdown elsewhere in this
# benchmark, and on a shared GPU node it also starves every other tenant.
_SLURM_CPUS = os.environ.get("SLURM_CPUS_PER_TASK") or os.environ.get("FORGE_THREADS")
if _SLURM_CPUS:
    for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
               "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
        os.environ.setdefault(_v, _SLURM_CPUS)

import muon as mu
import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from masking_reference import build_fixed_smoothed_reference
from multivi_masking_sweep import (
    artificially_unpair,
    compute_imputation_metrics,
    compute_lisi,
    compute_pooled_metrics,
    compute_smoothed_metrics,
    evaluable_summary,
    resolve_cell_type_key,
    select_hvg_indices,
)
from scvi.model import MULTIVI
from sklearn.metrics import silhouette_score

warnings.filterwarnings("ignore", category=FutureWarning)
warnings.filterwarnings("ignore", category=UserWarning)


def parse_args():
    p = argparse.ArgumentParser(description="MultiVI masking sweep — single fit")
    p.add_argument("--mudata", required=True, help="Pre-MultiVI integrated MuData (.h5mu)")
    p.add_argument("--output_dir", default=".", help="Output directory")
    p.add_argument("--fraction", type=float, required=True, help="Unpairing fraction for this fit")
    p.add_argument("--seed", type=int, required=True, help="Random seed for this fit")
    p.add_argument("--n_epochs", type=int, default=200, help="Training epochs")
    p.add_argument("--batch_key", default="sample_id")
    p.add_argument("--cell_type_key", default="celltypist_prediction")
    p.add_argument("--n_latent", type=int, default=20)
    p.add_argument("--modality_weights", default="equal")
    p.add_argument("--modality_penalty", default="Jeffreys")
    p.add_argument("--reference_k", type=int, default=50,
                   help="k for the fixed smoothed reference (MultiVI used 50)")
    p.add_argument("--reference_n_comps", type=int, default=30,
                   help="PCA/LSA components for the reference graphs (MultiVI used 30)")
    p.add_argument("--pooled_max_entries", type=int, default=20_000_000,
                   help="Entry cap for the pooled statistic; above this it is subsampled")
    p.add_argument("--rna_hvg_subset", type=int, default=3000,
                   help="Additionally score expression restricted to the top-N HVGs "
                        "of the ORIGINAL data, for the feature-set-matched "
                        "comparison to published MultiVI values. 0 disables.")
    return p.parse_args()


def fit_tag(frac, seed):
    return f"frac{frac}_seed{seed}"


def rss_gb():
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e6


def stage(msg):
    print(f"  [{time.strftime('%H:%M:%S')}  peak {rss_gb():6.1f} GB] {msg}", flush=True)


def main():
    args = parse_args()
    os.makedirs(args.output_dir, exist_ok=True)

    frac = args.fraction
    seed = args.seed
    tag = fit_tag(frac, seed)

    if _SLURM_CPUS:
        try:
            import torch
            torch.set_num_threads(int(_SLURM_CPUS))
        except Exception:
            pass
        print(f"Thread pools pinned to {_SLURM_CPUS} (SLURM_CPUS_PER_TASK/FORGE_THREADS)")

    print(f"Loading MuData from {args.mudata}...")
    mdata_orig = mu.read_h5mu(args.mudata)
    print(f"  Cells: {mdata_orig.n_obs}")
    print(f"  RNA features: {mdata_orig.mod['rna'].n_vars}")
    print(f"  ATAC features: {mdata_orig.mod['atac'].n_vars}")

    print(f"\n{'='*60}\n  Fraction: {frac}, Seed: {seed}\n{'='*60}")

    # ------------------------------------------------------------------
    # The evaluation reference, built BEFORE any masking, from the original
    # measurements. Independent of frac, seed and the model.
    # ------------------------------------------------------------------
    stage("Building fixed smoothed reference (pre-masking, model-independent)")
    reference = build_fixed_smoothed_reference(
        mdata_orig, k=args.reference_k, n_comps=args.reference_n_comps
    )
    stage(f"Reference ready: {reference.provenance()}")

    # Feature-set-matched comparison: computed once, from the ORIGINAL unmasked
    # data, so the gene set is invariant to masking fraction and seed.
    hvg_idx = None
    if args.rna_hvg_subset:
        stage(f"Selecting top-{args.rna_hvg_subset} HVGs from the original data")
        hvg_idx = select_hvg_indices(mdata_orig, args.rna_hvg_subset)

    stage("Artificially unpairing cells...")
    new_mdata, held_out_rna, held_out_atac, _ = artificially_unpair(mdata_orig, frac, seed)
    n_paired = (np.array(new_mdata.obs["modality"]) == "paired").sum()
    n_rna_only = (np.array(new_mdata.obs["modality"]) == "expression").sum()
    n_atac_only = (np.array(new_mdata.obs["modality"]) == "accessibility").sum()
    stage(f"Paired: {n_paired}, RNA-only: {n_rna_only}, ATAC-only: {n_atac_only}")

    stage("Setting up MultiVI...")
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

    stage(f"Training MultiVI for {args.n_epochs} epochs...")
    mvi.train(max_epochs=args.n_epochs, adversarial_mixing=True)

    stage("Computing latent representation...")
    Z = mvi.get_latent_representation(modality="joint")
    new_mdata.obsm["X_MultiVI"] = Z

    modality_col = np.array(new_mdata.obs["modality"])
    atac_only_mask = modality_col == "accessibility"
    rna_only_mask = modality_col == "expression"
    atac_only_idx = np.where(atac_only_mask)[0]
    rna_only_idx = np.where(rna_only_mask)[0]
    atac_only_bcs = new_mdata.obs_names[atac_only_mask]
    rna_only_bcs = new_mdata.obs_names[rna_only_mask]

    # Ordering guard. `indices=` is used below so that only the scored rows are
    # imputed; if scvi ever returned those rows in a different order, every
    # metric would be computed on mismatched pairs and would still look
    # plausible. The latent is cheap, so verify the contract on it first.
    for name, idx in (("atac_only", atac_only_idx), ("rna_only", rna_only_idx)):
        if idx.size == 0:
            continue
        z_sub = mvi.get_latent_representation(modality="joint", indices=idx)
        if not np.allclose(Z[idx], z_sub, atol=1e-4):
            raise AssertionError(
                f"scvi returned {name} rows in an unexpected order for "
                f"`indices=`. Refusing to score: metrics computed on "
                f"mismatched rows look plausible and are wrong."
            )
    stage("Row-order contract for `indices=` verified on the latent")

    # ------------------------------------------------------------------
    # RNA imputation, scored on ATAC-only cells
    # ------------------------------------------------------------------
    stage(f"Imputing expression for {atac_only_idx.size} ATAC-only cells...")
    rna_imp = mvi.get_normalized_expression(indices=atac_only_idx, return_numpy=True)
    rna_imp = np.asarray(rna_imp, dtype=np.float32)
    assert rna_imp.shape[0] == atac_only_idx.size, (
        f"expression block has {rna_imp.shape[0]} rows, expected {atac_only_idx.size}"
    )

    orig_bcs = [bc.replace("_atac_only", "") for bc in atac_only_bcs]
    rna_gt = np.asarray([held_out_rna[bc] for bc in orig_bcs], dtype=np.float32)

    # Resolved ONCE, loudly. See resolve_cell_type_key: the configs pass
    # `celltypist_prediction` while BUILD_MUDATA writes `cell_type`, and the old
    # lookup list contained neither fallback -- so this silently yielded None,
    # a nan silhouette, and an empty Figure S6B panel.
    ct_key = resolve_cell_type_key(new_mdata, args.cell_type_key)
    cell_types = new_mdata.obs[ct_key].values[atac_only_mask] if ct_key else None

    stage("Scoring RNA against raw measured values...")
    rna_metrics = compute_imputation_metrics(rna_imp, rna_gt, "rna", atac_only_bcs.values, cell_types)
    rna_metrics["fraction"] = frac
    rna_metrics["seed"] = seed

    stage("Scoring RNA against the fixed smoothed reference...")
    rna_ref = reference.rna_rows(orig_bcs)
    rna_smoothed_metrics = compute_smoothed_metrics(rna_imp, rna_ref, "rna", atac_only_bcs.values)
    rna_pooled = compute_pooled_metrics(
        rna_imp, rna_gt, "rna", max_entries=args.pooled_max_entries, seed=0
    )

    # Feature-set-matched variants. Reported ALONGSIDE the all-genes numbers,
    # never instead of them -- which set the published value used is not
    # recorded in our notes, so both must be visible.
    rna_pooled_hvg = None
    if hvg_idx is not None:
        stage(f"Scoring RNA restricted to {hvg_idx.size} HVGs (matched feature set)")
        hvg_raw = compute_imputation_metrics(
            rna_imp[:, hvg_idx], rna_gt[:, hvg_idx], "rna", atac_only_bcs.values)
        rna_metrics["spearman_r_hvg"] = hvg_raw["spearman_r"].values
        hvg_sm = compute_smoothed_metrics(
            rna_imp[:, hvg_idx], rna_ref[:, hvg_idx], "rna", atac_only_bcs.values)
        rna_metrics["spearman_r_smoothed_hvg"] = hvg_sm["spearman_r_smoothed"].values
        rna_pooled_hvg = compute_pooled_metrics(
            rna_imp[:, hvg_idx], rna_gt[:, hvg_idx], "rna",
            max_entries=args.pooled_max_entries, seed=0)

    del rna_ref

    # ------------------------------------------------------------------
    # ATAC imputation, scored on RNA-only cells
    # ------------------------------------------------------------------
    stage(f"Imputing accessibility for {rna_only_idx.size} RNA-only cells...")
    acc_imp = mvi.get_normalized_accessibility(indices=rna_only_idx, return_numpy=True)
    acc_imp = np.asarray(acc_imp, dtype=np.float32)
    assert acc_imp.shape[0] == rna_only_idx.size, (
        f"accessibility block has {acc_imp.shape[0]} rows, expected {rna_only_idx.size}"
    )

    orig_bcs_atac = [bc.replace("_rna_only", "") for bc in rna_only_bcs]
    atac_gt = np.asarray([held_out_atac[bc] for bc in orig_bcs_atac], dtype=np.float32)

    cell_types_atac = new_mdata.obs[ct_key].values[rna_only_mask] if ct_key else None

    stage("Scoring ATAC against raw measured values (with prevalence baseline)...")
    atac_metrics = compute_imputation_metrics(acc_imp, atac_gt, "atac", rna_only_bcs.values, cell_types_atac)
    atac_metrics["fraction"] = frac
    atac_metrics["seed"] = seed

    stage("Scoring ATAC against the fixed smoothed reference...")
    atac_ref = reference.atac_rows(orig_bcs_atac)
    atac_smoothed_metrics = compute_smoothed_metrics(acc_imp, atac_ref, "atac", rna_only_bcs.values)
    atac_pooled = compute_pooled_metrics(
        acc_imp, atac_gt, "atac", max_entries=args.pooled_max_entries, seed=0
    )
    del atac_ref

    smoothed_cols = ["barcode", "spearman_r_smoothed", "spearman_r_smoothed_undefined_reason"]
    rna_metrics = rna_metrics.merge(rna_smoothed_metrics[smoothed_cols], on="barcode", how="left")
    atac_metrics = atac_metrics.merge(atac_smoothed_metrics[smoothed_cols], on="barcode", how="left")

    # ------------------------------------------------------------------
    # Integration quality — measured in the latent, which is correct: mixing
    # is supposed to be assessed in the integrated space. Unchanged.
    # ------------------------------------------------------------------
    stage("Computing integration quality metrics...")
    lisi_scores = compute_lisi(Z, modality_col)

    sil = np.nan
    ct_all = new_mdata.obs[ct_key].values if ct_key else None
    if ct_all is not None:
        valid = ~pd.isna(ct_all)
        if valid.sum() > 100:
            sil = silhouette_score(Z[valid], ct_all[valid])

    integration = {
        "fraction": float(frac),
        "seed": int(seed),
        "lisi_mean": float(np.mean(lisi_scores)),
        "lisi_median": float(np.median(lisi_scores)),
        "silhouette": float(sil),
        "n_paired": int(n_paired),
        "n_rna_only": int(n_rna_only),
        "n_atac_only": int(n_atac_only),
        # Denominators, per metric, so no score is ever reported without one.
        "evaluable": [
            evaluable_summary(rna_metrics, "rna", ["spearman_r", "spearman_r_smoothed"]),
            evaluable_summary(atac_metrics, "atac", ["auprc", "spearman_r_smoothed"]),
        ],
        # Pooled statistics -- the only form comparable to published MultiVI values.
        "pooled": {"rna": rna_pooled, "atac": atac_pooled},
        "feature_set_matched": {
            "n_hvg": int(hvg_idx.size) if hvg_idx is not None else None,
            "hvg_requested": int(args.rna_hvg_subset),
            "rna_pooled_hvg": rna_pooled_hvg,
            "note": "all-genes numbers above; these restrict expression to the "
                    "top-N HVGs of the original data. Which feature set the "
                    "published MultiVI expression correlation used is NOT "
                    "recorded in our notes -- confirm before quoting either as "
                    "the matched comparison.",
        },
        "reference_provenance": reference.provenance(),
        "peak_rss_gb": round(rss_gb(), 1),
    }

    print(f"\n  --- fit {tag} ---")
    print(f"  RNA  Spearman r         median: {rna_metrics['spearman_r'].median():.3f}  "
          f"(evaluable {integration['evaluable'][0]['spearman_r_frac_evaluable']:.3f})")
    print(f"  RNA  Spearman smoothed  median: {rna_metrics['spearman_r_smoothed'].median():.3f}  "
          f"(evaluable {integration['evaluable'][0]['spearman_r_smoothed_frac_evaluable']:.3f})")
    print(f"  RNA  pooled Spearman r        : {rna_pooled.get('pooled_spearman_r')}")
    print(f"  ATAC AUPRC              median: {atac_metrics['auprc'].median():.3f}  "
          f"(evaluable {integration['evaluable'][1]['auprc_frac_evaluable']:.3f})")
    print(f"  ATAC prevalence         median: {atac_metrics['atac_prevalence'].median():.4f}  "
          f"<- random-ranker AUPRC")
    print(f"  ATAC AUPRC lift         median: {atac_metrics['auprc_lift'].median():.1f}x")
    print(f"  ATAC Spearman smoothed  median: {atac_metrics['spearman_r_smoothed'].median():.3f}  "
          f"(evaluable {integration['evaluable'][1]['spearman_r_smoothed_frac_evaluable']:.3f})")
    print(f"  ATAC pooled AUPRC             : {atac_pooled.get('pooled_auprc')} "
          f"(prevalence {atac_pooled.get('pooled_atac_prevalence')})")

    rna_path = os.path.join(args.output_dir, f"fit_{tag}_rna.csv")
    atac_path = os.path.join(args.output_dir, f"fit_{tag}_atac.csv")
    int_path = os.path.join(args.output_dir, f"fit_{tag}_integration.json")

    rna_metrics.to_csv(rna_path, index=False)
    atac_metrics.to_csv(atac_path, index=False)
    with open(int_path, "w") as f:
        json.dump(integration, f, indent=2)

    stage(f"Fit {tag} complete. Outputs in {args.output_dir}/")


if __name__ == "__main__":
    main()
