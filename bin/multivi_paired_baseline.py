#!/usr/bin/env python
"""
Fully paired baseline for the MultiVI masking sweep — the x = 0 point.

Reviewer comment #5 asks for "a fully paired baseline". At 0% unpairing no cell
is held out, so the baseline has to be DEFINED, not merely run. Two distinct
quantities are available from one fully-paired model, and this script reports
both because they bracket the answer from opposite sides:

  (b) HELD-OUT-AT-EVALUATION  -> written as `fraction = 0.0`, the curve anchor.
      Train on the fully paired data, then score cells through the same twinned
      object the sweep builds (absent modality zero-filled). The evaluation
      protocol is identical to the 25/50/75% points; only the training
      manipulation is set to zero. That makes it the true limit of the curve,
      because the sweep's x-axis is a TRAINING-time manipulation.

  (a) SELF-RECONSTRUCTION CEILING -> written to the integration JSON only,
      never as an x-axis point. Score each cell against its own measured values
      with BOTH modalities visible to the model. This is not reconstruction of
      a withheld modality at all, so it is not a point on the masking curve; it
      is the ceiling the curve is measured against. Reported as a horizontal
      reference line, labelled "not held out".

Both come from ONE trained model. (a) is a second decode pass over the same
fit, so its marginal cost is negligible.

A CAVEAT THAT MUST TRAVEL WITH (b)
----------------------------------
MultiVI encodes an absent modality as an all-zero row plus a modality
indicator. A model trained on 25/50/75% unpaired data has SEEN such rows and
learned that convention. A fully-paired-trained model has not: fed an all-zero
accessibility row it cannot distinguish "absent" from "measured and entirely
closed". So (b) is a LOWER bound on fully-paired capability -- part of any gap
at x = 0 is convention mismatch, not the absence of train-time unpairing.

Together: (b) brackets from below, (a) from above. Quote the pair, never (b)
alone as "the paired performance".

`fully_paired=False` is kept on the constructor deliberately (it is scvi's
default and the sweep's setting). It is NOT inferred from the data: passing
True would collapse the modality-specific encoders and make
`get_latent_representation(modality=...)` raise, so the paired baseline would
become unmeasurable. Keeping it False means z_expr / z_acc exist even though
training saw no unpaired cell, which is exactly the quantity (b) probes.
"""

import argparse
import json
import os
import resource
import sys
import time
import warnings

# Pin thread pools before numpy/torch import -- see multivi_masking_sweep_one.py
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
    compute_pooled_metrics,
    compute_smoothed_metrics,
    evaluable_summary,
    resolve_cell_type_key,
    select_hvg_indices,
)
from scvi.model import MULTIVI

warnings.filterwarnings("ignore", category=FutureWarning)
warnings.filterwarnings("ignore", category=UserWarning)


def parse_args():
    p = argparse.ArgumentParser(description="MultiVI fully paired baseline (x=0)")
    p.add_argument("--mudata", required=True)
    p.add_argument("--output_dir", default=".")
    p.add_argument("--eval_subset_fraction", type=float, default=0.75,
                   help="Which cells to score: the subset that this (fraction, seed) "
                        "would have unpaired. Matching the masked condition's cell SET "
                        "keeps the x=0 and x=F points compositionally comparable -- "
                        "they then differ only in the training manipulation.")
    p.add_argument("--seed", type=int, required=True)
    p.add_argument("--n_epochs", type=int, default=200)
    p.add_argument("--batch_key", default="sample_id")
    p.add_argument("--cell_type_key", default="celltypist_prediction")
    p.add_argument("--n_latent", type=int, default=20)
    p.add_argument("--modality_weights", default="equal")
    p.add_argument("--modality_penalty", default="Jeffreys")
    p.add_argument("--reference_k", type=int, default=50)
    p.add_argument("--reference_n_comps", type=int, default=30)
    p.add_argument("--pooled_max_entries", type=int, default=20_000_000)
    p.add_argument("--rna_hvg_subset", type=int, default=3000,
                   help="Additionally score expression restricted to the top-N HVGs "
                        "of the ORIGINAL data, so the x=0 anchor exists on the same "
                        "feature set as the x>0 points. 0 disables.")
    p.add_argument("--skip_ceiling", action="store_true",
                   help="Skip the (a) self-reconstruction ceiling")
    return p.parse_args()


def rss_gb():
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e6


def stage(msg):
    print(f"  [{time.strftime('%H:%M:%S')}  peak {rss_gb():6.1f} GB] {msg}", flush=True)


def setup(mdata, batch_col):
    if batch_col not in mdata.mod["rna"].obs.columns:
        mdata.mod["rna"].obs[batch_col] = "batch0"
    MULTIVI.setup_mudata(
        mdata,
        rna_layer=None, atac_layer=None, protein_layer=None,
        batch_key=batch_col,
        modalities={"rna_layer": "rna", "atac_layer": "atac",
                    "protein_layer": None, "batch_key": "rna"},
    )


def main():
    args = parse_args()
    os.makedirs(args.output_dir, exist_ok=True)
    seed = args.seed
    tag = f"frac0.0_seed{seed}"

    if _SLURM_CPUS:
        try:
            import torch
            torch.set_num_threads(int(_SLURM_CPUS))
        except Exception:
            pass

    print(f"Loading MuData from {args.mudata}...")
    mdata_orig = mu.read_h5mu(args.mudata)
    print(f"  Cells: {mdata_orig.n_obs}  RNA: {mdata_orig.mod['rna'].n_vars}  "
          f"ATAC: {mdata_orig.mod['atac'].n_vars}")

    print(f"\n{'='*60}\n  FULLY PAIRED BASELINE (x=0), seed {seed}\n{'='*60}")

    stage("Building fixed smoothed reference (pre-masking, model-independent)")
    reference = build_fixed_smoothed_reference(
        mdata_orig, k=args.reference_k, n_comps=args.reference_n_comps
    )

    hvg_idx = None
    if args.rna_hvg_subset:
        stage(f"Selecting top-{args.rna_hvg_subset} HVGs from the original data")
        hvg_idx = select_hvg_indices(mdata_orig, args.rna_hvg_subset)

    # ------------------------------------------------------------------
    # Train on the FULLY PAIRED data -- no unpairing at all.
    # ------------------------------------------------------------------
    train_mdata = mdata_orig.copy()
    setup(train_mdata, args.batch_key)

    mvi = MULTIVI(
        train_mdata,
        modality_weights=args.modality_weights,
        modality_penalty=args.modality_penalty,
        n_latent=args.n_latent,
        region_factors=True,
        gene_likelihood="zinb",
        dispersion="gene",
        use_batch_norm="none",
        use_layer_norm="both",
        latent_distribution="normal",
        # Left at scvi's default False on purpose -- see module docstring.
        fully_paired=False,
    )
    assert mvi.fully_paired is False, (
        "fully_paired must stay False or the modality-specific encoders "
        "collapse and the paired baseline becomes unmeasurable"
    )

    stage(f"Training MultiVI on {train_mdata.n_obs} FULLY PAIRED cells "
          f"for {args.n_epochs} epochs...")
    mvi.train(max_epochs=args.n_epochs, adversarial_mixing=True)

    # Confirms the modality-specific heads really do exist on a paired-trained
    # model. If this raises, (b) is not computable and the architecture needs
    # revisiting rather than a number being reported.
    try:
        _ = mvi.get_latent_representation(modality="expression")
        modality_heads_available = True
    except RuntimeError as e:
        modality_heads_available = False
        print(f"  WARNING: modality-specific latent unavailable: {e}")
    stage(f"Modality-specific encoders available: {modality_heads_available}")

    # Resolved loudly -- the configs pass `celltypist_prediction` while
    # BUILD_MUDATA writes `cell_type`, and the old lookup contained neither
    # fallback, so cell types silently came back None.
    ct_key = resolve_cell_type_key(mdata_orig, args.cell_type_key)

    def pick_ct(mdata, mask):
        if ct_key and ct_key in mdata.obs.columns:
            return mdata.obs[ct_key].values[mask]
        return None

    results = {}

    # ------------------------------------------------------------------
    # (b) HELD-OUT-AT-EVALUATION -- the x = 0 curve anchor.
    # ------------------------------------------------------------------
    stage("Building twinned evaluation object (same protocol as the masked fits)")
    eval_mdata, held_out_rna, held_out_atac, _ = artificially_unpair(
        mdata_orig, args.eval_subset_fraction, seed
    )
    setup(eval_mdata, args.batch_key)

    modality_col = np.array(eval_mdata.obs["modality"])
    atac_only_mask = modality_col == "accessibility"
    rna_only_mask = modality_col == "expression"
    atac_only_idx = np.where(atac_only_mask)[0]
    rna_only_idx = np.where(rna_only_mask)[0]
    atac_only_bcs = eval_mdata.obs_names[atac_only_mask]
    rna_only_bcs = eval_mdata.obs_names[rna_only_mask]

    # The model was registered on the paired object; scoring a DIFFERENT object
    # relies on scvi transferring the registry. Verify on the cheap latent
    # before trusting any imputation from it.
    stage("Verifying scvi accepts the twinned object against the paired registry")
    z_eval = mvi.get_latent_representation(adata=eval_mdata, modality="joint")
    assert z_eval.shape[0] == eval_mdata.n_obs, (
        f"latent has {z_eval.shape[0]} rows for a {eval_mdata.n_obs}-cell twinned "
        f"object -- scvi did not accept it cleanly; do not report any score from this"
    )
    z_sub = mvi.get_latent_representation(adata=eval_mdata, modality="joint",
                                          indices=atac_only_idx)
    assert np.allclose(z_eval[atac_only_idx], z_sub, atol=1e-4), (
        "scvi returned twinned-object rows in an unexpected order for `indices=`"
    )
    stage("Registry transfer and row order verified")

    stage(f"(b) Imputing expression for {atac_only_idx.size} held-out ATAC-only cells")
    rna_imp = np.asarray(
        mvi.get_normalized_expression(adata=eval_mdata, indices=atac_only_idx,
                                      return_numpy=True), dtype=np.float32)
    orig_bcs = [bc.replace("_atac_only", "") for bc in atac_only_bcs]
    rna_gt = np.asarray([held_out_rna[bc] for bc in orig_bcs], dtype=np.float32)

    rna_metrics = compute_imputation_metrics(
        rna_imp, rna_gt, "rna", atac_only_bcs.values, pick_ct(eval_mdata, atac_only_mask))
    rna_metrics["fraction"] = 0.0
    rna_metrics["seed"] = seed
    rna_metrics["eval_subset_fraction"] = args.eval_subset_fraction
    rna_metrics["condition"] = "paired_trained_heldout_eval"

    rna_ref = reference.rna_rows(orig_bcs)
    rna_sm = compute_smoothed_metrics(rna_imp, rna_ref, "rna", atac_only_bcs.values)
    results["rna_pooled"] = compute_pooled_metrics(
        rna_imp, rna_gt, "rna", max_entries=args.pooled_max_entries, seed=0)

    results["rna_pooled_hvg"] = None
    if hvg_idx is not None:
        stage(f"(b) Scoring RNA restricted to {hvg_idx.size} HVGs (matched feature set)")
        hvg_raw = compute_imputation_metrics(
            rna_imp[:, hvg_idx], rna_gt[:, hvg_idx], "rna", atac_only_bcs.values)
        rna_metrics["spearman_r_hvg"] = hvg_raw["spearman_r"].values
        hvg_sm = compute_smoothed_metrics(
            rna_imp[:, hvg_idx], rna_ref[:, hvg_idx], "rna", atac_only_bcs.values)
        rna_metrics["spearman_r_smoothed_hvg"] = hvg_sm["spearman_r_smoothed"].values
        results["rna_pooled_hvg"] = compute_pooled_metrics(
            rna_imp[:, hvg_idx], rna_gt[:, hvg_idx], "rna",
            max_entries=args.pooled_max_entries, seed=0)

    del rna_ref

    stage(f"(b) Imputing accessibility for {rna_only_idx.size} held-out RNA-only cells")
    acc_imp = np.asarray(
        mvi.get_normalized_accessibility(adata=eval_mdata, indices=rna_only_idx,
                                         return_numpy=True), dtype=np.float32)
    orig_bcs_atac = [bc.replace("_rna_only", "") for bc in rna_only_bcs]
    atac_gt = np.asarray([held_out_atac[bc] for bc in orig_bcs_atac], dtype=np.float32)

    atac_metrics = compute_imputation_metrics(
        acc_imp, atac_gt, "atac", rna_only_bcs.values, pick_ct(eval_mdata, rna_only_mask))
    atac_metrics["fraction"] = 0.0
    atac_metrics["seed"] = seed
    atac_metrics["eval_subset_fraction"] = args.eval_subset_fraction
    atac_metrics["condition"] = "paired_trained_heldout_eval"

    atac_ref = reference.atac_rows(orig_bcs_atac)
    atac_sm = compute_smoothed_metrics(acc_imp, atac_ref, "atac", rna_only_bcs.values)
    results["atac_pooled"] = compute_pooled_metrics(
        acc_imp, atac_gt, "atac", max_entries=args.pooled_max_entries, seed=0)
    del atac_ref, acc_imp, rna_imp

    sm_cols = ["barcode", "spearman_r_smoothed", "spearman_r_smoothed_undefined_reason"]
    rna_metrics = rna_metrics.merge(rna_sm[sm_cols], on="barcode", how="left")
    atac_metrics = atac_metrics.merge(atac_sm[sm_cols], on="barcode", how="left")

    # ------------------------------------------------------------------
    # (a) SELF-RECONSTRUCTION CEILING -- same model, both modalities visible.
    # Not an x-axis point; the ceiling the curve is measured against.
    # ------------------------------------------------------------------
    ceiling = None
    if not args.skip_ceiling:
        stage("(a) Self-reconstruction ceiling on the PAIRED object "
              "(both modalities visible -- NOT held out)")
        # Score the SAME original cells each (b) metric scored, so ceiling and
        # curve are drawn from one population per modality. These are two
        # DIFFERENT subsets: (b) scores RNA on the atac-only twins and ATAC on
        # the rna-only twins, so the ceiling must follow that split rather than
        # use one subset for both.
        def _dense_rows(X, pos):
            rows = X[pos]
            return np.asarray(rows.todense() if hasattr(rows, "todense") else rows,
                              dtype=np.float32)

        pos_rna = np.array([reference._pos[bc] for bc in orig_bcs], dtype=np.int64)
        pos_atac = np.array([reference._pos[bc] for bc in orig_bcs_atac], dtype=np.int64)

        rna_self = np.asarray(
            mvi.get_normalized_expression(adata=train_mdata, indices=pos_rna,
                                          return_numpy=True), dtype=np.float32)
        rna_ceiling = compute_imputation_metrics(
            rna_self, _dense_rows(mdata_orig.mod["rna"].X, pos_rna),
            "rna", np.array(orig_bcs))
        del rna_self

        acc_self = np.asarray(
            mvi.get_normalized_accessibility(adata=train_mdata, indices=pos_atac,
                                             return_numpy=True), dtype=np.float32)
        atac_ceiling = compute_imputation_metrics(
            acc_self, _dense_rows(mdata_orig.mod["atac"].X, pos_atac),
            "atac", np.array(orig_bcs_atac))
        del acc_self

        ceiling = {
            "label": "self-reconstruction, both modalities visible (NOT held out)",
            "n_cells_rna": int(pos_rna.size),
            "n_cells_atac": int(pos_atac.size),
            "rna_spearman_r_median": float(rna_ceiling["spearman_r"].median()),
            "atac_auprc_median": float(atac_ceiling["auprc"].median()),
            "atac_prevalence_median": float(atac_ceiling["atac_prevalence"].median()),
        }

    # ------------------------------------------------------------------
    integration = {
        "fraction": 0.0,
        "seed": int(seed),
        "condition": "paired_trained_heldout_eval",
        "eval_subset_fraction": float(args.eval_subset_fraction),
        "n_train_cells_all_paired": int(train_mdata.n_obs),
        "n_rna_only_evaluated": int(rna_only_idx.size),
        "n_atac_only_evaluated": int(atac_only_idx.size),
        "modality_heads_available": bool(modality_heads_available),
        "evaluable": [
            evaluable_summary(rna_metrics, "rna", ["spearman_r", "spearman_r_smoothed"]),
            evaluable_summary(atac_metrics, "atac", ["auprc", "spearman_r_smoothed"]),
        ],
        "pooled": {"rna": results["rna_pooled"], "atac": results["atac_pooled"]},
        "feature_set_matched": {
            "n_hvg": int(hvg_idx.size) if hvg_idx is not None else None,
            "hvg_requested": int(args.rna_hvg_subset),
            "rna_pooled_hvg": results["rna_pooled_hvg"],
        },
        "self_reconstruction_ceiling": ceiling,
        "reference_provenance": reference.provenance(),
        "caveat": (
            "Lower bound on fully-paired capability: this model never saw a "
            "zero-filled absent modality during training, so it cannot "
            "distinguish 'absent' from 'measured and entirely closed'. Part of "
            "any gap at x=0 is zero-fill convention mismatch rather than the "
            "absence of train-time unpairing. Quote alongside the "
            "self-reconstruction ceiling, which bounds from above."
        ),
        "peak_rss_gb": round(rss_gb(), 1),
    }

    print(f"\n  --- fully paired baseline, seed {seed} ---")
    print(f"  (b) RNA  Spearman r     median: {rna_metrics['spearman_r'].median():.3f}")
    print(f"  (b) RNA  Spearman smooth median: {rna_metrics['spearman_r_smoothed'].median():.3f}")
    print(f"  (b) ATAC AUPRC          median: {atac_metrics['auprc'].median():.3f}  "
          f"(prevalence {atac_metrics['atac_prevalence'].median():.4f})")
    print(f"  (b) ATAC Spearman smooth median: {atac_metrics['spearman_r_smoothed'].median():.3f}")
    if ceiling:
        print(f"  (a) CEILING RNA Spearman median: {ceiling['rna_spearman_r_median']:.3f}")
        print(f"  (a) CEILING ATAC AUPRC  median: {ceiling['atac_auprc_median']:.3f}")

    rna_metrics.to_csv(os.path.join(args.output_dir, f"fit_{tag}_rna.csv"), index=False)
    atac_metrics.to_csv(os.path.join(args.output_dir, f"fit_{tag}_atac.csv"), index=False)
    with open(os.path.join(args.output_dir, f"fit_{tag}_integration.json"), "w") as f:
        json.dump(integration, f, indent=2)

    stage(f"Paired baseline {tag} complete. Outputs in {args.output_dir}/")


if __name__ == "__main__":
    main()
