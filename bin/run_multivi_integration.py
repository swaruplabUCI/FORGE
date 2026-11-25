#!/usr/bin/env python

import argparse
import muon as mu
import numpy as np
import scvi
from h5ad_compat import sanitize_mudata
from scvi.model import MULTIVI


def parse_args():
    p = argparse.ArgumentParser(
        description="Run scvi-tools MultiVI integration on a MuData object",
    )
    p.add_argument("--mudata", required=True, help="Input MuData .h5mu file")
    p.add_argument("--out_model", required=True, help="Output directory for saved MultiVI model")
    p.add_argument("--out_mudata", required=True, help="Output MuData .h5mu with MultiVI annotations")
    p.add_argument("--n_epochs", type=int, default=200, help="Number of training epochs")
    p.add_argument("--batch_key", type=str, default="sample_id", help="obs batch key in MuData")
    p.add_argument("--seed", type=int, default=42,
                   help="Random seed for scvi-tools training; scvi.settings.seed is None "
                        "(unseeded) unless set. Seeds torch/numpy/lightning globally.")
    p.add_argument("--accelerator", default="auto", choices=["auto", "gpu", "cpu"],
                   help="Device for scvi-tools training. 'auto' (default) uses a GPU when "
                        "one is visible and falls back to CPU. 'cpu' forces CPU, which is "
                        "what CPU-only tutorial runs use. Passed straight through to "
                        "MULTIVI.train(accelerator=...).")
    p.add_argument(
        "--modality_weights",
        type=str,
        default="equal",
        choices=["equal", "cell", "universal"],
        help="MultiVI modality weighting scheme",
    )
    p.add_argument(
        "--modality_penalty",
        type=str,
        default="Jeffreys",
        choices=["Jeffreys", "MMD", "None"],
        help="MultiVI modality alignment penalty",
    )
    p.add_argument(
        "--latent_dim",
        type=int,
        default=20,
        help="Dimensionality of the latent space",
    )
    return p.parse_args()


def main():
    args = parse_args()

    # Seed before setup_mudata / model construction / training (see --seed help).
    scvi.settings.seed = args.seed
    print(f"scvi.settings.seed = {args.seed}")

    # Load MuData produced by BUILD_MUDATA
    mdata = mu.read_h5mu(args.mudata)

    # Sanity checks on modalities
    if "rna" not in mdata.mod or "atac" not in mdata.mod:
        raise ValueError(
            "Expected MuData modalities 'rna' and 'atac' but found %s" % list(mdata.mod.keys())
        )

    # Register MuData with MultiVI using setup_mudata
    # rna_layer / atac_layer None => use .X for those modalities as count data
    # READ RAW COUNTS, NOT .X. BUILD_MUDATA log1p-normalises .X for BOTH
    # modalities and stows the raw counts in .layers['counts']
    # (bin/build_mudata_batched.py:817-831). MultiVI's likelihood is ZINB for
    # expression and Bernoulli-style for accessibility, both of which are defined
    # on counts -- so reading .X fitted a count model to continuous values.
    #
    # This was not a silent theoretical concern: scvi logged
    #   _multivae.py:906 UserWarning: The value argument must be within the
    #   support of the distribution
    # on EVERY epoch of every run, because log1p values are not in the support of
    # a negative binomial. Passing the layer explicitly is the fix; the previous
    # `None` meant ".X", and the comment that once sat here claiming .X held
    # "count data" was simply wrong about what BUILD_MUDATA produces.
    for _m, _k in (("rna", "counts"), ("atac", "counts")):
        if _k not in mdata.mod[_m].layers:
            raise ValueError(
                f"modality '{_m}' has no '{_k}' layer, so MultiVI cannot be given "
                "count data. BUILD_MUDATA stores raw counts there; an object "
                "built another way must do the same before reaching MultiVI."
            )

    MULTIVI.setup_mudata(
        mdata,
        rna_layer="counts",
        atac_layer="counts",
        protein_layer=None,
        batch_key=args.batch_key,
        size_factor_key=None,
        categorical_covariate_keys=None,
        continuous_covariate_keys=None,
        idx_layer=None,
        modalities={
            "rna_layer": "rna",
            "atac_layer": "atac",
            "protein_layer": None,
            "batch_key": "rna",  # batch lives in obs of the 'rna' modality
        },
    )

    # Instantiate MultiVI model with MuData
    mvi = MULTIVI(
        mdata,
        modality_weights=args.modality_weights,
        modality_penalty=args.modality_penalty,
        n_latent=args.latent_dim,
        region_factors=True,
        gene_likelihood="zinb",
        dispersion="gene",
        use_batch_norm="none",
        use_layer_norm="both",
        latent_distribution="normal",
    )

    # Train the model with adversarial mixing to align modalities
    mvi.train(
        max_epochs=args.n_epochs,
        adversarial_mixing=True,
        accelerator=args.accelerator,
    )

    # Store joint latent representation back into MuData
    mdata.obsm["X_MultiVI"] = mvi.get_latent_representation(modality="joint")

    # Per-modality latents, for the SAME cells and in the SAME row order as the
    # joint one. FOSCTTM compares a cell's two modality embeddings, so it is not
    # computable from the joint latent alone -- a cell would be matched against
    # itself. Taking them here costs two forward passes while the model is
    # already in memory, instead of reloading it downstream.
    #
    # These encoders exist only because `fully_paired` is left at its default
    # of False. It is a CONSTRUCTOR argument, not something inferred from the
    # data: passing True would make the calls below raise even on paired input.
    try:
        z_expr = mvi.get_latent_representation(modality="expression")
        z_acc = mvi.get_latent_representation(modality="accessibility")
    except Exception as exc:
        raise RuntimeError(
            "Could not extract per-modality MultiVI latents, so FOSCTTM cannot "
            "be scored for this run. This usually means the model was built "
            f"with fully_paired=True. Underlying error: {exc}"
        ) from exc

    if z_expr.shape[0] != mdata.n_obs or z_acc.shape[0] != mdata.n_obs:
        raise RuntimeError(
            f"Per-modality latents have {z_expr.shape[0]}/{z_acc.shape[0]} rows "
            f"for a {mdata.n_obs}-cell object; row correspondence is required "
            "for FOSCTTM and cannot be assumed"
        )
    mdata.obsm["X_MultiVI_expr"] = z_expr
    mdata.obsm["X_MultiVI_acc"] = z_acc

    # Normalized expression for RNA modality
    expr = mvi.get_normalized_expression(return_numpy=True)
    if expr.shape[0] != mdata.mod["rna"].n_obs:
        raise RuntimeError("Normalized expression cells do not match RNA cells")
    mdata.mod["rna"].layers["multivi_norm"] = expr

    # Normalized accessibility probabilities for ATAC modality
    acc = mvi.get_normalized_accessibility(return_numpy=True)
    if acc.shape[0] != mdata.mod["atac"].n_obs:
        raise RuntimeError("Normalized accessibility cells do not match ATAC cells")
    mdata.mod["atac"].layers["multivi_accessibility"] = acc

    # Optional: store library size factors in .obs
    lib_sizes = mvi.get_library_size_factors()
    if lib_sizes is not None:
        mdata.obs["multivi_libsize_expr"] = lib_sizes["expression"]
        mdata.obs["multivi_libsize_acc"] = lib_sizes["accessibility"]

    # Save model and updated MuData
    mvi.save(args.out_model, overwrite=True)
    sanitize_mudata(mdata, args.out_mudata)
    mdata.write_h5mu(args.out_mudata)


if __name__ == "__main__":
    main()
