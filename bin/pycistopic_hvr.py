"""
Memory-lean highly-variable-region (HVR) selection for pycisTopic imputed accessibility.

pycisTopic's normalize_scores() turns the int32 imputed matrix (regions x cells) into a float64 copy twice its
size, and find_highly_variable_features() then needs only one mean and one variance per region. On the full
atlas (AD_Mm_10X_r5: 479,506 regions x 39,061 cells) that copy is ~150 GB next to the ~75 GB int32 matrix.

find_highly_variable_features_chunked() normalises and reduces one block of regions at a time with the same
expressions and the same column sums, so it returns the same region list as

    find_highly_variable_features(normalize_scores(imputed_acc_obj, scale_factor), ...)

while holding only one float64 block at a time. tests/pycistopic_hvr/test_chunked_hvr.py checks the equality.
"""

import logging

import numpy as np
import pandas as pd
from scipy import sparse


def _select_hvr(mean, var, features, min_disp, min_mean, max_mean, max_disp, n_bins, n_top_features):
    """Selection step of pycisTopic.diff_features.find_highly_variable_features (pycisTopic 2.0a0), verbatim."""
    mean = mean.copy()
    mean[mean == 0] = 1e-12
    dispersion = var / mean
    dispersion[dispersion == 0] = np.nan
    dispersion = np.log(dispersion)
    df = pd.DataFrame()
    df["means"] = mean
    df["dispersions"] = dispersion
    df["mean_bin"] = pd.cut(df["means"], bins=n_bins)
    disp_grouped = df.groupby("mean_bin")["dispersions"]
    disp_mean_bin = disp_grouped.mean()
    disp_std_bin = disp_grouped.std(ddof=1)
    one_feature_per_bin = disp_std_bin.isnull()
    disp_std_bin[one_feature_per_bin.values] = disp_mean_bin[one_feature_per_bin.values].values
    disp_mean_bin[one_feature_per_bin.values] = 0
    df["dispersions_norm"] = (
        df["dispersions"].values - disp_mean_bin[df["mean_bin"].values].values
    ) / disp_std_bin[df["mean_bin"].values].values
    dispersion_norm = df["dispersions_norm"].values.astype("float32")
    if n_top_features is not None:
        dispersion_norm = dispersion_norm[~np.isnan(dispersion_norm)]
        dispersion_norm[::-1].sort()
        disp_cut_off = dispersion_norm[n_top_features - 1]
        feature_subset = np.nan_to_num(df["dispersions_norm"].values) >= disp_cut_off
    else:
        dispersion_norm[np.isnan(dispersion_norm)] = 0
        feature_subset = np.logical_and.reduce(
            (mean > min_mean, mean < max_mean, dispersion_norm > min_disp, dispersion_norm < max_disp)
        )
    df["highly_variable"] = feature_subset
    return [features[i] for i in df[df.highly_variable].index.to_list()]


def find_highly_variable_features_chunked(
    imputed_acc_obj,
    scale_factor=10**4,
    min_disp=0.05,
    min_mean=0.0125,
    max_mean=3,
    max_disp=np.inf,
    n_bins=20,
    n_top_features=None,
    chunk_size=20000,
    logger=None,
):
    """HVRs of a CistopicImputedFeatures, equal to normalize_scores() followed by find_highly_variable_features()."""
    logger = logger or logging.getLogger(__name__)
    mat = imputed_acc_obj.mtx
    if sparse.issparse(mat):
        mat = mat.toarray()  # normalize_scores() densifies the same way
    features = imputed_acc_obj.feature_names
    n_regions = mat.shape[0]

    # normalize_scores(): imputed_acc / (np.sum(imputed_acc, axis=0) / scale_factor), then log1p.
    denom = np.sum(mat, axis=0) / scale_factor
    mean = np.empty(n_regions, dtype=np.float32)
    var = np.empty(n_regions, dtype=np.float32)
    for start in range(0, n_regions, chunk_size):
        end = min(start + chunk_size, n_regions)
        block = mat[start:end] / denom
        np.log1p(block, out=block)
        mean[start:end] = np.mean(block, axis=1, dtype=np.float32)
        var[start:end] = np.var(block, axis=1, dtype=np.float32)
    logger.info("HVR statistics computed for %d regions in blocks of %d.", n_regions, chunk_size)

    return _select_hvr(mean, var, features, min_disp, min_mean, max_mean, max_disp, n_bins, n_top_features)
