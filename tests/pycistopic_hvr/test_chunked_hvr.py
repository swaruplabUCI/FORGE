"""
Equivalence test: bin/pycistopic_hvr.find_highly_variable_features_chunked() must select exactly the regions that
pycisTopic's normalize_scores() + find_highly_variable_features() select.

Run in the scenicplus container (seconds, a few hundred MB):
    singularity exec -B /dfs7 <scenicplus.sif> python tests/pycistopic_hvr/test_chunked_hvr.py
"""

import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "bin"))

from pycisTopic.diff_features import (  # noqa: E402
    CistopicImputedFeatures,
    find_highly_variable_features,
    normalize_scores,
)
from pycistopic_hvr import find_highly_variable_features_chunked  # noqa: E402

HVR_KW = dict(min_disp=0.05, min_mean=0.0125, max_mean=3, max_disp=np.inf, n_bins=20)


def imputed_like(n_regions, n_cells, n_topics, seed):
    """int32 matrix built the way impute_accessibility() builds it: topic_region @ cell_topic * 1e6."""
    rng = np.random.default_rng(seed)
    topic_region = rng.dirichlet(np.full(n_regions, 0.05), size=n_topics).T.astype(np.float32)
    cell_topic = rng.dirichlet(np.full(n_topics, 0.3), size=n_cells).T.astype(np.float32)
    mtx = ((topic_region @ cell_topic) * np.float32(10**6)).astype(np.int32)
    mtx = mtx[mtx.sum(axis=1) > 0]  # impute_accessibility() drops all-zero regions
    feats = [f"chr1:{i * 1000}-{i * 1000 + 500}" for i in range(mtx.shape[0])]
    cells = [f"c{j}-s{j % 3}" for j in range(n_cells)]
    return CistopicImputedFeatures(mtx, feats, cells, "test")


def check(n_regions, n_cells, n_topics, seed, chunk_size, n_top_features=None):
    obj = imputed_like(n_regions, n_cells, n_topics, seed)
    ref = find_highly_variable_features(normalize_scores(obj, scale_factor=10**4), plot=False,
                                        n_top_features=n_top_features, **HVR_KW)
    new = find_highly_variable_features_chunked(obj, scale_factor=10**4, chunk_size=chunk_size,
                                                n_top_features=n_top_features, **HVR_KW)
    status = "OK" if new == ref else "MISMATCH"
    print(f"{status}: {obj.mtx.shape[0]} regions x {n_cells} cells, {n_topics} topics, seed {seed}, "
          f"chunk {chunk_size}, n_top {n_top_features}: ref {len(ref)} HVRs, chunked {len(new)}, "
          f"only-ref {len(set(ref) - set(new))}, only-chunked {len(set(new) - set(ref))}")
    return new == ref


if __name__ == "__main__":
    cases = [
        (5000, 800, 30, 1, 20000),   # one block
        (5000, 800, 30, 2, 777),     # uneven blocks
        (20000, 1500, 50, 3, 4096),
        (3000, 400, 10, 4, 1),       # one region per block
        (8000, 1000, 40, 5, 1000, 500),  # n_top_features path
    ]
    results = [check(*c) for c in cases]
    print("ALL PASS" if all(results) else "FAIL")
    sys.exit(0 if all(results) else 1)
