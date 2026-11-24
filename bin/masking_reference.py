#!/usr/bin/env python
"""
Modality-specific evaluation reference for the MultiVI masking sweep.

Rebuilds the 50-nearest-neighbour smoothed target the way Ashuach et al.
(Nat Methods 2023) built it:

  RNA   top-30 principal components of library-size-scaled expression
  ATAC  top-30 LSA components (TruncatedSVD on TF-IDF accessibility)

Two separate graphs, both built from the ORIGINAL unmasked measurements. The
MultiVI latent is never consulted, so the reference does not move with the
model or with the masking level.

This replaces `multivi_masking_sweep.compute_smoothed_ground_truth`, which took
a `latent_key` (defaulting to `X_MultiVI`), built ONE shared graph from the
fitted latent, and was recomputed from the MASKED object at every masking
level. That made the yardstick a function of the thing being measured. The
`latent_key` parameter is deliberately absent here rather than defaulted --
leaving it would invite the regression back in.

The published protocol, quoted:

  "Expression smoothing was achieved by taking the top 30 principal components
  of the expression data (computed with PCA), computing the KNN graph (for
  K = 50) and averaging the expression values of the neighbors for each cell
  (scaled by library size)."

  "To estimate accessibility without using MultiVI, we computed a lower
  dimensional representation of the data using LSA (top 30 components), then
  for each cell we computed the average accessibility profile of the 50
  nearest neighbors in the LSA space."

Two reading decisions are made explicit here because the methods text has to
state them:

  * "scaled by library size" is applied BEFORE averaging -- each cell is
    normalised to the dataset median library size, then neighbours are
    averaged. Averaging is not scale-invariant, so the order matters. (A
    per-row monotone rescaling cannot change a within-row Spearman, so this
    choice only affects the result through the averaging step.)
  * ATAC neighbours are selected in TF-IDF/LSA space, but the values that get
    averaged are the RAW accessibility counts, giving a neighbourhood
    occupancy frequency. Only the graph is transformed.

All 30 LSA components are kept, matching the quoted protocol, even though the
first component of an scATAC LSA usually tracks sequencing depth.
"""

import numpy as np
import scipy.sparse as sp
from sklearn.decomposition import PCA, TruncatedSVD
from sklearn.neighbors import NearestNeighbors

__all__ = [
    "tfidf",
    "FixedSmoothedReference",
    "build_fixed_smoothed_reference",
]


def _as_csr(X):
    return X.tocsr() if sp.issparse(X) else sp.csr_matrix(X)


def tfidf(X, scale_factor=1e4):
    """
    Log-scaled TF-IDF for scATAC, the standard pre-transform for LSA.

    tf  = counts / per-cell total
    idf = n_cells / per-peak total
    out = log1p(tf * idf * scale_factor)

    Used only to build the ATAC neighbour graph. The smoothed values averaged
    over that graph are raw accessibility, not these.
    """
    X = _as_csr(X).astype(np.float32)

    cell_totals = np.asarray(X.sum(axis=1)).ravel()
    cell_totals[cell_totals == 0] = 1.0
    peak_totals = np.asarray(X.sum(axis=0)).ravel()
    peak_totals[peak_totals == 0] = 1.0

    tf = sp.diags(1.0 / cell_totals, dtype=np.float32) @ X
    idf = (X.shape[0] / peak_totals).astype(np.float32)
    out = tf @ sp.diags(idf, dtype=np.float32)
    out.data = np.log1p(out.data * scale_factor)
    return out


def _library_scaled(X, target=None):
    """Scale each cell to `target` total counts (default: dataset median)."""
    X = _as_csr(X).astype(np.float32)
    totals = np.asarray(X.sum(axis=1)).ravel()
    if target is None:
        nz = totals[totals > 0]
        target = float(np.median(nz)) if nz.size else 1.0
    safe = totals.copy()
    safe[safe == 0] = 1.0
    return sp.diags((target / safe).astype(np.float32)) @ X, target


def _knn_indices(embedding, k):
    """k nearest neighbours in `embedding`, self excluded."""
    n = embedding.shape[0]
    k_eff = min(k, n - 1)
    if k_eff < k:
        print(
            f"    WARNING: only {n} cells, so k={k} is not attainable; "
            f"using k={k_eff}. The reference is noisier than the published "
            f"K=50 and the comparison to published values is weakened."
        )
    nn = NearestNeighbors(n_neighbors=k_eff + 1, metric="euclidean").fit(embedding)
    _, indices = nn.kneighbors(embedding)
    # Column 0 is the cell itself. Guard the (rare) tie case where a duplicate
    # row sorts ahead of self, which would silently leak the cell's own value
    # into its own reference.
    self_idx = np.arange(n)
    leaked = indices[:, 0] != self_idx
    if leaked.any():
        for i in np.where(leaked)[0]:
            row = indices[i]
            keep = row[row != i]
            indices[i, 0] = i
            indices[i, 1:] = keep[:k_eff]
    return indices[:, 1:]


def _average_neighbor_rows(X, neighbor_idx, positions, block_size=256,
                           dtype=np.float32):
    """
    Materialise neighbour-averaged rows for `positions` only.

    The full smoothed matrix is never built: averaging 50 sparse neighbours
    densifies the result by up to 50x, which for a 600k-peak matrix would be
    hundreds of GB. Only the rows that will actually be scored are produced,
    in blocks, via a sparse averaging operator.
    """
    X = _as_csr(X).astype(np.float32)
    positions = np.asarray(positions, dtype=np.int64)
    n_out = positions.size
    n_cells, n_feat = X.shape
    k = neighbor_idx.shape[1]

    out = np.zeros((n_out, n_feat), dtype=dtype)
    weight = np.float32(1.0 / k)

    for start in range(0, n_out, block_size):
        stop = min(start + block_size, n_out)
        blk = neighbor_idx[positions[start:stop]]
        b = blk.shape[0]
        rows = np.repeat(np.arange(b, dtype=np.int32), k)
        S = sp.csr_matrix(
            (np.full(b * k, weight, dtype=np.float32), (rows, blk.ravel())),
            shape=(b, n_cells),
        )
        out[start:stop] = (S @ X).toarray().astype(dtype, copy=False)

    return out


class FixedSmoothedReference:
    """
    The masking-invariant evaluation reference.

    Holds the two modality-specific neighbour graphs and the original
    measurements, and materialises smoothed rows on demand for a requested set
    of ORIGINAL barcodes. Built once per dataset, before any masking.
    """

    def __init__(self, barcodes, rna_X, atac_X, rna_neighbors, atac_neighbors,
                 k, n_comps, library_target):
        self.barcodes = np.asarray(barcodes)
        self._pos = {bc: i for i, bc in enumerate(self.barcodes)}
        self.rna_X = rna_X
        self.atac_X = atac_X
        self.rna_neighbors = rna_neighbors
        self.atac_neighbors = atac_neighbors
        self.k = k
        self.n_comps = n_comps
        self.library_target = library_target

    def _positions(self, barcodes, what):
        """Map original barcodes to row positions, asserting the map is total."""
        barcodes = list(barcodes)
        missing = [bc for bc in barcodes if bc not in self._pos]
        if missing:
            raise AssertionError(
                f"{len(missing)} of {len(barcodes)} {what} barcodes are absent "
                f"from the reference built on the original MuData. "
                f"First few: {missing[:5]}. The reference is in original cell "
                f"order; the masked object is in [paired, rna_only, atac_only] "
                f"order with '_rna_only'/'_atac_only' suffixes. Strip the "
                f"suffix before calling. Refusing to score on a partial map -- "
                f"a silent misalignment yields plausible, wrong numbers."
            )
        return np.array([self._pos[bc] for bc in barcodes], dtype=np.int64)

    def rna_rows(self, barcodes, block_size=256):
        pos = self._positions(barcodes, "RNA")
        return _average_neighbor_rows(
            self.rna_X, self.rna_neighbors, pos, block_size=block_size
        )

    def atac_rows(self, barcodes, block_size=256):
        pos = self._positions(barcodes, "ATAC")
        return _average_neighbor_rows(
            self.atac_X, self.atac_neighbors, pos, block_size=block_size
        )

    def provenance(self):
        """Machine-readable record of how the reference was built."""
        return {
            "reference": "modality_specific_independent_graphs",
            "rna_embedding": f"PCA-{self.n_comps} of library-size-scaled expression",
            "atac_embedding": f"LSA-{self.n_comps} (TruncatedSVD on log TF-IDF)",
            "k": int(self.k),
            "n_comps": int(self.n_comps),
            "library_size_target": float(self.library_target),
            "built_from": "original unmasked MuData",
            "uses_multivi_latent": False,
            "shared_graph": False,
            "recomputed_per_masking_level": False,
        }


def build_fixed_smoothed_reference(mdata_original, k=50, n_comps=30,
                                   random_state=0):
    """
    Build the masking-invariant reference from the ORIGINAL unmasked MuData.

    Call this ONCE, before any artificial unpairing. There is no `latent_key`
    parameter by design.
    """
    rna = mdata_original.mod["rna"]
    atac = mdata_original.mod["atac"]
    n_cells = mdata_original.n_obs

    comps = min(n_comps, n_cells - 1, rna.n_vars - 1, atac.n_vars - 1)
    if comps < n_comps:
        print(f"    WARNING: n_comps reduced {n_comps} -> {comps} (small input)")

    print(f"  Building fixed reference (k={k}, n_comps={comps}) from the "
          f"original unmasked MuData -- no MultiVI latent, two separate graphs")

    # ---- RNA: library-size scale -> log1p -> PCA-30 -> KNN -------------------
    rna_scaled, library_target = _library_scaled(rna.X)
    rna_logged = rna_scaled.copy()
    rna_logged.data = np.log1p(rna_logged.data)
    print(f"    RNA  PCA-{comps} on library-size-scaled log1p expression "
          f"(target={library_target:.0f})")
    rna_pcs = PCA(n_components=comps, random_state=random_state).fit_transform(
        np.asarray(rna_logged.todense(), dtype=np.float32)
    )
    rna_neighbors = _knn_indices(rna_pcs, k)

    # ---- ATAC: TF-IDF -> LSA-30 -> KNN --------------------------------------
    print(f"    ATAC LSA-{comps} (TruncatedSVD on log TF-IDF accessibility)")
    atac_lsa = TruncatedSVD(
        n_components=comps, random_state=random_state
    ).fit_transform(tfidf(atac.X))
    atac_neighbors = _knn_indices(atac_lsa, k)

    k_eff = rna_neighbors.shape[1]

    return FixedSmoothedReference(
        barcodes=mdata_original.obs_names.values,
        # RNA is smoothed on library-size-scaled values (pre-log: the log is a
        # per-element monotone map and would change the average).
        rna_X=rna_scaled,
        # ATAC is smoothed on raw accessibility; only the graph used TF-IDF.
        atac_X=atac.X,
        rna_neighbors=rna_neighbors,
        atac_neighbors=atac_neighbors,
        k=k_eff,
        n_comps=comps,
        library_target=library_target,
    )
