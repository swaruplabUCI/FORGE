#!/usr/bin/env python3
"""
make_cicero_triplets_per_ct.py

Subset a cell x peak matrix by both cell type and condition before generating
Cicero triplets. Extends the condition-only stratification of
make_cicero_triplets_stratified.py to the full per-CT × condition design.

Cell type membership is read from ct_annotation_v2.csv (produced by
build_ct_annotation_v2.py) rather than from an obs column in the h5ad, because
the v2 label hierarchy (glia fine / neural broad / vascular) is not stored
directly as a single obs column.

Inputs:
    --peak-matrix     : cell x peak matrix .h5ad
    --annotation-csv  : ct_annotation_v2.csv  (barcode, condition, cell_type_v2)
    --cell-type       : cell_type_v2 value (e.g. "Oligo NN", "IT-ET Glut")
    --condition       : condition value      (e.g. "5xFAD", "SREBF1_OE")
    --out             : output triplets file (.tsv.gz)

Output:
    TSV with columns: cell  peak  count

--------------------------------------------------------------------------------
H4 T6 ADDITION (2026-12-05) — matched cell number and coverage
--------------------------------------------------------------------------------
Three new capabilities, all OFF by default so that invoking without the new
flags reproduces prior output byte-for-byte (validated as T6 rung 1):

  --downsample-cells-to N     subsample barcodes to N (the min arm's count)
  --downsample-frags-per-cell T
                              within-cell fragment downsampling: every cell with
                              more than T fragments is thinned to exactly T by
                              sampling without replacement across its peaks.
                              Cells at or below T are left untouched and counted
                              in `n_cells_below_depth_target`.
  --downsample-seed S         RNG seed (default 42)
  --emit-stats PATH           write a one-row TSV manifest of what this run
                              actually used

🔴 ORDERING FIX. The --min-cells floor is now applied AFTER cell downsampling,
not before. Applied before, a stratum could clear Cicero's 250-cell floor on its
full count and then silently drop below it once matched — `Immune` clears the
floor by only 9 cells (259), so this is a live failure mode in this dataset, not
a hypothetical. With --downsample-cells-to unset the two orderings are identical,
so this changes no existing behaviour.

The caller supplies T; this script sees one (cell_type, condition) stratum at a
time and so cannot compute a cross-arm target itself. The driver is responsible
for deriving a shared T from both arms and passing the same value to each.
"""

import argparse
import gzip
import sys

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp


def parse_args():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--peak-matrix",    required=True,
                   help="Path to annotated peak matrix .h5ad (peak_matrix_annotated.h5ad)")
    p.add_argument("--annotation-csv", required=True,
                   help="Path to ct_annotation_v2.csv (barcode, condition, cell_type_v2)")
    p.add_argument("--cell-type",      required=True,
                   help="cell_type_v2 value to subset (e.g. 'Oligo NN', 'IT-ET Glut')")
    p.add_argument("--condition",      required=True,
                   help="Condition value to subset (e.g. '5xFAD', 'SREBF1_OE')")
    p.add_argument("--out",            required=True,
                   help="Output triplets file (e.g. cicero_triplets_OligoNN_5xFAD.tsv.gz)")
    p.add_argument("--min-cells",      type=int, default=0,
                   help="Minimum cells per stratum for Cicero reliability. "
                        "Exit 77 if below threshold (Nextflow: errorStrategy ignore). "
                        "Default 0 = no floor. Applied AFTER downsampling.")
    # ── T6 matching flags (all default to inert) ──────────────────────────────
    p.add_argument("--downsample-cells-to", type=int, default=0, metavar="N",
                   help="Subsample to N cells before writing. 0 = off (default). "
                        "If N >= the available count, all cells are kept and the "
                        "run is reported as unmatched in --emit-stats.")
    p.add_argument("--downsample-frags-per-cell", type=int, default=0, metavar="T",
                   help="Thin every cell with >T total fragments down to exactly T, "
                        "sampling without replacement across peaks. 0 = off (default). "
                        "Cells at or below T are left unchanged. NOTE: a scalar cap "
                        "over-corrects the deeper arm (it collapses that arm toward a "
                        "point mass at T while leaving the shallower arm untouched). "
                        "Prefer --depth-targets for cross-arm coverage matching.")
    p.add_argument("--depth-targets", default=None, metavar="PATH",
                   help="TSV with columns (barcode, target): per-cell fragment target, "
                        "as produced by the T6 driver's rank-matching pass. Each listed "
                        "cell with more fragments than its target is thinned to exactly "
                        "that target; cells at or below it, and cells absent from the "
                        "file, are left unchanged. Mutually exclusive with "
                        "--downsample-frags-per-cell.")
    p.add_argument("--downsample-seed", type=int, default=42, metavar="S",
                   help="RNG seed for both cell and fragment downsampling (default 42).")
    p.add_argument("--emit-stats", default=None, metavar="PATH",
                   help="Write a one-row TSV manifest describing this run.")
    p.add_argument("--emit-cell-depths", default=None, metavar="PATH",
                   help="Write a TSV (barcode, n_frags) of the per-cell totals of the "
                        "matrix actually written. This is what the T6 driver's "
                        "rank-matching pass consumes to build --depth-targets.")
    return p.parse_args()


def thin_rows_to_target(X_csr, targets, rng):
    """Downsample each row of a CSR count matrix to its per-row target.

    `targets` is an array of length n_rows. Rows whose total is <= their target
    are returned unchanged. Sampling is without replacement across that row's
    nonzero peaks (multivariate hypergeometric), which is the correct model for
    drawing a fixed number of fragments from the pool a cell actually has.

    A target of -1 means "leave this row alone" (cell absent from the targets
    file).

    Returns (X_thinned, n_rows_thinned, n_rows_below_target).
    """
    X = X_csr.copy().astype(np.int64)
    n_thinned = 0
    n_below = 0

    for r in range(X.shape[0]):
        target = int(targets[r])
        start, end = X.indptr[r], X.indptr[r + 1]
        if target < 0 or start == end:
            n_below += 1
            continue
        counts = X.data[start:end]
        total = int(counts.sum())
        if total <= target:
            n_below += 1
            continue
        # sample `target` fragments without replacement from this cell's pool
        drawn = rng.multivariate_hypergeometric(counts.astype(np.int64), target)
        X.data[start:end] = drawn
        n_thinned += 1

    X.eliminate_zeros()
    return X, n_thinned, n_below


def main():
    args = parse_args()
    rng = np.random.default_rng(args.downsample_seed)

    # ── load annotation CSV ───────────────────────────────────────────────────
    print(f"[load] annotation CSV: {args.annotation_csv}")
    ann = pd.read_csv(args.annotation_csv, dtype=str)

    required = {"barcode", "condition", "cell_type_v2"}
    missing = required - set(ann.columns)
    if missing:
        sys.exit(f"ERROR: annotation CSV missing columns: {missing}")

    mask = (ann["cell_type_v2"] == args.cell_type) & (ann["condition"] == args.condition)
    barcodes = set(ann.loc[mask, "barcode"])
    n_barcodes = len(barcodes)
    print(f"[info] {args.cell_type} × {args.condition}: {n_barcodes} barcodes in annotation")

    if n_barcodes == 0:
        sys.exit(f"ERROR: no barcodes found for "
                 f"cell_type_v2='{args.cell_type}' AND condition='{args.condition}'. "
                 f"Available cell types: {sorted(ann['cell_type_v2'].unique())}")

    # ── load h5ad and subset ──────────────────────────────────────────────────
    print(f"[load] peak matrix: {args.peak_matrix}")
    adata = ad.read_h5ad(args.peak_matrix)
    print(f"[info] full matrix: {adata.n_obs:,} cells × {adata.n_vars:,} peaks")

    obs_mask = pd.Series(adata.obs_names).isin(barcodes).values
    n_matched = int(obs_mask.sum())
    if n_matched == 0:
        sys.exit("ERROR: none of the annotation barcodes matched obs_names in the h5ad. "
                 "Check that both files use the same barcode format "
                 "(e.g. 'sample1_batch1:AAACGAAA...-1').")
    if n_matched < n_barcodes:
        print(f"[warn] {n_barcodes - n_matched} barcodes in annotation not found in h5ad "
              f"(expected 0 — investigate if large).")

    adata_sub = adata[obs_mask]

    # ── T6: cell downsampling ─────────────────────────────────────────────────
    # Selected indices are re-sorted so that row order (and therefore triplet
    # emission order) matches the undownsampled run for any retained cell.
    n_cells_input = n_matched
    cells_matched = False
    if args.downsample_cells_to > 0 and args.downsample_cells_to < n_matched:
        keep = np.sort(rng.choice(n_matched, size=args.downsample_cells_to, replace=False))
        adata_sub = adata_sub[keep]
        cells_matched = True
        print(f"[t6] cell downsample: {n_matched} -> {adata_sub.n_obs} "
              f"(seed {args.downsample_seed})")
    elif args.downsample_cells_to > 0:
        print(f"[t6] cell downsample requested ({args.downsample_cells_to}) >= available "
              f"({n_matched}); keeping all cells — this arm is the limiting one.")

    n_cells_used = int(adata_sub.n_obs)

    # ── 🔴 floor check AFTER downsampling (see module docstring) ──────────────
    below_floor = args.min_cells > 0 and n_cells_used < args.min_cells
    if below_floor:
        print(f"[skip] {args.cell_type} × {args.condition}: {n_cells_used} cells < "
              f"min_cells={args.min_cells} AFTER downsampling. "
              f"Exiting with code 77 (Nextflow: ignore).")
        if args.emit_stats:
            pd.DataFrame([{
                "cell_type": args.cell_type, "condition": args.condition,
                "seed": args.downsample_seed,
                "n_cells_input": n_cells_input, "n_cells_used": n_cells_used,
                "below_floor": True, "cells_matched": cells_matched,
                # schema must match the success branch below, or concatenating
                # manifests across runs produces ragged columns
                "depth_mode": ("rank_matched" if args.depth_targets
                               else ("scalar_cap" if args.downsample_frags_per_cell > 0
                                     else "none")),
                "depth_target": args.downsample_frags_per_cell,
                "n_cells_thinned": 0, "n_cells_below_depth_target": 0,
                "total_frags": 0, "median_frags_per_cell": 0.0,
                "n_peaks_nonzero": 0, "triplets_path": args.out,
            }]).to_csv(args.emit_stats, sep="\t", index=False)
        sys.exit(77)

    print(f"[info] subset: {adata_sub.n_obs:,} cells × {adata_sub.n_vars:,} peaks")

    # ── build triplets ────────────────────────────────────────────────────────
    X = adata_sub.X
    if not sp.issparse(X):
        X = sp.csr_matrix(X)

    n_obs, n_var = adata_sub.n_obs, adata_sub.n_vars

    if X.shape == (n_obs, n_var):
        cells = np.asarray(adata_sub.obs_names, dtype=str)
        peaks = np.asarray(adata_sub.var_names, dtype=str)
        row_is_cell = True
    elif X.shape == (n_var, n_obs):
        cells = np.asarray(adata_sub.obs_names, dtype=str)
        peaks = np.asarray(adata_sub.var_names, dtype=str)
        row_is_cell = False
    else:
        sys.exit(f"ERROR: unexpected X shape {X.shape} vs n_obs={n_obs}, n_vars={n_var}")

    # ── T6: within-cell fragment downsampling ─────────────────────────────────
    n_thinned = 0
    n_below_depth = 0
    if args.downsample_frags_per_cell > 0 and args.depth_targets:
        sys.exit("ERROR: --downsample-frags-per-cell and --depth-targets are mutually "
                 "exclusive. Use --depth-targets for cross-arm coverage matching.")

    if args.downsample_frags_per_cell > 0 or args.depth_targets:
        if not row_is_cell:
            sys.exit("ERROR: fragment downsampling is only implemented for cell-major "
                     "matrices (X.shape == (n_obs, n_vars)). This matrix is peak-major; "
                     "transpose it upstream or extend this branch.")
        if args.depth_targets:
            tgt_df = pd.read_csv(args.depth_targets, sep="\t", dtype={"barcode": str})
            if not {"barcode", "target"} <= set(tgt_df.columns):
                sys.exit("ERROR: --depth-targets needs columns (barcode, target); got "
                         f"{list(tgt_df.columns)}")
            tgt_map = dict(zip(tgt_df["barcode"], tgt_df["target"].astype(int)))
            targets = np.array([tgt_map.get(b, -1) for b in cells], dtype=np.int64)
            n_unlisted = int((targets < 0).sum())
            print(f"[t6] depth targets from {args.depth_targets}: "
                  f"{len(targets) - n_unlisted}/{len(targets)} cells listed"
                  + (f", {n_unlisted} unlisted and left unchanged" if n_unlisted else ""))
        else:
            targets = np.full(adata_sub.n_obs, args.downsample_frags_per_cell,
                              dtype=np.int64)

        X = sp.csr_matrix(X)
        X, n_thinned, n_below_depth = thin_rows_to_target(X, targets, rng)
        print(f"[t6] fragment thinning: {n_thinned} cells thinned, "
              f"{n_below_depth} already at or below target")

    # ── per-run statistics (computed on the matrix actually written) ──────────
    X_csr_for_stats = sp.csr_matrix(X) if row_is_cell else sp.csr_matrix(X).T
    per_cell_tot = np.asarray(X_csr_for_stats.sum(axis=1)).ravel()
    total_frags = int(per_cell_tot.sum())
    median_frags = float(np.median(per_cell_tot)) if per_cell_tot.size else 0.0
    n_peaks_nonzero = int((np.asarray(X_csr_for_stats.sum(axis=0)).ravel() > 0).sum())

    X = X.tocoo()
    print(f"[info] non-zero entries: {X.nnz:,}")

    # ── write ─────────────────────────────────────────────────────────────────
    print(f"[write] {args.out}")
    with gzip.open(args.out, "wt") as f:
        f.write("cell\tpeak\tcount\n")
        if row_is_cell:
            for i, j, v in zip(X.row, X.col, X.data):
                if v != 0:
                    f.write(f"{cells[i]}\t{peaks[j]}\t{int(v)}\n")
        else:
            for i, j, v in zip(X.row, X.col, X.data):
                if v != 0:
                    f.write(f"{cells[j]}\t{peaks[i]}\t{int(v)}\n")

    if args.emit_stats:
        pd.DataFrame([{
            "cell_type": args.cell_type, "condition": args.condition,
            "seed": args.downsample_seed,
            "n_cells_input": n_cells_input, "n_cells_used": n_cells_used,
            "below_floor": False, "cells_matched": cells_matched,
            "depth_mode": ("rank_matched" if args.depth_targets
                           else ("scalar_cap" if args.downsample_frags_per_cell > 0
                                 else "none")),
            "depth_target": args.downsample_frags_per_cell,
            "n_cells_thinned": n_thinned,
            "n_cells_below_depth_target": n_below_depth,
            "total_frags": total_frags,
            "median_frags_per_cell": median_frags,
            "n_peaks_nonzero": n_peaks_nonzero,
            "triplets_path": args.out,
        }]).to_csv(args.emit_stats, sep="\t", index=False)
        print(f"[stats] {args.emit_stats}")

    if args.emit_cell_depths:
        # `cells` is already in written-row order for the cell-major branch; for
        # the peak-major branch per_cell_tot came from the transposed matrix, so
        # it is in obs order either way.
        pd.DataFrame({"barcode": cells,
                      "n_frags": per_cell_tot.astype(np.int64)}
                     ).to_csv(args.emit_cell_depths, sep="\t", index=False)
        print(f"[depths] {args.emit_cell_depths}")

    print(f"[done] {n_cells_used} cells written for "
          f"{args.cell_type} × {args.condition}.")


if __name__ == "__main__":
    main()
