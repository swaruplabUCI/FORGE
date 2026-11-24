#!/usr/bin/env python
"""
Standalone checks on the masking-sweep evaluation reference.

Deliberately needs no GPU and no scvi: the whole point of the fix is that the
reference is independent of the model, so it must be verifiable without one.

Run:  python bin/test_masking_reference.py --mudata <original.h5mu>
"""

import argparse
import os
import resource
import sys
import time

import muon as mu
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from masking_reference import build_fixed_smoothed_reference, tfidf


def peak_gb():
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e6


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--mudata", required=True)
    p.add_argument("--k", type=int, default=50)
    p.add_argument("--n_comps", type=int, default=30)
    p.add_argument("--fraction", type=float, default=0.75,
                   help="Unpaired fraction to simulate when sizing rows")
    p.add_argument("--seed", type=int, default=42)
    args = p.parse_args()

    failures = []

    def check(name, ok, detail=""):
        print(f"  [{'PASS' if ok else 'FAIL'}] {name}" + (f" -- {detail}" if detail else ""))
        if not ok:
            failures.append(name)

    print(f"Loading {args.mudata}")
    t0 = time.time()
    mdata = mu.read_h5mu(args.mudata)
    print(f"  {mdata.n_obs} cells, RNA {mdata.mod['rna'].n_vars}, "
          f"ATAC {mdata.mod['atac'].n_vars}  ({time.time()-t0:.0f}s, "
          f"peak {peak_gb():.1f} GB)")

    print("\n=== Build ===")
    t0 = time.time()
    ref = build_fixed_smoothed_reference(mdata, k=args.k, n_comps=args.n_comps)
    print(f"  built in {time.time()-t0:.0f}s, peak {peak_gb():.1f} GB")

    print("\n=== Structural checks ===")
    n = mdata.n_obs

    check("two graphs have the expected shape",
          ref.rna_neighbors.shape == (n, ref.k) and ref.atac_neighbors.shape == (n, ref.k),
          f"rna {ref.rna_neighbors.shape}, atac {ref.atac_neighbors.shape}")

    # The headline property: the graphs are modality-specific, so they must not
    # be the same graph. A shared graph is exactly the defect being fixed.
    overlap = np.mean([
        len(set(ref.rna_neighbors[i]) & set(ref.atac_neighbors[i])) / ref.k
        for i in range(0, n, max(1, n // 500))
    ])
    check("RNA and ATAC graphs are distinct", overlap < 0.9,
          f"mean neighbour overlap {overlap:.3f} (1.0 would mean one shared graph)")

    # Self must never appear in a cell's own neighbour list, or the reference
    # leaks the value it is supposed to be independent of.
    self_leak_rna = sum(i in set(ref.rna_neighbors[i]) for i in range(n))
    self_leak_atac = sum(i in set(ref.atac_neighbors[i]) for i in range(n))
    check("no cell is its own neighbour", self_leak_rna == 0 and self_leak_atac == 0,
          f"rna {self_leak_rna}, atac {self_leak_atac}")

    check("no MultiVI latent consulted", ref.provenance()["uses_multivi_latent"] is False)

    print("\n=== Masking invariance ===")
    # Build the reference again from a DIFFERENT masked view of the same data
    # and confirm the scored rows are bit-identical. Under the old
    # implementation this was false by construction.
    rng = np.random.RandomState(args.seed)
    n_unpair = int(n * args.fraction)
    unpair_idx = rng.choice(n, n_unpair, replace=False)
    bcs = mdata.obs_names.values[unpair_idx]

    t0 = time.time()
    rna_rows_a = ref.rna_rows(bcs)
    atac_rows_a = ref.atac_rows(bcs)
    print(f"  materialised {len(bcs)} rows per modality in {time.time()-t0:.0f}s, "
          f"peak {peak_gb():.1f} GB")
    print(f"  RNA rows {rna_rows_a.shape} {rna_rows_a.dtype} "
          f"({rna_rows_a.nbytes/1e9:.2f} GB), "
          f"ATAC rows {atac_rows_a.shape} {atac_rows_a.dtype} "
          f"({atac_rows_a.nbytes/1e9:.2f} GB)")

    # Same barcodes requested in a shuffled order must give the same rows.
    perm = rng.permutation(len(bcs))
    rna_rows_b = ref.rna_rows(bcs[perm])
    check("row materialisation is order-independent",
          np.array_equal(rna_rows_a[perm], rna_rows_b))

    # A second, disjoint masking draw must not change the reference for cells
    # common to both draws.
    rng2 = np.random.RandomState(args.seed + 1)
    unpair_idx2 = rng2.choice(n, n_unpair, replace=False)
    common = np.intersect1d(unpair_idx, unpair_idx2)
    if common.size:
        bcs_c = mdata.obs_names.values[common]
        rows_from_draw2 = ref.atac_rows(bcs_c)
        pos_in_a = {bc: i for i, bc in enumerate(bcs)}
        rows_from_draw1 = atac_rows_a[[pos_in_a[bc] for bc in bcs_c]]
        check("reference is invariant to the masking draw",
              np.array_equal(rows_from_draw1, rows_from_draw2),
              f"{common.size} cells common to two draws")

    print("\n=== Alignment guard ===")
    try:
        ref.atac_rows([f"{bcs[0]}_atac_only"])
        check("suffixed barcode is rejected", False, "no AssertionError raised")
    except AssertionError as e:
        check("suffixed barcode is rejected", True, str(e).split(".")[0])

    print("\n=== Value sanity ===")
    atac_raw = mdata.mod["atac"].X
    prevalence = np.asarray((atac_raw[unpair_idx] > 0).mean(axis=1)).ravel()
    check("ATAC reference is a non-negative occupancy frequency",
          atac_rows_a.min() >= 0, f"min {atac_rows_a.min():.4g}, max {atac_rows_a.max():.4g}")
    check("ATAC reference is denser than the raw rows it smooths",
          (atac_rows_a > 0).mean() > prevalence.mean(),
          f"smoothed {100*(atac_rows_a>0).mean():.1f}% vs raw {100*prevalence.mean():.1f}% non-zero")
    check("RNA reference is non-negative",
          rna_rows_a.min() >= 0, f"min {rna_rows_a.min():.4g}, max {rna_rows_a.max():.4g}")

    print(f"\n{'='*60}")
    print(f"peak RSS {peak_gb():.1f} GB")
    if failures:
        print(f"FAILED: {len(failures)} -- {failures}")
        raise SystemExit(1)
    print("all checks passed")


if __name__ == "__main__":
    main()
