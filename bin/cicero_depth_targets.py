#!/usr/bin/env python3
"""
Rank-matched per-cell coverage targets for one cell type's two condition arms.

Both arms must ALREADY be cell-matched to the same N (CICERO_TRIPLETS_PER_CT
with --downsample-cells-to, planned by cicero_match_plan.py). A scalar depth cap
is the wrong instrument here: when one arm is systematically deeper, capping
every cell at the shallower arm's median collapses that arm toward a point mass
at the cap while leaving the other untouched — a fresh artifact pointing the
opposite way from the one being corrected.

Rank matching instead:

    sort arm A ascending by depth -> a_1 .. a_N
    sort arm B ascending by depth -> b_1 .. b_N
    target for both rank-i cells = min(a_i, b_i)

After thinning, the two arms' depth multisets are identical BY CONSTRUCTION,
only thinning ever happens (never padding), and within-arm depth variation
survives.

Input  : two TSVs (barcode, n_frags) from `make_cicero_triplets_per_ct.py
         --emit-cell-depths`, taken from the cell-matched pass.
Output : two TSVs (barcode, target) for `--depth-targets`, plus a one-row
         summary TSV of what the matching did.

Provenance: validated as H4 T6 (`t6_depth_targets.py`); this is that script,
unchanged in logic, installed into the pipeline.
"""

import argparse
import sys

import numpy as np
import pandas as pd


def parse_args():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--depths-a", required=True, help="TSV (barcode, n_frags), arm A")
    p.add_argument("--depths-b", required=True, help="TSV (barcode, n_frags), arm B")
    p.add_argument("--label-a", default="A")
    p.add_argument("--label-b", default="B")
    p.add_argument("--out-a", required=True, help="targets TSV for arm A")
    p.add_argument("--out-b", required=True, help="targets TSV for arm B")
    p.add_argument("--summary", default=None, help="one-row summary TSV")
    p.add_argument("--cell-type", default="")
    p.add_argument("--draw", type=int, default=0)
    p.add_argument("--seed", type=int, default=0)
    return p.parse_args()


def load(path):
    df = pd.read_csv(path, sep="\t", dtype={"barcode": str})
    if not {"barcode", "n_frags"} <= set(df.columns):
        sys.exit(f"ERROR: {path} needs columns (barcode, n_frags); got {list(df.columns)}")
    df["n_frags"] = df["n_frags"].astype(np.int64)
    # (n_frags, barcode) so ties resolve deterministically regardless of input order
    return df.sort_values(["n_frags", "barcode"], kind="mergesort").reset_index(drop=True)


def q(v):
    return (float(np.median(v)), float(np.percentile(v, 25)), float(np.percentile(v, 75)))


def main():
    args = parse_args()

    a = load(args.depths_a)
    b = load(args.depths_b)

    if len(a) != len(b):
        sys.exit(f"ERROR: arms are not cell-matched — {args.label_a} has {len(a)} cells, "
                 f"{args.label_b} has {len(b)}. Rank matching requires equal N; run the "
                 f"cell-matching pass first.")

    n = len(a)
    tgt = np.minimum(a["n_frags"].to_numpy(), b["n_frags"].to_numpy())

    pd.DataFrame({"barcode": a["barcode"], "target": tgt}).to_csv(
        args.out_a, sep="\t", index=False)
    pd.DataFrame({"barcode": b["barcode"], "target": tgt}).to_csv(
        args.out_b, sep="\t", index=False)

    med_a, q25_a, q75_a = q(a["n_frags"])
    med_b, q25_b, q75_b = q(b["n_frags"])
    med_t, q25_t, q75_t = q(tgt)

    row = {
        "cell_type": args.cell_type, "draw": args.draw, "seed": args.seed,
        "n_cells": n,
        f"median_pre_{args.label_a}": med_a, f"q25_pre_{args.label_a}": q25_a,
        f"q75_pre_{args.label_a}": q75_a,
        f"median_pre_{args.label_b}": med_b, f"q25_pre_{args.label_b}": q25_b,
        f"q75_pre_{args.label_b}": q75_b,
        "median_post": med_t, "q25_post": q25_t, "q75_post": q75_t,
        "depth_ratio_pre": (med_b / med_a) if med_a else float("nan"),
        f"total_frags_pre_{args.label_a}": int(a["n_frags"].sum()),
        f"total_frags_pre_{args.label_b}": int(b["n_frags"].sum()),
        "total_frags_post": int(tgt.sum()) * 1,
        f"n_thinned_{args.label_a}": int((a["n_frags"].to_numpy() > tgt).sum()),
        f"n_thinned_{args.label_b}": int((b["n_frags"].to_numpy() > tgt).sum()),
        f"frac_frags_kept_{args.label_a}": float(tgt.sum() / a["n_frags"].sum()),
        f"frac_frags_kept_{args.label_b}": float(tgt.sum() / b["n_frags"].sum()),
    }

    print(f"[rank-match] {args.cell_type} draw {args.draw}: N={n}")
    print(f"  {args.label_a} median {med_a:.1f} (q25 {q25_a:.1f} / q75 {q75_a:.1f}), "
          f"{row[f'n_thinned_{args.label_a}']} cells thinned, "
          f"{row[f'frac_frags_kept_{args.label_a}']:.4f} of fragments kept")
    print(f"  {args.label_b} median {med_b:.1f} (q25 {q25_b:.1f} / q75 {q75_b:.1f}), "
          f"{row[f'n_thinned_{args.label_b}']} cells thinned, "
          f"{row[f'frac_frags_kept_{args.label_b}']:.4f} of fragments kept")
    print(f"  post-match median {med_t:.1f} (q25 {q25_t:.1f} / q75 {q75_t:.1f}) in BOTH arms")

    if args.summary:
        pd.DataFrame([row]).to_csv(args.summary, sep="\t", index=False)
        print(f"[summary] {args.summary}")


if __name__ == "__main__":
    main()
