#!/usr/bin/env python3
"""
Collapse a cell type's per-arm Cicero distance parameters into one shared value.

WHY THIS EXISTS
---------------
`cicero_estimate_dp.R` calls `estimate_distance_parameter(sample_num = N)`,
which averages over N randomly sampled genomic windows, unseeded. Each
condition arm therefore draws its own distance parameter independently.

That draw lands directly on the readout. Measured on AD_Mm_10X_r5 Immune, two
runs over byte-identical triplets produced:

    run A   TG 0.2499   WT 0.2860   (WT/TG 1.144)
    run B   TG 0.2604   WT 0.2626   (WT/TG 1.008)

A higher distance parameter penalises distal links, so run A's WT arm reported
8.6% fewer arcs than run B's for no reason but the draw, moving the
TG-gain fraction 0.4413 -> 0.4177.

When arms are cell-count matched (and optionally depth matched) they have been
deliberately equalised, so handing each one an independently drawn distance
parameter re-introduces exactly the kind of arm-level asymmetry the matching
exists to remove. Sharing one value makes the two arms differ only in the
biology and in Cicero's own within-arm noise.

COMBINATION RULE
----------------
Arithmetic mean of the per-arm values. It is symmetric, so neither arm is
privileged, and each per-arm value is itself already a mean over sampled
windows, so this is a mean over the union of both arms' draws with equal weight
per arm. It does NOT reduce the shared value's own sampling error -- it removes
the *difference between arms*, which is the term that biases the readout.

This is applied only to cell types that were actually matched; unmatched cell
types keep their own per-arm estimate.
"""

import argparse
import sys


def parse_args():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--cell-type", required=True)
    p.add_argument("--labels", required=True,
                   help="comma-separated arm labels, in the same order as --dp-files")
    p.add_argument("--dp-files", required=True, nargs="+",
                   help="one distance_parameter.txt per arm")
    p.add_argument("--out", required=True, help="shared distance parameter, one float")
    p.add_argument("--summary", default=None, help="provenance TSV")
    return p.parse_args()


def main():
    args = parse_args()

    labels = [x.strip() for x in args.labels.split(",") if x.strip()]
    if len(labels) != len(args.dp_files):
        sys.exit(f"ERROR: {len(labels)} labels but {len(args.dp_files)} dp files")
    if len(args.dp_files) < 2:
        sys.exit("ERROR: sharing a distance parameter needs at least two arms")

    values = []
    for label, path in zip(labels, args.dp_files):
        with open(path) as fh:
            raw = fh.read().strip()
        try:
            values.append(float(raw))
        except ValueError:
            sys.exit(f"ERROR: {path} ({label}) does not contain a number: {raw!r}")

    shared = sum(values) / len(values)

    # Match cicero_estimate_dp.R's own `%.15g` so the two are interchangeable.
    with open(args.out, "w") as fh:
        fh.write(f"{shared:.15g}\n")

    lo, hi = min(values), max(values)
    ratio = (hi / lo) if lo else float("nan")

    print(f"[shared-dp] {args.cell_type}")
    for label, v in zip(labels, values):
        print(f"  {label:<12s} {v:.10f}  ({(v / shared - 1) * 100:+.2f}% vs shared)")
    print(f"  shared       {shared:.10f}   (max/min across arms was {ratio:.4f})")

    if args.summary:
        cols = ["cell_type"] + [f"dp_{l}" for l in labels] + \
               ["dp_shared", "dp_ratio_max_over_min", "n_arms"]
        vals = [args.cell_type] + [f"{v:.15g}" for v in values] + \
               [f"{shared:.15g}", f"{ratio:.6f}", str(len(values))]
        with open(args.summary, "w") as fh:
            fh.write("\t".join(cols) + "\n")
            fh.write("\t".join(vals) + "\n")
        print(f"[summary] {args.summary}")


if __name__ == "__main__":
    main()
