#!/usr/bin/env python3
"""
Plan (and report) cell-count matching for per-CT × condition Cicero.

Two jobs, one of which always runs:

  1. REPORT (always).  For every cell type, how many cells does each condition
     arm contribute, and how lopsided is that?  Arm-size asymmetry is not
     cosmetic: at the scale seen in AD_Mm_10X_r5 it moves the fraction of
     differential arcs assigned to the smaller arm by up to 0.29, which is far
     above Cicero's own run-to-run noise on identical input (<=0.005).  The
     report is emitted whether or not matching is switched on, so a default run
     still tells the user what it is exposed to.

  2. PLAN (only with --apply-cell-matching).  Set every arm of a cell type to
     N = min(arm sizes), which `make_cicero_triplets_per_ct.py
     --downsample-cells-to N` then realises by sampling barcodes without
     replacement.  The limiting arm is left untouched by construction.

Output is one TSV row per (cell_type, condition) — the same granularity as the
Cicero strata channel, so Nextflow can use it directly as the stratum list.

`n_target` is 0 when matching is off; downstream that means "no downsampling",
so the published plan is an honest record of what the run actually did rather
than of what it could have done.
"""

import argparse
import sys

import pandas as pd


def parse_args():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--annotation-csv", required=True,
                   help="ct_annotation_v2.csv (barcode, condition, cell_type_v2)")
    p.add_argument("--out", required=True, help="plan TSV")
    p.add_argument("--cell-type-col", default="cell_type_v2")
    p.add_argument("--condition-col", default="condition")
    p.add_argument("--exclude-label", default="EXCLUDED",
                   help="cell-type label that BUILD_CT_ANNOTATION uses for CTs "
                        "below the global abundance floor (default EXCLUDED)")
    p.add_argument("--apply-cell-matching", action="store_true",
                   help="emit a real n_target. Without this the run is a report.")
    p.add_argument("--cell-types", default=None,
                   help="comma-separated allowlist of cell types to RUN at all. "
                        "Omitted or empty = every cell type in the annotation "
                        "(the default). Cell types may contain spaces; they may "
                        "not contain commas.")
    p.add_argument("--match-cell-types", default=None,
                   help="comma-separated allowlist of cell types that cell-count "
                        "matching is APPLIED to. Omitted or empty = all of them "
                        "(the default). Only meaningful with "
                        "--apply-cell-matching. Cell types outside this list "
                        "still run, unmatched, at their full cell counts — use "
                        "it to leave near-balanced cell types alone rather than "
                        "spending their cells correcting a bias they do not have.")
    p.add_argument("--min-cells-per-stratum", type=int, default=250,
                   help="Cicero's per-stratum floor, applied AFTER matching. Used "
                        "here only to flag strata that will drop below it once "
                        "matched (they exit 77 and are skipped).")
    p.add_argument("--warn-ratio", type=float, default=2.0,
                   help="log a warning for any cell type whose max/min arm ratio "
                        "reaches this (default 2.0).")
    return p.parse_args()


def main():
    args = parse_args()

    ann = pd.read_csv(args.annotation_csv, dtype=str)
    for col in (args.cell_type_col, args.condition_col):
        if col not in ann.columns:
            sys.exit(f"ERROR: {args.annotation_csv} has no column '{col}'; "
                     f"got {list(ann.columns)}")

    ann = ann[ann[args.cell_type_col] != args.exclude_label]
    if ann.empty:
        sys.exit(f"ERROR: no strata left after dropping '{args.exclude_label}'")

    available = sorted(ann[args.cell_type_col].unique())

    def parse_list(raw):
        """Empty / unset / the literal 'all' all mean 'every available type'."""
        if raw is None:
            return None
        items = [x.strip() for x in raw.split(",") if x.strip()]
        if not items or [i.lower() for i in items] == ["all"]:
            return None
        return items

    run_list   = parse_list(args.cell_types)
    match_list = parse_list(args.match_cell_types)

    for label, lst in (("--cell-types", run_list),
                       ("--match-cell-types", match_list)):
        if lst is None:
            continue
        unknown = [c for c in lst if c not in available]
        if unknown:
            sys.exit(f"ERROR: {label} names cell type(s) not in "
                     f"{args.annotation_csv}: {unknown}\n"
                     f"       available: {available}")

    # --- run allowlist: drop whole cell types before any sizing happens ------
    if run_list is not None:
        ann = ann[ann[args.cell_type_col].isin(run_list)]
        if ann.empty:
            sys.exit("ERROR: --cell-types left no strata to run")
        print(f"[plan] cell-type allowlist: running {len(run_list)} of "
              f"{len(available)} cell types — {', '.join(run_list)}")

    sizes = (ann.groupby([args.cell_type_col, args.condition_col])
                .size().rename("n_cells").reset_index())
    sizes.columns = ["cell_type", "condition", "n_cells"]

    rows = []
    for ct, grp in sizes.groupby("cell_type", sort=True):
        n_min = int(grp.n_cells.min())
        n_max = int(grp.n_cells.max())
        limiting = grp.loc[grp.n_cells.idxmin(), "condition"]
        ratio = (n_max / n_min) if n_min else float("nan")
        # Matching is applied per cell type: globally enabled AND this cell type
        # is on the match allowlist (None = all of them).
        matched = bool(args.apply_cell_matching and
                       (match_list is None or ct in match_list))
        for _, r in grp.sort_values("condition").iterrows():
            rows.append({
                "cell_type": ct,
                "condition": r.condition,
                "n_cells": int(r.n_cells),
                # 0 = no downsampling. See module docstring.
                "n_target": n_min if matched else 0,
                "n_conditions": int(len(grp)),
                "limiting_condition": limiting,
                "imbalance_ratio": round(ratio, 4),
                "cell_matching": matched,
                # a stratum can clear the floor on its full count and then drop
                # below it once matched; that is a skip, and it has to be
                # visible here rather than show up downstream as a missing CT
                "below_floor_after_match": bool(matched and
                                                n_min < args.min_cells_per_stratum),
                "flagged_imbalance": bool(ratio >= args.warn_ratio),
            })

    plan = pd.DataFrame(rows)
    plan.to_csv(args.out, sep="\t", index=False)

    # ── human-readable report (lands in .command.log and the Nextflow console) ─
    if args.apply_cell_matching:
        scope = "ALL cell types" if match_list is None else \
                f"{len(match_list)} of {plan.cell_type.nunique()} cell types"
        mode = f"APPLYING cell-count matching to {scope}"
    else:
        mode = "REPORT ONLY (cicero_per_ct.match_cell_counts = false)"
    print(f"[plan] {mode}")
    print(f"[plan] {plan.cell_type.nunique()} cell types × "
          f"{plan.condition.nunique()} conditions")
    wide = plan.pivot(index="cell_type", columns="condition", values="n_cells")
    wide["ratio"] = plan.groupby("cell_type").imbalance_ratio.first()
    wide["n_target"] = plan.groupby("cell_type").n_target.first()
    print(wide.sort_values("ratio", ascending=False).to_string())

    flagged = plan[plan.flagged_imbalance].cell_type.unique()
    if len(flagged):
        print(f"\n[WARN] {len(flagged)} cell type(s) have a condition arm-size "
              f"ratio >= {args.warn_ratio}:")
        for ct in flagged:
            g = plan[plan.cell_type == ct]
            print("[WARN]   {:<20s} {:<8s}  ratio {:.2f}".format(
                ct, " / ".join(f"{r.condition}={r.n_cells}" for r in g.itertuples()),
                g.imbalance_ratio.iloc[0]))
        if not args.apply_cell_matching:
            print("[WARN] Cicero builds more co-accessibility links from more cells, "
                  "so an asymmetric stratum reports more links for the larger arm "
                  "for reasons that are not biological. Set "
                  "params.cicero_per_ct.match_cell_counts = true to downsample "
                  "every arm to its cell type's smallest.")

    # A lopsided cell type the user deliberately left off the match allowlist is
    # a choice, not a mistake — but it should be stated, not inferred.
    if args.apply_cell_matching:
        skipped = plan[plan.flagged_imbalance & ~plan.cell_matching].cell_type.unique()
        if len(skipped):
            print(f"\n[WARN] {len(skipped)} cell type(s) are imbalanced at "
                  f">= {args.warn_ratio} but are NOT on --match-cell-types, so they "
                  f"run UNMATCHED at full cell counts: {', '.join(skipped)}")

    dropped = plan[plan.below_floor_after_match].cell_type.unique()
    if len(dropped):
        print(f"\n[WARN] {len(dropped)} cell type(s) clear the "
              f"{args.min_cells_per_stratum}-cell floor unmatched but fall below it "
              f"once matched, and will be SKIPPED: {', '.join(dropped)}")

    print(f"\n[done] {args.out}")


if __name__ == "__main__":
    main()
