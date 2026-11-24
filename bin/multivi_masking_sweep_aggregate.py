#!/usr/bin/env python
"""
Aggregate per-fit MultiVI masking-sweep outputs into the canonical results.

Reads every `fit_frac*_seed*_rna.csv`, `fit_frac*_seed*_atac.csv`, and
`fit_frac*_seed*_integration.json` under --inputs (glob), then emits:
  <output_dir>/masking_sweep_results.csv
  <output_dir>/masking_sweep_summary.json
  <output_dir>/masking_degradation_curves.pdf
  <output_dir>/masking_celltype_{rna,atac}.pdf  (if cell_type present)
  <output_dir>/masking_integration_quality.pdf
"""

import argparse
import glob
import json
import os
import sys
import warnings

import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from multivi_masking_sweep import (
    EVALUABLE_FLOOR,
    extract_ceiling,
    plot_celltype_breakdown,
    plot_degradation_curves,
    plot_integration_quality,
    summarise_fits,
)

warnings.filterwarnings("ignore", category=FutureWarning)
warnings.filterwarnings("ignore", category=UserWarning)


def parse_args():
    p = argparse.ArgumentParser(description="Aggregate per-fit masking-sweep outputs")
    p.add_argument("--inputs", required=True, help="Glob for per-fit files, e.g. 'fits/*'")
    p.add_argument("--output_dir", default="masking_sweep", help="Output directory")
    return p.parse_args()


def main():
    args = parse_args()
    os.makedirs(args.output_dir, exist_ok=True)

    rna_files = sorted(glob.glob(os.path.join(args.inputs, "fit_*_rna.csv")))
    atac_files = sorted(glob.glob(os.path.join(args.inputs, "fit_*_atac.csv")))
    int_files = sorted(glob.glob(os.path.join(args.inputs, "fit_*_integration.json")))

    if not rna_files or not atac_files or not int_files:
        raise SystemExit(
            f"No fit outputs found under {args.inputs}. "
            f"Expected fit_*_rna.csv / fit_*_atac.csv / fit_*_integration.json. "
            f"Got rna={len(rna_files)} atac={len(atac_files)} int={len(int_files)}"
        )

    print(f"Aggregating {len(rna_files)} RNA, {len(atac_files)} ATAC, {len(int_files)} integration files")

    all_metric_dfs = []
    for f in rna_files + atac_files:
        all_metric_dfs.append(pd.read_csv(f))
    all_results_df = pd.concat(all_metric_dfs, ignore_index=True)

    integration_metrics = []
    for f in int_files:
        with open(f) as fh:
            integration_metrics.append(json.load(fh))

    fractions = sorted({float(r["fraction"]) for r in integration_metrics})
    seeds = sorted({int(r["seed"]) for r in integration_metrics})

    results_csv = os.path.join(args.output_dir, "masking_sweep_results.csv")
    all_results_df.to_csv(results_csv, index=False)

    # Per-(modality, fraction, metric): per-seed medians, their mean and SD,
    # and the evaluable fraction. This is the table the figure is drawn from
    # and the one the manuscript should quote -- a median with no spread and no
    # denominator is what reviewer comment #5 objected to.
    fit_summary = summarise_fits(all_results_df, integration_metrics)
    summary_csv = os.path.join(args.output_dir, "masking_sweep_metric_summary.csv")
    fit_summary.to_csv(summary_csv, index=False)

    summary = {
        "fractions": fractions,
        "seeds": seeds,
        "aggregation": {
            "unit": "per-cell metric -> median over cells within a seed -> "
                    "mean +/- SD across seeds",
            "error_bar": "SD of the per-seed medians (seed-level, ddof=1); "
                         "null when only one seed is present",
            "evaluable_floor": EVALUABLE_FLOOR,
            "statistic": {
                "expression": "per-cell Spearman rho across all genes",
                "accessibility": "per-cell AUPRC vs ground truth binarised at >0, "
                                 "reported beside per-cell prevalence",
                "pooled": "additionally reported per fit over all (cell, feature) "
                          "entries -- the only form comparable to published "
                          "MultiVI values",
            },
            "pearson_used": False,
        },
        "metrics": json.loads(fit_summary.to_json(orient="records")),
    }

    # Surface anything that must not be read as a score.
    flagged = fit_summary[fit_summary["below_evaluable_floor"]]
    summary["below_evaluable_floor"] = json.loads(
        flagged[["modality", "fraction", "metric", "min_frac_evaluable"]]
        .to_json(orient="records")
    )
    single_seed = fit_summary[fit_summary["n_seeds"] < 2]
    summary["no_spread_estimable"] = json.loads(
        single_seed[["modality", "fraction", "metric", "n_seeds"]]
        .to_json(orient="records")
    )

    summary["integration"] = integration_metrics

    summary_path = os.path.join(args.output_dir, "masking_sweep_summary.json")
    with open(summary_path, "w") as f:
        json.dump(summary, f, indent=2)

    if len(flagged):
        print(f"\n  NOTE: {len(flagged)} (modality, fraction, metric) points fall "
              f"below the {EVALUABLE_FLOOR:.0%} evaluable floor and are drawn "
              f"hollow -- they are not scores:")
        for _, r in flagged.iterrows():
            print(f"    {r['modality']:4s} frac={r['fraction']:.2f} "
                  f"{r['metric']:22s} evaluable={r['min_frac_evaluable']:.3f}")

    print("\nGenerating plots...")
    ceiling = extract_ceiling(integration_metrics)
    if ceiling:
        print(f"  paired self-reconstruction ceiling (n={ceiling['n_seeds']} seeds): "
              f"RNA rho={ceiling['rna_spearman_r']:.3f}, "
              f"ATAC AUPRC={ceiling['atac_auprc']:.3f} "
              f"-- drawn as a reference line, NOT an x-axis point")
    plot_degradation_curves(all_results_df, args.output_dir, summary=fit_summary,
                            ceiling=ceiling)
    if "cell_type" in all_results_df.columns:
        plot_celltype_breakdown(all_results_df, args.output_dir)
    plot_integration_quality(integration_metrics, args.output_dir)

    print(f"\nAggregation complete. Outputs in {args.output_dir}/")


if __name__ == "__main__":
    main()
