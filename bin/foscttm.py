#!/usr/bin/env python3
"""
Unified, tool-agnostic FOSCTTM scorer.

FOSCTTM = Fraction Of Samples Closer Than the True Match.
0 = perfect cross-modal alignment, 0.5 = random.

Scores any integration method that places both of a cell's modality-twins into one
shared space: FORGE/MOFA+, FORGE/MultiVI, MAESTRO (Seurat CCA), scGLUE.

Embeddings in, FOSCTTM out. Nothing here is specific to any one tool.

THE METRIC IS NOT REIMPLEMENTED. It is `scglue.metrics.foscttm` -- scGLUE's own
published function, and FOSCTTM is scGLUE's headline metric. Using a comparator's
implementation removes any suggestion we wrote a scorer that flatters FORGE.

Reporting discipline enforced here (R2 Major 1; see PeerReview/H2 PART B):
  * common N across every arm and condition, by subsampling the common cell set
  * >= 5 seeds, reported as mean +/- sd, never a single draw
  * BOTH directions (RNA->ATAC and ATAC->RNA); they are not identical
  * evaluable fraction: how many cells had BOTH twins embedded
  * the 1/N resolution floor, so a reader can see if a difference is resolvable

Usage
-----
Single embedding holding both twins (FORGE MOFA+/MultiVI, MAESTRO):
    foscttm.py --embedding Z.tsv --label forge_mofa --output-dir scores/

Two separate matrices (scGLUE encode_data), rows aligned by barcode file:
    foscttm.py --embedding-rna rna.npy  --barcodes-rna  rna_bcs.txt \
               --embedding-atac atac.npy --barcodes-atac atac_bcs.txt \
               --label scglue --output-dir scores/

MAESTRO (Seurat merge() suffixes duplicate cell names _1 / _2):
    foscttm.py --embedding pca.tsv --label maestro \
               --rna-pattern '^(.*)_1$' --atac-pattern '^(.*)_2$' --output-dir scores/
"""

import argparse
import json
import sys
import re
from pathlib import Path

import numpy as np


# ---------------------------------------------------------------------------
# The metric
# ---------------------------------------------------------------------------

def load_metric():
    """Return (foscttm_fn, provenance_string).

    Prefers scGLUE's published implementation. The fallback is a verbatim copy of
    that function, used only when scglue is not importable; it is loudly announced
    because 'we used the published metric' is part of the benchmark's defence.
    """
    try:
        import scglue
        from scglue.metrics import foscttm
        return foscttm, f"scglue.metrics.foscttm (scglue {scglue.__version__})"
    except ImportError:
        import scipy.spatial

        def foscttm(x, y, **kwargs):
            # Verbatim from scglue 0.5.2 scglue/metrics.py
            if x.shape != y.shape:
                raise ValueError("Shapes do not match!")
            d = scipy.spatial.distance_matrix(x, y, **kwargs)
            foscttm_x = (d < np.expand_dims(np.diag(d), axis=1)).mean(axis=1)
            foscttm_y = (d < np.expand_dims(np.diag(d), axis=0)).mean(axis=0)
            return foscttm_x, foscttm_y

        print("WARNING: scglue not importable -- using a VERBATIM COPY of "
              "scglue 0.5.2's foscttm. Prefer running this scorer inside the "
              "scglue environment.", file=sys.stderr)
        return foscttm, "VENDORED verbatim copy of scglue 0.5.2 foscttm"


# ---------------------------------------------------------------------------
# Input loading
# ---------------------------------------------------------------------------

def load_matrix(path, obsm_key=None, barcodes_path=None):
    """Load an embedding as (array, barcodes_or_None)."""
    path = Path(path)
    suf = path.suffix.lower()
    # Transparent compression: pandas reads .gz/.bz2/.xz/.zip directly, so a
    # gzipped table should dispatch on its INNER suffix. Arms naturally emit
    # compressed tables (the scGLUE arm writes X_glue_*.csv.gz), and rejecting
    # them on an outer ".gz" is a sharp edge, not a format limitation.
    if suf in (".gz", ".bz2", ".xz", ".zip"):
        suf = Path(path.stem).suffix.lower()

    if suf == ".npy":
        arr = np.load(path)
        bcs = None
    elif suf == ".npz":
        z = np.load(path, allow_pickle=True)
        key = obsm_key or ("embedding" if "embedding" in z else z.files[0])
        arr = z[key]
        bcs = np.asarray(z["barcodes"]).astype(str) if "barcodes" in z.files else None
    elif suf in (".h5ad", ".h5mu"):
        if obsm_key is None:
            raise SystemExit(f"--obsm-key is required for {suf} input")
        # READ obsm DIRECTLY WITH h5py -- never load the whole object.
        #
        # anndata.read_h5ad / mudata.read_h5mu materialise every layer. FORGE's
        # MultiVI output carries `multivi_accessibility` at 13,288 x 606,219
        # float32 = 32.2 GB DENSE, so a full read is OOM-killed: the process dies
        # with no traceback, and a caller that swallows the exit code records the
        # arm as simply unscored. That is exactly what happened to forge-multivi
        # on 2026-11-25. The embedding itself is (13,288 x 20).
        import h5py
        with h5py.File(path, "r") as f:
            if "obsm" not in f or obsm_key not in f["obsm"]:
                avail = list(f["obsm"].keys()) if "obsm" in f else []
                raise SystemExit(f"obsm key '{obsm_key}' not in {path}; "
                                 f"available: {avail}")
            arr = np.asarray(f["obsm"][obsm_key][:])
            obs = f["obs"]
            idx_key = obs.attrs.get("_index", "_index")
            if isinstance(idx_key, bytes):
                idx_key = idx_key.decode()
            if idx_key not in obs:
                raise SystemExit(f"{path}: no obs index dataset '{idx_key}'")
            bcs = np.array([x.decode() if isinstance(x, bytes) else str(x)
                            for x in obs[idx_key][:]])
    elif suf in (".tsv", ".txt", ".csv"):
        import pandas as pd
        sep = "," if suf == ".csv" else "\t"
        df = pd.read_csv(path, sep=sep, index_col=0)
        # An embedding table may ship metadata columns beside the coordinates --
        # the MAESTRO arm writes `tech` and `base_barcode` next to the PCs. Keep
        # only the numeric columns, and SAY which were dropped: silently coercing
        # would be the kind of quiet wrong answer this scorer exists to avoid.
        num = df.select_dtypes(include=[np.number])
        dropped = [c for c in df.columns if c not in num.columns]
        if dropped:
            print(f"  {path.name}: ignoring non-numeric column(s) {dropped}")
        if num.shape[1] == 0:
            raise SystemExit(f"{path}: no numeric columns to use as an embedding")
        arr = num.to_numpy(dtype=float)
        bcs = np.asarray(df.index).astype(str)
    else:
        raise SystemExit(f"Unsupported embedding format: {path}")

    if barcodes_path is not None:
        bcs = np.asarray([l.strip() for l in open(barcodes_path) if l.strip()]).astype(str)

    arr = np.asarray(arr, dtype=float)
    if bcs is not None and len(bcs) != arr.shape[0]:
        raise SystemExit(f"{path}: {arr.shape[0]} rows but {len(bcs)} barcodes")
    return arr, bcs


def split_twins(arr, bcs, rna_pattern, atac_pattern, tech_map=None, strip_regex=None):
    """Split one combined embedding into matched (rna, atac) matrices.

    Returns (X_rna, X_atac, base_barcodes, diagnostics).
    """
    if bcs is None:
        raise SystemExit("Combined embedding requires barcodes "
                         "(--barcodes, or an indexed .tsv/.h5ad)")

    rna_base, atac_base = {}, {}

    if tech_map is not None:
        strip = re.compile(strip_regex) if strip_regex else None
        # --strip-regex accepts BOTH conventions, because the flag's name and
        # its original implementation disagreed:
        #   * with a capture group -> group 1 is the base barcode, anchored at
        #     the start (the original behaviour; kept for compatibility)
        #   * with no capture group -> the matched text is REMOVED anywhere in
        #     the barcode, which is what "strip" means and what a natural
        #     pattern like '_[12]$' expects.
        # The original used re.match + group(1) unconditionally, so an
        # end-anchored groupless pattern silently matched nothing and every
        # twin lookup failed. Found running the MAESTRO arm, whose Seurat
        # merge() suffixes are exactly that shape.
        strip_has_group = bool(strip and strip.groups)
        for i, bc in enumerate(bcs):
            tech = tech_map.get(bc)
            if tech is None:
                continue
            base = bc
            if strip:
                if strip_has_group:
                    m = strip.match(bc)
                    if m:
                        base = m.group(1)
                else:
                    base = strip.sub("", bc)
            t = str(tech).strip().upper()
            if t in ("RNA", "GEX"):
                rna_base[base] = i
            elif t in ("ATAC", "PEAK", "PEAKS"):
                atac_base[base] = i
    else:
        rna_re = re.compile(rna_pattern)
        atac_re = re.compile(atac_pattern)
        for i, bc in enumerate(bcs):
            m = rna_re.match(bc)
            if m:
                rna_base[m.group(1)] = i
                continue
            m = atac_re.match(bc)
            if m:
                atac_base[m.group(1)] = i

    common = sorted(set(rna_base) & set(atac_base))
    if not common:
        knob = ("--strip-regex/--tech-column" if tech_map is not None
                else "--rna-pattern/--atac-pattern")
        ex_r = sorted(rna_base)[:2]
        ex_a = sorted(atac_base)[:2]
        raise SystemExit(
            f"No matched twins found. Check {knob}.\n"
            f"  raw barcodes   e.g. {list(bcs[:2])}\n"
            f"  RNA  bases ({len(rna_base)}) e.g. {ex_r}\n"
            f"  ATAC bases ({len(atac_base)}) e.g. {ex_a}\n"
            "  -> the two base sets do not intersect; the strip/pattern is "
            "probably not reducing both modalities to a common barcode.")

    ridx = [rna_base[b] for b in common]
    aidx = [atac_base[b] for b in common]
    diag = {
        "n_rna_embedded": len(rna_base),
        "n_atac_embedded": len(atac_base),
        "n_twin_pairs": len(common),
    }
    return arr[ridx], arr[aidx], np.asarray(common), diag


def align_separate(x, bx, y, by):
    """Align two separately-embedded matrices by shared base barcode."""
    if bx is None or by is None:
        if x.shape[0] != y.shape[0]:
            raise SystemExit("Separate embeddings without barcodes must have "
                             "identical row counts and order")
        return x, y, np.asarray([f"cell{i}" for i in range(x.shape[0])]), {
            "n_rna_embedded": x.shape[0], "n_atac_embedded": y.shape[0],
            "n_twin_pairs": x.shape[0]}
    xi = {b: i for i, b in enumerate(bx)}
    yi = {b: i for i, b in enumerate(by)}
    common = sorted(set(xi) & set(yi))
    if not common:
        raise SystemExit("No shared barcodes between the two embeddings")
    diag = {"n_rna_embedded": len(xi), "n_atac_embedded": len(yi),
            "n_twin_pairs": len(common)}
    return x[[xi[b] for b in common]], y[[yi[b] for b in common]], np.asarray(common), diag


# ---------------------------------------------------------------------------
# Scoring
# ---------------------------------------------------------------------------

def score(x, y, bases, n, seeds, seed_base, metric, restrict_to=None):
    """Subsample to common N over `seeds` draws; return per-seed records."""
    if restrict_to is not None:
        keep = np.isin(bases, np.asarray(list(restrict_to)))
        x, y, bases = x[keep], y[keep], bases[keep]
        if x.shape[0] == 0:
            raise SystemExit("No cells left after restricting to the common cell set")

    finite = np.isfinite(x).all(1) & np.isfinite(y).all(1)
    n_nonfinite = int((~finite).sum())
    x, y, bases = x[finite], y[finite], bases[finite]

    avail = x.shape[0]
    if n is None:
        n = avail
    if n > avail:
        raise SystemExit(f"--n {n} exceeds {avail} evaluable twin pairs")

    records = []
    for s in range(seeds):
        rng = np.random.default_rng(seed_base + s)
        idx = rng.choice(avail, n, replace=False) if n < avail else np.arange(avail)
        fx, fy = metric(x[idx], y[idx])
        records.append({
            "seed": int(seed_base + s),
            "foscttm_rna_to_atac": float(np.mean(fx)),
            "foscttm_atac_to_rna": float(np.mean(fy)),
            "foscttm_mean": float((np.mean(fx) + np.mean(fy)) / 2),
        })
    return records, n, avail, n_nonfinite


def main():
    p = argparse.ArgumentParser(
        description="Unified FOSCTTM scorer (wraps scglue.metrics.foscttm)",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter)

    g = p.add_argument_group("input: one combined embedding holding both twins")
    g.add_argument("--embedding")
    g.add_argument("--barcodes")
    g.add_argument("--obsm-key", help="required for .h5ad/.h5mu input")

    g2 = p.add_argument_group("input: two separate per-modality embeddings")
    g2.add_argument("--embedding-rna")
    g2.add_argument("--barcodes-rna")
    g2.add_argument("--embedding-atac")
    g2.add_argument("--barcodes-atac")
    # Two keys, one file: the PAIRED condition needs a cell's two per-modality
    # embeddings (X_MultiVI_expr / X_MultiVI_acc), which live in the same object.
    # With only a shared --obsm-key that case is inexpressible.
    g2.add_argument("--obsm-key-rna", help="obsm key for --embedding-rna; "
                                           "defaults to --obsm-key")
    g2.add_argument("--obsm-key-atac", help="obsm key for --embedding-atac; "
                                            "defaults to --obsm-key")

    g3 = p.add_argument_group("twin identification (combined input)")
    g3.add_argument("--rna-pattern", default=r"^(.*)_rna_only$",
                    help="regex; group 1 is the base barcode")
    g3.add_argument("--atac-pattern", default=r"^(.*)_atac_only$")
    g3.add_argument("--tech-metadata",
                    help="TSV indexed by barcode with a modality column "
                         "(MAESTRO: CombinedObj metadata)")
    g3.add_argument("--tech-column", default="tech")
    g3.add_argument("--strip-regex", help="regex whose group 1 is the base barcode, "
                                          "applied when using --tech-metadata")

    g4 = p.add_argument_group("scoring")
    g4.add_argument("--n", type=int, help="common N; default = all evaluable pairs")
    g4.add_argument("--seeds", type=int, default=5)
    g4.add_argument("--seed-base", type=int, default=0)
    g4.add_argument("--canonicalize-bases", action="store_true",
                    help="reduce base barcodes to the bare 10x form (drop a "
                         "'<sample>:' prefix and a '-<n>' GEM suffix) before "
                         "restricting/scoring. REQUIRED to score several arms on "
                         "one shared --common-cells list: the arms spell the same "
                         "cell differently (FORGE '10k_PBMC:AAAC...', comparators "
                         "'AAAC...-1'). Opt-in, so existing callers are unaffected.")
    g4.add_argument("--common-cells",
                    help="file of base barcodes defining the cross-arm common cell "
                         "set (the intersection). STRONGLY recommended.")
    g4.add_argument("--n-input-cells", type=int,
                    help="cells handed to the method, for the evaluable fraction")

    p.add_argument("--label", required=True, help="arm name, e.g. forge_multivi")
    p.add_argument("--output-dir", default=".")
    p.add_argument("--condition", default="trained_without_pairing",
                   help="training/eval condition; see H2 PART B 2x2")
    args = p.parse_args()

    metric, provenance = load_metric()

    if args.embedding:
        arr, bcs = load_matrix(args.embedding, args.obsm_key, args.barcodes)
        tech_map = None
        if args.tech_metadata:
            import pandas as pd
            tdf = pd.read_csv(args.tech_metadata, sep="\t", index_col=0)
            if args.tech_column not in tdf.columns:
                raise SystemExit(f"column '{args.tech_column}' not in "
                                 f"{args.tech_metadata}; have {list(tdf.columns)}")
            tech_map = tdf[args.tech_column].astype(str).to_dict()
        x, y, bases, diag = split_twins(arr, bcs, args.rna_pattern, args.atac_pattern,
                                        tech_map, args.strip_regex)
    elif args.embedding_rna and args.embedding_atac:
        xr, br = load_matrix(args.embedding_rna,
                             args.obsm_key_rna or args.obsm_key, args.barcodes_rna)
        xa, ba = load_matrix(args.embedding_atac,
                             args.obsm_key_atac or args.obsm_key, args.barcodes_atac)
        x, y, bases, diag = align_separate(xr, br, xa, ba)
    else:
        raise SystemExit("Provide --embedding, or both --embedding-rna and "
                         "--embedding-atac")

    if x.shape[1] != y.shape[1]:
        raise SystemExit(f"Embedding dims differ: RNA {x.shape[1]} vs ATAC {y.shape[1]} "
                         "-- FOSCTTM needs one shared space")

    if args.canonicalize_bases:
        canon = lambda b: re.sub(r"-\d+$", "", re.sub(r"^[^:]+:", "", str(b)))
        new_bases = np.asarray([canon(b) for b in bases])
        if len(set(new_bases)) != len(set(bases)):
            raise SystemExit(
                f"REFUSING: canonicalising base barcodes collapsed "
                f"{len(set(bases)):,} distinct cells into {len(set(new_bases)):,}. "
                "The stripped text carries real identity here (e.g. more than one "
                "sample), so scoring would silently merge different cells.")
        print(f"  canonicalised bases: {bases[0]!r} -> {new_bases[0]!r}")
        bases = new_bases

    restrict = None
    if args.common_cells:
        restrict = {l.strip() for l in open(args.common_cells) if l.strip()}
        overlap = len(set(bases) & restrict)
        if overlap == 0:
            raise SystemExit(
                f"REFUSING: --common-cells shares NO barcode with this arm's "
                f"{len(set(bases)):,} bases (e.g. {list(bases[:2])} vs "
                f"{sorted(restrict)[:2]}). Restricting would drop every cell. "
                "This is almost always a barcode-spelling mismatch -- try "
                "--canonicalize-bases.")
        print(f"  common-cells overlap: {overlap:,} / {len(restrict):,} requested")

    records, n_scored, n_avail, n_nonfinite = score(
        x, y, bases, args.n, args.seeds, args.seed_base, metric, restrict)

    means = {k: float(np.mean([r[k] for r in records]))
             for k in ("foscttm_rna_to_atac", "foscttm_atac_to_rna", "foscttm_mean")}
    sds = {k + "_sd": float(np.std([r[k] for r in records], ddof=1)) if len(records) > 1
           else 0.0
           for k in ("foscttm_rna_to_atac", "foscttm_atac_to_rna", "foscttm_mean")}

    denom = args.n_input_cells if args.n_input_cells else diag["n_twin_pairs"]
    result = {
        "label": args.label,
        "condition": args.condition,
        "metric_provenance": provenance,
        "n_scored": int(n_scored),
        "resolution_floor": 1.0 / n_scored,
        "n_evaluable_pairs": int(n_avail),
        "n_input_cells": denom,
        "evaluable_fraction": float(n_avail) / denom if denom else None,
        "n_nonfinite_pairs_dropped": n_nonfinite,
        "latent_dim": int(x.shape[1]),
        "seeds": args.seeds,
        **diag, **means, **sds,
        "per_seed": records,
    }

    out = Path(args.output_dir)
    out.mkdir(parents=True, exist_ok=True)
    stem = f"foscttm_{args.label}_{args.condition}"
    (out / f"{stem}.json").write_text(json.dumps(result, indent=2))
    with open(out / f"{stem}.tsv", "w") as fh:
        fh.write("label\tcondition\tseed\trna_to_atac\tatac_to_rna\tmean\tn_scored\n")
        for r in records:
            fh.write(f"{args.label}\t{args.condition}\t{r['seed']}\t"
                     f"{r['foscttm_rna_to_atac']:.6f}\t{r['foscttm_atac_to_rna']:.6f}\t"
                     f"{r['foscttm_mean']:.6f}\t{n_scored}\n")

    print(f"\n{'='*70}\nFOSCTTM -- {args.label} [{args.condition}]\n{'='*70}")
    print(f"  metric            : {provenance}")
    print(f"  N scored          : {n_scored}   (resolution floor 1/N = {1.0/n_scored:.6f})")
    print(f"  evaluable pairs   : {n_avail} / {denom}"
          f"  ({100.0*n_avail/denom:.1f}%)" if denom else "")
    if n_nonfinite:
        print(f"  dropped non-finite: {n_nonfinite}")
    print(f"  latent dim        : {x.shape[1]}    seeds: {args.seeds}")
    print(f"  RNA->ATAC         : {means['foscttm_rna_to_atac']:.6f} "
          f"+/- {sds['foscttm_rna_to_atac_sd']:.6f}")
    print(f"  ATAC->RNA         : {means['foscttm_atac_to_rna']:.6f} "
          f"+/- {sds['foscttm_atac_to_rna_sd']:.6f}")
    print(f"  MEAN              : {means['foscttm_mean']:.6f} "
          f"+/- {sds['foscttm_mean_sd']:.6f}")
    if means["foscttm_mean"] < 1.0 / n_scored:
        print("  NOTE: below the 1/N resolution floor -- not distinguishable from 0 "
              "at this N. Increase N to resolve; do NOT change task difficulty.")
    print(f"\n  wrote {out/stem}.json and .tsv")


if __name__ == "__main__":
    main()
