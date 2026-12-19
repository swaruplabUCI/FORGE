"""Attach per-cell annotation (cell_metadata_for_pycistopic.safe.tsv) to a CistopicObject.

Shared by run_pycistopic_merge_objects.py and run_pycistopic_finalize_lda.py.

After the per-group merge, cistopic cell names are "<barcode>-<sample_id>" (split_pattern "-"); the metadata
file is indexed by the raw barcode with a separate sample_id column. Keying the metadata on the raw barcode
matched 0 cells in multi-sample runs (AD_Mm_10X_r5: 0 / 39,061), so no cell-type column reached cell_data and
FINALIZE_LDA silently skipped the cell-type DARs. Raw barcodes are also not unique across samples (950
duplicates in AD_Mm_10X_r5), so the compound key is required, not just convenient.
"""
import pandas as pd


def _key_candidates(meta):
    bc = (meta["barcode"] if "barcode" in meta.columns else meta.index.to_series()).astype(str)
    bc = bc.where(~bc.str.contains(":"), bc.str.split(":", n=1).str[-1])   # "<sample>:<bc>" -> "<bc>"
    cands = {}
    if "sample_id" in meta.columns:
        sid = meta["sample_id"].astype(str)
        cands["barcode-sample_id"] = (bc + "-" + sid).values
        cands["barcode___sample_id"] = (bc + "___" + sid).values
        bc_nogem = bc.str.replace(r"-\d+$", "", regex=True)          # "ACGT-1" -> "ACGT"; BD "30848699" unchanged
        if not bc_nogem.equals(bc):
            cands["barcode(no GEM well)-sample_id"] = (bc_nogem + "-" + sid).values
    cands["barcode"] = bc.values
    return cands


def attach_cell_metadata(cistopic_obj, path, logger, required_cols=(), min_frac=0.5):
    """Join metadata columns not already in cistopic_obj.cell_data, using whichever key matches best.

    Raises RuntimeError when no key matches any cell, when the best key matches < min_frac of cells, or when a
    required column is still absent afterwards. Returns the number of matched cells.
    """
    meta = pd.read_table(path, index_col=0, sep="\t")
    names = pd.Index(cistopic_obj.cell_data.index.astype(str))
    best = None
    for label, keys in _key_candidates(meta).items():
        k = pd.Index(keys)
        if k.duplicated().any():
            logger.info("Metadata key '%s' is not unique (%d duplicates) — not used.", label, int(k.duplicated().sum()))
            continue
        n = int(names.isin(k).sum())
        logger.info("Metadata key '%s': %d / %d cistopic cells match.", label, n, len(names))
        if best is None or n > best[1]:
            best = (label, n, k)
    if best is None or best[1] == 0:
        raise RuntimeError(f"No cistopic cell matches {path} under any barcode key; "
                           f"example cistopic name {names[0]!r}, example metadata row {meta.index[0]!r}.")
    label, n, k = best
    if n < min_frac * len(names):
        raise RuntimeError(f"Only {n} / {len(names)} cistopic cells match {path} (key '{label}').")
    meta = meta.copy()
    meta.index = k
    cols = [c for c in meta.columns if c not in cistopic_obj.cell_data.columns]
    if cols:
        cistopic_obj.cell_data = cistopic_obj.cell_data.join(meta[cols], how="left")
    logger.info("Attached %s via key '%s' (%d / %d cells).", cols, label, n, len(names))
    missing = [c for c in required_cols if c not in cistopic_obj.cell_data.columns]
    if missing:
        raise RuntimeError(f"Required metadata column(s) {missing} absent from {path}.")
    return n
