# forge_enrichr_local.R -- Enrichr enrichment against gene-set libraries baked into the container
# (no network calls).
#
# Why: enrichR::enrichr() and hdWGCNA::RunEnrichr() send every gene list to the Enrichr web
# server. Those calls fail on rate limits (429), outages and offline nodes, and the libraries on
# the server can change under us. seurat_extended v3.7 ships the libraries FORGE uses as GMT files
# in /opt/forge/genesets/enrichr (MANIFEST.tsv records the source URL, download time and sha256).
#
# Statistics reproduce the Enrichr web API. The formulas were fitted against a saved web result
# (566 GO BP terms, 2026-12-18) and match it: p max |log10 ratio| 0.001, odds ratio exact,
# combined score rel. err. 1e-4, BH-adjusted p rel. err. 0.3%.
#   n = unique input genes (all of them, not only those in the library); N = 20,000 (Enrichr's fixed
#   background); K = term size; a = overlap. Only terms with a >= 1 are returned, as the API does.
#   P.value          = hypergeometric upper tail P(X >= a)   (one-sided Fisher exact test)
#   Adjusted.P.value = Benjamini-Hochberg across the returned terms of one library
#   Odds.Ratio       = a*d / max(b*c, 1),  b = n-a, c = K-a, d = N-n-K+a
#   Combined.Score   = Odds.Ratio * -ln(P.value)
# Genes are matched case-insensitively (upper case), as Enrichr does. That is how mouse symbols
# match these upper-case libraries.
#
# Use: source() this file, then
#   forge_library_hdwgcna()                         # instead of library(hdWGCNA)
#   forge_enrichr(genes, dbs)                       # drop-in for enrichR::enrichr(genes, dbs)
#   forge_run_enrichr(seurat_obj, dbs, max_genes)   # drop-in for hdWGCNA::RunEnrichr()
# Gene-set directory: $FORGE_GENESETS_DIR, default /opt/forge/genesets/enrichr. A missing library
# is an error, not a skipped result.

FORGE_ENRICHR_BACKGROUND <- 20000

# library(hdWGCNA) without the network. hdWGCNA lists enrichR under Depends, so library(hdWGCNA)
# attaches enrichR, and enrichR's .onAttach calls listEnrichrSites(): 6 web requests to the Enrichr
# sites. If they fail (Enrichr down, proxy, offline DNS), the package load fails and the task dies
# before any enrichment code runs. This attaches hdWGCNA and its other Depends, but not enrichR.
# Loading enrichR's namespace (an hdWGCNA import) runs no hook; only attaching it does.
# FORGE no longer calls enrichR (see forge_run_enrichr).
forge_library_hdwgcna <- function() {
    deps <- trimws(sub("\\(.*", "", strsplit(utils::packageDescription("hdWGCNA")$Depends, ",")[[1]]))
    deps <- setdiff(unique(deps[nzchar(deps)]), c("R", "enrichR"))
    for (d in deps) suppressPackageStartupMessages(library(d, character.only = TRUE))
    suppressPackageStartupMessages(loadNamespace("hdWGCNA"))
    if (!"package:hdWGCNA" %in% search()) attachNamespace("hdWGCNA")
    if ("package:enrichR" %in% search()) stop("enrichR was attached; its startup hook contacts the Enrichr web server")
    invisible(TRUE)
}

forge_genesets_dir <- function() {
    d <- Sys.getenv("FORGE_GENESETS_DIR", "/opt/forge/genesets/enrichr")
    if (!dir.exists(d)) {
        stop(sprintf(paste0("Offline gene-set directory not found: %s. Enrichment needs the baked ",
                            "libraries from seurat_extended v3.7+ (or set FORGE_GENESETS_DIR)."), d))
    }
    d
}

.forge_gmt_cache <- new.env(parent = emptyenv())

forge_read_gmt <- function(db) {
    if (!is.null(.forge_gmt_cache[[db]])) return(.forge_gmt_cache[[db]])
    d <- forge_genesets_dir()
    f <- file.path(d, paste0(db, ".gmt"))
    if (!file.exists(f)) {
        have <- sub("\\.gmt$", "", list.files(d, pattern = "\\.gmt$"))
        stop(sprintf("Gene-set library '%s' is not baked into this container. Available: %s",
                     db, paste(have, collapse = ", ")))
    }
    lines <- readLines(f, warn = FALSE)
    lines <- lines[nzchar(lines)]
    parts <- strsplit(lines, "\t", fixed = TRUE)
    lib <- lapply(parts, function(x) {
        g <- toupper(x[-(1:2)])
        unique(g[nzchar(g)])
    })
    names(lib) <- vapply(parts, `[`, character(1), 1)
    .forge_gmt_cache[[db]] <- lib
    lib
}

.forge_enrich_one <- function(genes, lib) {
    cols <- c("Term", "Overlap", "P.value", "Adjusted.P.value", "Old.P.value",
              "Old.Adjusted.P.value", "Odds.Ratio", "Combined.Score", "Genes")
    empty <- as.data.frame(setNames(replicate(length(cols), character(0), simplify = FALSE), cols))
    n <- length(genes)
    N <- FORGE_ENRICHR_BACKGROUND
    if (n == 0) return(empty)
    hits <- lapply(lib, function(s) s[s %in% genes])
    a <- lengths(hits)
    keep <- a > 0
    if (!any(keep)) return(empty)
    a <- a[keep]; hits <- hits[keep]
    K <- lengths(lib[keep])
    p <- phyper(a - 1, K, N - K, n, lower.tail = FALSE)
    b <- n - a; c <- K - a; d <- N - n - K + a
    or <- (a * d) / pmax(b * c, 1)
    out <- data.frame(
        Term = names(hits),
        Overlap = paste0(a, "/", K),
        P.value = p,
        Adjusted.P.value = p.adjust(p, method = "BH"),
        Old.P.value = 0,
        Old.Adjusted.P.value = 0,
        Odds.Ratio = or,
        Combined.Score = or * -log(p),
        Genes = vapply(hits, paste, character(1), collapse = ";"),
        stringsAsFactors = FALSE, row.names = NULL
    )
    out[order(out$P.value, -out$Combined.Score), , drop = FALSE]
}

# Same return shape as enrichR::enrichr(): a named list of data frames, one per library.
forge_enrichr <- function(genes, dbs) {
    genes <- unique(toupper(as.character(stats::na.omit(genes))))
    genes <- genes[nzchar(genes)]
    res <- lapply(dbs, function(db) {
        r <- .forge_enrich_one(genes, forge_read_gmt(db))
        rownames(r) <- NULL
        r
    })
    names(res) <- dbs
    res
}

# Same algorithm and stored table as hdWGCNA::RunEnrichr() 0.4.11: top max_genes hub genes per
# non-grey module, libraries with > 1 result row kept, columns db + module added, stored with
# SetEnrichrTable(). GetEnrichrTable / EnrichrBarPlot / EnrichrDotPlot work unchanged.
forge_run_enrichr <- function(seurat_obj, dbs, max_genes = 100, wgcna_name = NULL) {
    if (is.null(wgcna_name)) wgcna_name <- seurat_obj@misc$active_wgcna
    modules <- hdWGCNA::GetModules(seurat_obj, wgcna_name)
    mods <- levels(modules$module)
    mods <- mods[mods != "grey"]
    hub_df <- hdWGCNA::GetHubGenes(seurat_obj, n_hubs = max_genes, wgcna_name = wgcna_name)
    combined <- list()
    for (cur_mod in mods) {
        cur_genes <- as.character(subset(hub_df, module == cur_mod)$gene_name)
        enriched <- forge_enrichr(cur_genes, dbs)
        for (db in names(enriched)) {
            cur_df <- enriched[[db]]
            if (nrow(cur_df) > 1) {
                cur_df$db <- db
                cur_df$module <- cur_mod
                combined[[length(combined) + 1]] <- cur_df
            }
        }
    }
    tab <- if (length(combined)) do.call(rbind, combined) else data.frame()
    cat(sprintf("Offline Enrichr (%s): %d modules x %d libraries -> %d rows\n",
                forge_genesets_dir(), length(mods), length(dbs), nrow(tab)))
    hdWGCNA::SetEnrichrTable(seurat_obj, tab, wgcna_name)
}
