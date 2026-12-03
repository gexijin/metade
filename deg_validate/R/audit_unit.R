#!/usr/bin/env Rscript

# audit_unit.R — independently reproduce any stored Stage-3 unit and diff it.
#
#   Rscript deg_validate/R/audit_unit.R <analysis_id> [ratio|poscounts]
#
# General by construction: everything dataset-specific is read from the unit's
# stored RESULT artifacts, never hard-coded and never taken from its code.
#
#   canonical.json  the design — factors, raw->level maps, and per contrast the
#                   frozen `included_gsms` (the fit's exact sample set), the
#                   `adjusters` that enter the formula, and the `strata`
#   coldata.tsv     production's materialized per-sample levels, used ONLY as a
#                   cross-check against our own derivation
#   ctr_*.csv       the stored per-gene results, diffed column by column
#
# The sample->level assignment is re-derived from GEOmetadb characteristics
# through the design's exact maps, so the mapping is audited too rather than
# trusted.  A disagreement with coldata.tsv is reported and is fatal.
#
# Reproduction parameters that are in NO provenance record (see the GSE100007
# audit for how they were recovered):
#   * results() runs at DESeq2's default alpha = 0.1, which sets the
#     independent-filtering threshold and hence padj and the padj=NA set
#   * sfType is "ratio" for units executed before 2026-08-08; `poscounts`
#     arrived in 32dbb4d, so earlier units' CSVs are stale w.r.t. it
# Everything else is the documented executor contract: rowSums >= 10 over the
# contrast's own sample set, ashr shrinkage, set.seed(1).

suppressPackageStartupMessages({
  library(DBI); library(RSQLite); library(rhdf5)
  library(jsonlite); library(digest); library(DESeq2); library(ashr)
})

args <- commandArgs(TRUE)
if (!length(args)) stop("usage: audit_unit.R <analysis_id> [ratio|poscounts]", call. = FALSE)
ANALYSIS_ID <- args[1]
SFTYPE <- if (length(args) > 1) args[2] else "ratio"
if (!SFTYPE %in% c("ratio", "poscounts")) stop("sfType must be ratio or poscounts", call. = FALSE)
FILTER_ALPHA <- as.numeric(Sys.getenv("GEOMINE_RESULTS_ALPHA", "0.1"))
DEG_ALPHA    <- 0.05
TOL          <- 1e-8

REPO_ROOT <- Sys.getenv("GEOMINE_ROOT", normalizePath(file.path(dirname(
               sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])),
               "..", ".."), mustWork = FALSE))
GEOMETADB <- file.path(REPO_ROOT, "data/GEOmetadb/GEOmetadb.sqlite")
ARCHS4    <- c(human = file.path(REPO_ROOT, "data/external/ARCHS4/human_gene_v2.latest.h5"),
               mouse = file.path(REPO_ROOT, "data/external/ARCHS4/mouse_gene_v2.latest.h5"))
PROD_DIR  <- file.path(REPO_ROOT, "deg", ANALYSIS_ID)
OUT_DIR   <- file.path(REPO_ROOT, "deg_validate", ANALYSIS_ID, SFTYPE)
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
if (!dir.exists(PROD_DIR)) stop("no stored unit at ", PROD_DIR, call. = FALSE)

cat(sprintf("=== %s | sfType=%s | results alpha=%.2g ===\n", ANALYSIS_ID, SFTYPE, FILTER_ALPHA))

design <- fromJSON(file.path(PROD_DIR, "canonical.json"),
                   simplifyDataFrame = FALSE)$design
GSE <- design$gse

# ------------------------------------------------- independent level mapping --

# GEOmetadb stores characteristics as a ";"-delimited "key: value" blob. The
# design references normalized key names, so normalize the same way: fold case,
# collapse any run of non-alphanumerics to "_", strip edges.
norm_key <- function(x) {
  x <- tolower(trimws(x))
  x <- gsub("[^a-z0-9]+", "_", x)
  gsub("^_+|_+$", "", x)
}
parse_chars <- function(blob) {
  out <- list()
  for (p in strsplit(blob, ";", fixed = TRUE)[[1]]) {
    if (!grepl(":", p, fixed = TRUE)) next
    k <- norm_key(sub(":.*$", "", p))
    v <- trimws(sub("^[^:]*:\\s*", "", p))
    if (nzchar(k) && !k %in% names(out)) out[[k]] <- v
  }
  out
}

con <- dbConnect(SQLite(), GEOMETADB, flags = SQLITE_RO); on.exit(dbDisconnect(con), add = TRUE)
gsm_meta <- dbGetQuery(con, "
  SELECT g.gsm, g.title, g.characteristics_ch1, g.source_name_ch1
  FROM gse_gsm j JOIN gsm g ON j.gsm=g.gsm WHERE j.gse=? ORDER BY g.gsm",
  params = list(GSE))
stopifnot(nrow(gsm_meta) > 0)

# Scope: the unit's own samples. A series routinely carries GSMs the unit
# excludes -- assay arms with no ARCHS4 counts, or raw values the design
# deliberately does not map (e.g. ChIP "Input") -- and demanding a level for
# those would fail on samples no fit ever sees.
prod_cd <- read.delim(file.path(PROD_DIR, "coldata.tsv"), stringsAsFactors = FALSE,
                      na.strings = character(0), check.names = FALSE)
unit_gsms <- prod_cd$gsm
missing <- setdiff(unit_gsms, gsm_meta$gsm)
if (length(missing)) stop("unit GSM(s) absent from GEOmetadb: ",
                          paste(missing, collapse = ", "), call. = FALSE)
cat(sprintf("series has %d GSM(s); unit analyses %d\n", nrow(gsm_meta), length(unit_gsms)))
gsm_meta <- gsm_meta[match(unit_gsms, gsm_meta$gsm), ]
chars <- lapply(gsm_meta$characteristics_ch1, parse_chars)
names(chars) <- gsm_meta$gsm

# "NA" is the pipeline's sentinel for "this sample does not carry the field" and
# is a real level, never R's missing value (invariant 3).
ABSENT <- "NA"
derive_factor <- function(f) {
  raw <- vapply(chars, function(cc) {
    v <- cc[[f$source_field]]
    if (is.null(v)) ABSENT else v
  }, character(1))
  map <- setNames(vapply(f$map, `[[`, character(1), "level"),
                  vapply(f$map, `[[`, character(1), "raw"))
  lvl <- unname(map[raw])
  lvl[is.na(lvl) & raw == ABSENT] <- ABSENT
  if (anyNA(lvl))
    stop(sprintf("factor %s: raw value(s) not in the design map: %s", f$name,
                 paste(unique(raw[is.na(lvl)]), collapse = " | ")), call. = FALSE)
  factor(lvl, levels = unlist(f$levels))
}

cd_all <- data.frame(gsm = gsm_meta$gsm, title = gsm_meta$title, stringsAsFactors = FALSE)
for (f in design$factors) cd_all[[f$name]] <- derive_factor(f)
rownames(cd_all) <- cd_all$gsm

# Cross-check every factor against production's materialization. prod_cd was read
# with an empty na.strings so the literal "NA" level survives as a string.
fac_names <- vapply(design$factors, `[[`, character(1), "name")
map_mismatch <- 0L
for (nm in fac_names) {
  if (!nm %in% names(prod_cd)) { cat("  note: coldata.tsv has no column", nm, "\n"); next }
  mine <- as.character(cd_all[prod_cd$gsm, nm])
  bad <- which(mine != prod_cd[[nm]])
  map_mismatch <- map_mismatch + length(bad)
  if (length(bad))
    cat(sprintf("  MAPPING MISMATCH %s: %d/%d samples, e.g. %s mine=%s prod=%s\n",
                nm, length(bad), nrow(prod_cd), prod_cd$gsm[bad[1]],
                mine[bad[1]], prod_cd[[nm]][bad[1]]))
}
cat(sprintf("level mapping re-derived from GEOmetadb: %d factor(s), %d sample(s), %d mismatch vs coldata.tsv\n",
            length(fac_names), nrow(prod_cd), map_mismatch))
if (map_mismatch) stop("independent level derivation disagrees with the stored colData", call. = FALSE)

# ------------------------------------------------------------ ARCHS4 counts --

h5 <- ARCHS4[[design$organism]]
if (is.null(h5) || !file.exists(h5)) stop("no ARCHS4 matrix for organism ", design$organism, call. = FALSE)
idx <- grep(paste0("\\b", GSE, "\\b"), as.character(h5read(h5, "meta/samples/series_id")))
if (!length(idx)) stop("series absent from the ARCHS4 matrix", call. = FALSE)
a4_gsm <- as.character(h5read(h5, "meta/samples/geo_accession"))[idx]
genes  <- as.character(h5read(h5, "meta/genes/ensembl_gene"))
symbol <- as.character(h5read(h5, "meta/genes/symbol"))
expr <- t(h5read(h5, "data/expression", index = list(idx, NULL)))
rownames(expr) <- genes; colnames(expr) <- a4_gsm; H5close()
sym <- setNames(symbol, genes)
if (anyDuplicated(rownames(expr))) expr <- rowsum(expr, rownames(expr), reorder = FALSE)
storage.mode(expr) <- "integer"
cat(sprintf("ARCHS4: %d genes x %d samples\n", nrow(expr), ncol(expr)))

# ---------------------------------------------------------------- the fits ---

# One fit per (sample set, formula), exactly as the executor caches them: units
# here reuse a fit across up to 11 contrasts, so this is the difference between
# 4 fits and 23.
fit_cache <- new.env(parent = emptyenv())

get_fit <- function(gsms, adjusters, factor_name) {
  x <- cd_all[gsms, , drop = FALSE]
  vars <- c(adjusters, factor_name)
  # A stratum can leave an adjuster constant; a one-level factor cannot enter a
  # formula, so drop it and say so rather than failing on rank.
  keep <- vars[vapply(vars, function(v) nlevels(droplevels(x[[v]])) > 1, logical(1))]
  dropped <- setdiff(vars, keep)
  for (v in keep) x[[v]] <- droplevels(x[[v]])
  form <- as.formula(paste("~", paste(keep, collapse = " + ")))
  key <- digest(list(sort(gsms), deparse(form)))
  if (!is.null(fit_cache[[key]])) return(list(dds = fit_cache[[key]], dropped = dropped, form = form))
  m <- expr[, gsms, drop = FALSE]
  m <- m[rowSums(m) >= 10L, , drop = FALSE]
  mm <- model.matrix(form, x)
  if (qr(mm)$rank < ncol(mm)) stop("model matrix is rank deficient", call. = FALSE)
  set.seed(1)
  dds <- DESeq(DESeqDataSetFromMatrix(m, x, design = form), quiet = TRUE, sfType = SFTYPE)
  fit_cache[[key]] <- dds
  list(dds = dds, dropped = dropped, form = form)
}

maxreldiff <- function(a, b) {
  ok <- !is.na(a) & !is.na(b)
  if (!any(ok)) return(0)
  max(abs(a[ok] - b[ok]) / pmax(1, abs(a[ok]), abs(b[ok])))
}

NUM_COLS <- c("base_mean", "log2_fold_change", "standard_error",
              "shrunken_log2_fold_change", "shrunken_lfc_posterior_sd",
              "statistic", "p_value", "adjusted_p_value")

rows <- list()
for (ct in design$contrasts) {
  if (!identical(ct$type, "main"))
    stop("contrast type ", ct$type, " is not handled by this audit", call. = FALSE)
  gsms <- unlist(ct$included_gsms)
  fit  <- get_fit(gsms, unlist(ct$adjusters), ct$factor)
  raw  <- results(fit$dds, contrast = c(ct$factor, ct$numerator, ct$denominator),
                  alpha = FILTER_ALPHA)
  shr  <- lfcShrink(dds = fit$dds, res = raw, type = "ashr", quiet = TRUE)

  mine <- data.frame(
    ensembl_gene = rownames(raw), archs4_gene_symbol = unname(sym[rownames(raw)]),
    base_mean = raw$baseMean, fold_change = 2^raw$log2FoldChange,
    log2_fold_change = raw$log2FoldChange, standard_error = raw$lfcSE,
    shrunken_fold_change = 2^shr$log2FoldChange,
    shrunken_log2_fold_change = shr$log2FoldChange,
    shrunken_lfc_posterior_sd = shr$lfcSE, statistic = raw$stat,
    p_value = raw$pvalue, adjusted_p_value = raw$padj, stringsAsFactors = FALSE)
  write.csv(mine, file.path(OUT_DIR, paste0(ct$contrast_id, ".csv")), row.names = FALSE, na = "")

  prod <- read.csv(file.path(PROD_DIR, paste0(ct$contrast_id, ".csv")), stringsAsFactors = FALSE)
  j <- merge(mine, prod, by = "ensembl_gene", suffixes = c(".m", ".p"))
  d <- vapply(NUM_COLS, function(cl) maxreldiff(j[[paste0(cl, ".m")]], j[[paste0(cl, ".p")]]), numeric(1))
  na_mm <- sum(is.na(j$adjusted_p_value.m) != is.na(j$adjusted_p_value.p))
  sm <- !is.na(j$adjusted_p_value.m) & j$adjusted_p_value.m < DEG_ALPHA
  sp <- !is.na(j$adjusted_p_value.p) & j$adjusted_p_value.p < DEG_ALPHA
  worst <- max(d)
  ok <- nrow(mine) == nrow(prod) && nrow(j) == nrow(mine) && na_mm == 0 && worst < TOL

  rows[[length(rows) + 1]] <- data.frame(
    analysis_id = ANALYSIS_ID, sf_type = SFTYPE, contrast_id = ct$contrast_id,
    contrast = sprintf("%s %s vs %s", ct$factor, ct$numerator, ct$denominator),
    strata = if (length(ct$strata))
      paste(vapply(ct$strata, function(s) paste0(s$factor, "=", s$level), character(1)),
            collapse = ",") else "",
    formula = deparse(fit$form), dropped_constant = paste(fit$dropped, collapse = ","),
    n_samples = length(gsms), n_genes_mine = nrow(mine), n_genes_prod = nrow(prod),
    padj_na_mismatch = na_mm, n_deg_mine = sum(sm), n_deg_prod = sum(sp),
    worst_reldiff = worst, reproduced = ok, stringsAsFactors = FALSE)
  cat(sprintf("  %-28s %-46s n=%-3d genes %5d/%5d  DEG %5d/%5d  worst %.2e  %s\n",
              ct$contrast_id, rows[[length(rows)]]$contrast, length(gsms),
              nrow(mine), nrow(prod), sum(sm), sum(sp), worst,
              if (ok) "OK" else "MISMATCH"))
}

rep_df <- do.call(rbind, rows)
write.csv(rep_df, file.path(REPO_ROOT, "deg_validate", ANALYSIS_ID,
                            paste0("reproduction_report_", SFTYPE, ".csv")), row.names = FALSE)
cat(sprintf("\n%s: %d/%d contrasts reproduced; worst relative difference %.3e\n",
            if (all(rep_df$reproduced)) "REPRODUCED" else "MISMATCH",
            sum(rep_df$reproduced), nrow(rep_df), max(rep_df$worst_reldiff)))
if (!all(rep_df$reproduced)) quit(status = 1)
