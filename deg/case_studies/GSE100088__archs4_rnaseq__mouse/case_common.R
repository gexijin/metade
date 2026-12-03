#!/usr/bin/env Rscript

# deg/case_studies/<analysis_id>/case_common.R -- analysis helpers for the
# GSE100088 case study.
#
# WHY THIS IS HERE AND NOT IN deg/R/
#
# 03/04/05 and these helpers were written around ONE dataset.  GSE100088 has six
# samples, one factor, one contrast, two levels, no adjuster, no stratum, no
# interaction, no unmapped sample, all-ASCII metadata, real DEGs, and a submitter
# count table whose column names carry the condition.  Every one of those is the
# easy case, and each became a silent assumption:
#
#   * the comparison is inferrable from characteristics_ch1 as ONE two-group split
#   * the fitted model is ~group, so a plain reference fit can match it
#   * arm_counts_json is {numerator, denominator}    (interactions use 2x2 cells)
#   * metadata is ASCII                              (ARCHS4 stores UTF-8 as Latin-1)
#   * the p-value histogram is flat with a first-bin spike
#   * every sample maps to a level                   (the "NA" sentinel exists)
#
# Measured over 20 units, `agreement` applied to 0 of them and the positive control
# was conclusive on 2.  These files are kept as the record of the first case study,
# not as the general harness.  deg/R/ (00, 01, 02) is the part that generalised.
#
# Sourcing deg/R/deg_common.R rather than duplicating it keeps the paths, id
# parsing and params lookup identical to the general path.

source("deg/R/deg_common.R")

# ------------------------------------------------------------------ coldata --

DEG_COLDATA_META <- c("gsm", "title", "source_name", "characteristics")

deg_read_coldata <- function(analysis_id) {
  f <- file.path(deg_unit_dir(analysis_id), "coldata.tsv")
  if (!file.exists(f))
    stop("missing ", f, "; run deg/R/01_export_unit.R first", call. = FALSE)
  read.delim(f, stringsAsFactors = FALSE, check.names = FALSE)
}

# ALL design columns, not just the first.  A multi-factor or stratified unit has
# several, and a check that looks only at column one silently stops testing the
# thing it claims to test.
deg_design_cols <- function(coldata) setdiff(names(coldata), DEG_COLDATA_META)

# ------------------------------------------------------------- characteristics --

# characteristics_ch1 is a ";"-separated list of "key: value" pairs.  Returns one
# named character vector per sample, keys lowercased.
deg_characteristic_pairs <- function(characteristics) {
  lapply(characteristics, function(x) {
    bits <- trimws(strsplit(x %||% "", ";")[[1]])
    bits <- bits[grepl(":", bits, fixed = TRUE)]
    setNames(trimws(sub("^[^:]*:", "", bits)), tolower(trimws(sub(":.*$", "", bits))))
  })
}

# The value of one key across samples, NA where a sample does not carry it.
#
# `p` is an ATOMIC named vector, so p[["absent"]] throws "subscript out of bounds"
# rather than returning NULL.  A guard written as `if (is.null(v))` is dead code
# here, and any series where one sample carries a characteristic another lacks --
# routine in GEO -- aborted the caller before a single fit.  Single-bracket
# indexing yields NA for a missing name, which is the intended answer.
deg_characteristic_value <- function(pairs, key) {
  key <- tolower(key)
  vapply(pairs, function(p) {
    v <- unname(p[key])
    if (!length(v) || is.na(v)) NA_character_ else as.character(v[[1]])
  }, character(1))
}

deg_characteristic_keys <- function(pairs) unique(unlist(lapply(pairs, names)))

# Jaccard of two sets, NA when BOTH are empty.
#
# Two empty DEG sets are perfect agreement, not a missing value -- and a caller that
# reads NA as failure marks correct null studies FAIL.  Callers must therefore treat
# NA explicitly rather than comparing to 1.
deg_jaccard <- function(a, b) {
  u <- union(a, b)
  if (!length(u)) NA_real_ else length(intersect(a, b)) / length(u)
}

#
# Counts for a named set of GSMs, genes x samples, Ensembl rownames.
#
# Deliberately mirrors archs4_counts() in R/geomine_common.R -- same conditional
# rowsum over duplicated Ensembl ids, same integer coercion -- because 03's whole
# job is to reproduce the executor's numbers from an independent code path.  It
# reimplements rather than imports: sourcing R/ would inherit the bug it is meant
# to detect.
#
# The duplicate-accession stop is the one addition.  match() would silently take
# the first row, which is precisely the counts-to-GSM mis-join whose entire
# downstream output stays plausible.
deg_archs4_counts <- function(organism, gsms, drop_missing = FALSE) {
  h5 <- deg_h5(organism)
  acc <- as.character(rhdf5::h5read(h5, "meta/samples/geo_accession"))
  dup <- intersect(gsms, acc[duplicated(acc)])
  if (length(dup))
    stop("ARCHS4 holds more than one row for: ", paste(dup, collapse = ", "),
         " -- refusing to guess which counts belong to the sample", call. = FALSE)
  idx <- match(gsms, acc)
  missing <- gsms[is.na(idx)]
  if (length(missing)) {
    if (!drop_missing)
      stop(length(missing), " GSM(s) absent from the ARCHS4 matrix: ",
           paste(missing, collapse = ", "), call. = FALSE)
    gsms <- gsms[!is.na(idx)]; idx <- idx[!is.na(idx)]
  }
  genes   <- as.character(rhdf5::h5read(h5, "meta/genes/ensembl_gene"))
  symbols <- as.character(rhdf5::h5read(h5, "meta/genes/symbol"))
  expr <- t(rhdf5::h5read(h5, "data/expression", index = list(idx, NULL)))
  rhdf5::H5close()
  rownames(expr) <- genes; colnames(expr) <- gsms
  if (anyDuplicated(rownames(expr)))
    expr <- rowsum(expr, group = rownames(expr), reorder = FALSE)
  storage.mode(expr) <- "integer"
  list(counts = expr, symbol = symbols[match(rownames(expr), genes)],
       missing = missing, h5 = h5)
}

# ARCHS4's own per-row metadata, for the sample-identity check.
deg_archs4_sample_meta <- function(organism, gsms) {
  h5 <- deg_h5(organism)
  acc <- as.character(rhdf5::h5read(h5, "meta/samples/geo_accession"))
  i <- match(gsms, acc)
  out <- list(found = !is.na(i),
              title = as.character(rhdf5::h5read(h5, "meta/samples/title"))[i],
              characteristics =
                as.character(rhdf5::h5read(h5, "meta/samples/characteristics_ch1"))[i])
  rhdf5::H5close()
  out
}

# ------------------------------------------------------------------ genes --

# Resolve a gene symbol to rows of a result table, refusing an ambiguous hit.
#
# Taking the first matching row is a live hazard, not a hypothetical one: in the
# very first unit tested, NNT resolved to two ARCHS4 rows whose log2 fold changes
# had OPPOSITE signs.  A positive-control screen reading row one would have
# reported whichever the sort order happened to put first.
deg_gene_rows <- function(symbols, gene) {
  which(toupper(symbols) %in% toupper(gene))
}

deg_resolve_gene <- function(symbols, base_mean, gene) {
  i <- deg_gene_rows(symbols, gene)
  if (!length(i)) return(list(index = NA_integer_, n = 0L, note = "not in the result table"))
  if (length(i) == 1L) return(list(index = i[[1]], n = 1L, note = ""))
  # Several rows share the symbol.  Pick the most-expressed one, and SAY SO, so a
  # reader can tell a clean hit from an arbitrated one.
  pick <- i[which.max(base_mean[i])]
  list(index = pick, n = length(i),
       note = sprintf("%d rows share this symbol; used the highest baseMean", length(i)))
}
