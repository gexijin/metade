#!/usr/bin/env Rscript

# deg/R/03_independent_deseq2.R -- an external reference fit, built from scratch.
#
# This script deliberately sources NOTHING from R/.  It re-derives the two-group
# comparison directly from GEOmetadb's characteristics_ch1, pulls counts straight
# out of the ARCHS4 h5, and runs plain DESeq2.  If it shared code with the pipeline
# it would inherit the pipeline's bugs and could only ever confirm them -- the
# harness cannot validate itself.  (deg_common.R is harness code, not pipeline code;
# its count loader reimplements archs4_counts() rather than importing it.)
#
# Group assignment here is mechanical and does not read the LLM design:
#   * split characteristics_ch1 into key: value pairs
#   * keep the ONE key that takes exactly two distinct values with >=2 samples each
#   * the arm matching /control|ctrl|wild.?type|^wt$|vehicle|untreated|sham|normal/i
#     is the denominator, the other is the numerator
# When that is not unique the script refuses rather than guessing, and the
# comparison must be named explicitly with --key/--numerator/--denominator or in the
# unit's params file.
#
# WHAT AN OVERRIDE COSTS, AND WHY IT IS RECORDED
#
# An operator who supplies --key/--numerator/--denominator can steer this fit into
# agreeing with the pipeline, which would turn check 3 in 04_compare.R from a test
# into a tautology.  The choice and its provenance are therefore written to
# independent.json, and 04 reports whether the reference ran unaided.
#
# Usage (from the repository root):
#   Rscript deg/R/03_independent_deseq2.R GSE100088__archs4_rnaseq__mouse
#   Rscript deg/R/03_independent_deseq2.R <analysis_id> --key genotype \
#       --numerator "Med12cKO (CrePOS)" --denominator "Control (CreNEG)"

suppressPackageStartupMessages({
  library(DBI); library(RSQLite); library(rhdf5); library(DESeq2); library(edgeR)
  library(jsonlite)
})
source("deg/case_studies/GSE100088__archs4_rnaseq__mouse/case_common.R")

args <- commandArgs(trailingOnly = TRUE)
analysis_id <- deg_analysis_id(args)
parts <- deg_id_parts(analysis_id)
gse <- parts$gse; organism <- parts$organism
params <- deg_params(analysis_id)
outdir <- deg_unit_dir(analysis_id)
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

say <- deg_say

# ------------------------------------------------------------------ metadata --

geo <- dbConnect(SQLite(), "data/GEOmetadb/GEOmetadb.sqlite", flags = SQLITE_RO)
on.exit(dbDisconnect(geo), add = TRUE)
sm <- dbGetQuery(geo, "SELECT gsm, title, characteristics_ch1 FROM gsm
  WHERE series_id = ? OR series_id LIKE ? OR series_id LIKE ? OR series_id LIKE ?",
  params = list(gse, paste0(gse, ",%"), paste0("%,", gse), paste0("%,", gse, ",%")))
if (!nrow(sm)) stop("no GEOmetadb samples for ", gse, call. = FALSE)
say("%s: %d GEO samples", gse, nrow(sm))

pairs <- deg_characteristic_pairs(sm$characteristics_ch1)
keys <- deg_characteristic_keys(pairs)
value_of <- function(key) deg_characteristic_value(pairs, key)

key <- deg_setting(args, "--key", params, "independent.key")
num <- deg_setting(args, "--numerator", params, "independent.numerator")
den <- deg_setting(args, "--denominator", params, "independent.denominator")
inferred <- is.null(key) && is.null(num) && is.null(den)

if (is.null(key)) {
  usable <- Filter(function(k) {
    v <- value_of(k)
    !anyNA(v) && length(unique(v)) == 2L && all(table(v) >= 2L)
  }, keys)
  if (length(usable) != 1L)
    stop("cannot uniquely infer the comparison (candidate keys: ",
         paste(usable, collapse = ", "), "); pass --key/--numerator/--denominator",
         call. = FALSE)
  key <- usable[[1]]
}
raw <- value_of(tolower(key))
lv <- sort(unique(raw[!is.na(raw)]))

if (is.null(den) || is.null(num)) {
  CONTROLISH <- "control|ctrl|wild.?type|^wt$|vehicle|untreated|sham|normal|non.?treated"
  hit <- grepl(CONTROLISH, lv, ignore.case = TRUE)
  if (length(lv) != 2L || sum(hit) != 1L)
    stop("cannot infer which arm is the reference among: ", paste(lv, collapse = " | "),
         call. = FALSE)
  den <- lv[hit]; num <- lv[!hit]
}
say("independent comparison: %s  '%s' vs '%s'%s", key, num, den,
    if (inferred) "  (inferred, unaided)" else "  (OVERRIDDEN by params/flags)")

keep <- !is.na(raw) & raw %in% c(num, den)
meta <- data.frame(gsm = sm$gsm[keep], title = sm$title[keep],
                   group = factor(ifelse(raw[keep] == num, "numerator", "denominator"),
                                  levels = c("denominator", "numerator")),
                   raw = raw[keep], stringsAsFactors = FALSE)
say("  %d numerator, %d denominator", sum(meta$group == "numerator"),
    sum(meta$group == "denominator"))

# ------------------------------------------------------------------ counts --

a4 <- deg_archs4_counts(organism, meta$gsm, drop_missing = TRUE)
if (length(a4$missing)) {
  say("  dropping %d sample(s) absent from ARCHS4: %s", length(a4$missing),
      paste(a4$missing, collapse = ", "))
  meta <- meta[!meta$gsm %in% a4$missing, , drop = FALSE]
}
expr <- a4$counts[, meta$gsm, drop = FALSE]
genes <- rownames(expr); symbols <- a4$symbol
say("counts: %d genes x %d samples; library sizes %s", nrow(expr), ncol(expr),
    paste(sprintf("%s=%.1fM", meta$gsm, colSums(expr) / 1e6), collapse = " "))

# ------------------------------------------------------------------ DESeq2 --

cd <- data.frame(group = meta$group, row.names = meta$gsm)
# The low-count pre-filter must track the executor's (stage2_gene_filter in
# R/stage2_common.R), retyped rather than imported for the same reason as sfType
# below. Parameters, and the group= form rather than design=, are the executor's;
# this script's single two-group comparison makes cd$group the same vector the
# executor's stage2_filter_group() would return for a main contrast.
m <- expr[edgeR::filterByExpr(expr, group = droplevels(as.factor(cd$group)),
                              min.count = 5L, min.total.count = 10L,
                              min.prop = 0.5), , drop = FALSE]
say("gene filter: %d of %d genes pass filterByExpr(min.count=5, min.total.count=10)",
    nrow(m), nrow(expr))
set.seed(1)
dds <- DESeqDataSetFromMatrix(m, cd, design = ~group)
# sfType must track the executor's choice (R/execute_deseq2.R). This script is
# independent in CODE PATH, not in analytic choices: to reach a zero difference it
# already replicates the gene filter, ashr shrinkage and the seed, and the
# size-factor estimator is one more of those. When the executor moved from the
# default median-of-ratios to poscounts and this line did not, every unit's
# agreement check failed at max |dLFC| ~1e-02 -- a real difference, but between two
# normalisations rather than between the pipeline and a correct answer.
dds <- DESeq(dds, quiet = TRUE, sfType = "poscounts")
res <- results(dds, contrast = c("group", "numerator", "denominator"))
shr <- lfcShrink(dds = dds, res = res, type = "ashr", quiet = TRUE)

sym <- symbols[match(rownames(res), genes)]
out <- data.frame(ensembl_gene = rownames(res), archs4_gene_symbol = sym,
                  base_mean = res$baseMean, log2_fold_change = res$log2FoldChange,
                  standard_error = res$lfcSE,
                  shrunken_log2_fold_change = shr$log2FoldChange,
                  shrunken_lfc_posterior_sd = shr$lfcSE,
                  statistic = res$stat, p_value = res$pvalue,
                  adjusted_p_value = res$padj, stringsAsFactors = FALSE)
write.csv(out, file.path(outdir, "independent.csv"), row.names = FALSE, na = "")

# What this fit was, and whether it was steered.  04 reads this and reports it, so a
# perfect agreement obtained by overriding the comparison cannot be mistaken for an
# unaided reproduction.
writeLines(toJSON(list(
  analysis_id = analysis_id, gse = gse, organism = organism,
  key = key, numerator = num, denominator = den, inferred = inferred,
  n_numerator = sum(meta$group == "numerator"),
  n_denominator = sum(meta$group == "denominator"),
  gsms = meta$gsm, dropped_absent_from_archs4 = a4$missing,
  count_filter = "filterByExpr(group=, min.count=5, min.total.count=10, min.prop=0.5)",
  size_factors = "poscounts",
  shrinkage = "ashr", seed = 1L,
  n_genes = nrow(out)), auto_unbox = TRUE, na = "null", pretty = TRUE, digits = NA),
  file.path(outdir, "independent.json"))

# Per-sample normalized counts for the arms and for any gene named on the command
# line after --genes (comma separated symbols) or in the unit's params, so direction
# can be eyeballed against the raw data rather than trusted from a sign.
norm <- counts(dds, normalized = TRUE)
watch <- unique(c(deg_chr(deg_setting(args, "--genes", params, "independent.genes")),
                  out$archs4_gene_symbol[order(out$adjusted_p_value)][1:5]))
watch <- toupper(trimws(watch)); watch <- watch[nzchar(watch) & !is.na(watch)]
wi <- which(toupper(out$archs4_gene_symbol) %in% watch)
if (length(wi)) {
  tab <- data.frame(symbol = out$archs4_gene_symbol[wi],
                    ensembl_gene = out$ensembl_gene[wi],
                    round(norm[out$ensembl_gene[wi], , drop = FALSE], 1),
                    log2fc = round(out$log2_fold_change[wi], 3),
                    padj = signif(out$adjusted_p_value[wi], 3),
                    check.names = FALSE)
  write.table(tab, file.path(outdir, "watch_counts.tsv"), sep = "\t",
              row.names = FALSE, quote = FALSE, na = "")
  say("")
  say("normalized counts (columns in colData order: %s)",
      paste(as.character(meta$group), collapse = " "))
  # ensembl_gene is carried because a symbol can resolve to several rows with
  # different, sometimes opposite, fold changes.
  print(tab, row.names = FALSE)
}

say("")
say("independent fit: %d genes tested, %d padj<0.05 (%d up, %d down)", nrow(out),
    sum(out$adjusted_p_value < 0.05, na.rm = TRUE),
    sum(out$adjusted_p_value < 0.05 & out$log2_fold_change > 0, na.rm = TRUE),
    sum(out$adjusted_p_value < 0.05 & out$log2_fold_change < 0, na.rm = TRUE))
say("wrote %s and independent.json", file.path(outdir, "independent.csv"))
