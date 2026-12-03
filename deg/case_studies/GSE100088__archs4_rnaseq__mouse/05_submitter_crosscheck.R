#!/usr/bin/env Rscript

# deg/R/05_submitter_crosscheck.R -- verify GSM->condition labels against the
# submitter's own deposited count table.
#
# WHY THIS EXISTS
#
# Checks 1-7 in 04_compare.R can all pass on a study whose GEO labels are wrong.
# They verify that the pipeline faithfully implements the metadata; none of them can
# question the metadata itself.  When a series ships a processed count table whose
# column names carry the condition, that table is an independent witness: matching
# expression profiles between it and the ARCHS4 matrix recovers each GSM's TRUE
# group without trusting any label.
#
# The match is label-free by construction.  Each dataset is CPM-logged and then
# centred per gene within itself, which removes the quantifier offset (kallisto vs
# featureCounts) and leaves only per-sample deviation -- that is what identifies an
# individual animal.  Correlating on the most variable genes then gives a bijection
# with a wide margin over the runner-up when the samples really are the same
# libraries.
#
# THE MARGIN IS THE EVIDENCE, NOT THE CORRELATION.  Two samples of the same genotype
# correlate highly for reasons that have nothing to do with being the same library.
# What rules that out is a mutual best match whose runner-up is far behind.  A
# bijection with a thin margin is reported as INCONCLUSIVE rather than as a finding.
#
# Every study-specific input -- the counts file or URL, the column-name regexes, the
# genes a paper named and their published directions -- comes from
# deg/units/<analysis_id>.json.  There are no defaults tuned to any one series.
#
# Usage (from the repository root):
#   Rscript deg/R/05_submitter_crosscheck.R <analysis_id> [--fetch]
#   Rscript deg/R/05_submitter_crosscheck.R <analysis_id> --counts <file.txt.gz> \
#     --pos-pattern CrePOS --neg-pattern CreNEG \
#     [--down Atp2a2,Pln,...] [--up Casq1,...] [--ko Med12]
#
# --pos-pattern / --neg-pattern are regexes matched against the submitter table's
# COLUMN NAMES to read off each column's condition.  "pos" means the perturbed arm.
# Nothing else about the file is assumed beyond "first column is a gene identifier".
# --fetch downloads crosscheck.counts_url when the local file is absent; without it
# the script never touches the network.

suppressPackageStartupMessages({
  library(rhdf5); library(DESeq2); library(jsonlite)
})
source("deg/case_studies/GSE100088__archs4_rnaseq__mouse/case_common.R")

args <- commandArgs(trailingOnly = TRUE)
analysis_id <- deg_analysis_id(args)
organism <- deg_id_parts(analysis_id)$organism
params <- deg_params(analysis_id)
outdir <- deg_unit_dir(analysis_id)
say <- deg_say

counts_file <- deg_setting(args, "--counts", params, "crosscheck.counts_file",
                           file.path(outdir, "submitter_counts.txt.gz"))
pos_pat <- deg_setting(args, "--pos-pattern", params, "crosscheck.pos_pattern")
neg_pat <- deg_setting(args, "--neg-pattern", params, "crosscheck.neg_pattern")
min_margin <- as.numeric(deg_setting(args, "--min-margin", params,
                                     "crosscheck.min_margin", 0.10))
if (is.null(pos_pat) || is.null(neg_pat))
  stop("--pos-pattern and --neg-pattern (or crosscheck.pos_pattern/neg_pattern in ",
       deg_params_path(analysis_id), ") are required: they are how this script reads ",
       "each submitter column's condition, and they are study-specific", call. = FALSE)

# ------------------------------------------------------------------ inputs --

if (!file.exists(counts_file)) {
  url <- deg_param(params, "crosscheck.counts_url")
  if (is.null(url))
    stop("no submitter count table at ", counts_file,
         " and no crosscheck.counts_url in the params file", call. = FALSE)
  if (!deg_flag(args, "--fetch"))
    stop("no submitter count table at ", counts_file, "; rerun with --fetch to download\n  ",
         url, call. = FALSE)
  dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
  say("fetching %s", url)
  if (download.file(url, counts_file, mode = "wb", quiet = TRUE) != 0L)
    stop("download failed: ", url, call. = FALSE)
}

sub <- read.delim(gzfile(counts_file), row.names = 1, check.names = FALSE)
rownames(sub) <- toupper(rownames(sub))
sub_group <- ifelse(grepl(pos_pat, colnames(sub)), "case",
             ifelse(grepl(neg_pat, colnames(sub)), "control", NA))
if (anyNA(sub_group))
  stop("column(s) match neither --pos-pattern nor --neg-pattern: ",
       paste(colnames(sub)[is.na(sub_group)], collapse = ", "), call. = FALSE)
if (any(grepl(pos_pat, colnames(sub)) & grepl(neg_pat, colnames(sub))))
  stop("column(s) match BOTH patterns; the condition cannot be read off the name",
       call. = FALSE)
say("submitter table: %d genes x %d samples (%d case, %d control)", nrow(sub),
    ncol(sub), sum(sub_group == "case"), sum(sub_group == "control"))

coldata <- deg_read_coldata(analysis_id)
design_cols <- deg_design_cols(coldata)
design_col <- deg_setting(args, "--factor", params, "crosscheck.factor", design_cols[[1]])
if (!design_col %in% design_cols)
  stop("factor '", design_col, "' is not a design column (have: ",
       paste(design_cols, collapse = ", "), ")", call. = FALSE)
if (length(design_cols) > 1L)
  say("note: %d design factors present; matching against '%s' (set crosscheck.factor to change)",
      length(design_cols), design_col)
gsms <- coldata$gsm

a4 <- deg_archs4_counts(organism, gsms)
e <- a4$counts
rownames(e) <- toupper(a4$symbol)
e <- rowsum(e, group = rownames(e), reorder = FALSE)
e <- e[nzchar(rownames(e)) & rownames(e) != "NA", , drop = FALSE]

# ------------------------------------------------------------------ matching --

shared <- intersect(rownames(sub), rownames(e))
if (length(shared) < 500)
  stop("only ", length(shared), " gene identifiers are shared with the submitter table; ",
       "it is probably not keyed by gene symbol", call. = FALSE)
shared <- shared[rowSums(sub[shared, ]) > 200 & rowSums(e[shared, ]) > 200]
cpm <- function(m) log2(t(t(m) / colSums(m)) * 1e6 + 1)
A <- cpm(as.matrix(e[shared, ])); B <- cpm(as.matrix(sub[shared, ]))
Ac <- A - rowMeans(A); Bc <- B - rowMeans(B)
v <- order(apply(Ac, 1, sd) + apply(Bc, 1, sd), decreasing = TRUE)[seq_len(min(2000, length(shared)))]
C <- cor(Ac[v, ], Bc[v, ])
say("matched on %d shared genes (%d most variable used)", length(shared), length(v))

best <- apply(C, 1, which.max)
margin <- vapply(seq_len(nrow(C)), function(k)
  max(C[k, ]) - sort(C[k, ], decreasing = TRUE)[2], numeric(1))
# Mutual best match: row k's best column must have row k as ITS best row.
bijective <- length(unique(best)) == nrow(C) &&
  identical(as.integer(apply(C, 2, which.max)[best]), seq_len(nrow(C)))

matched_col <- colnames(C)[best]
true_group <- sub_group[best]
geo_group <- coldata[[design_col]]

# The reference arm comes from the STORED DESIGN's denominator, not from the match.
# Inferring it from the match ("whichever GEO level mostly lands on control
# columns") is circular, and inverts precisely when the labels are badly scrambled
# -- the one case this script exists to catch.
ctrl_level <- deg_setting(args, "--control-level", params, "crosscheck.control_level")
if (is.null(ctrl_level)) {
  store <- DBI::dbConnect(RSQLite::SQLite(), deg_store(analysis_id),
                          flags = RSQLite::SQLITE_RO)
  on.exit(DBI::dbDisconnect(store), add = TRUE)
  d <- DBI::dbGetQuery(store, "SELECT DISTINCT denominator FROM de_result
                       WHERE analysis_id = ? AND factor = ?",
                       params = list(analysis_id, design_col))
  if (nrow(d) != 1L)
    stop("cannot resolve a single denominator level for '", design_col,
         "'; pass --control-level", call. = FALSE)
  ctrl_level <- d$denominator[[1]]
}
if (!ctrl_level %in% geo_group)
  stop("control level '", ctrl_level, "' is not a level of '", design_col, "'", call. = FALSE)
say("reference arm (design denominator): %s = '%s'", design_col, ctrl_level)
geo_as_binary <- ifelse(geo_group == ctrl_level, "control", "case")
agree <- geo_as_binary == true_group

tab <- data.frame(gsm = gsms, geo_title = coldata$title, geo_level = geo_group,
                  matched_column = matched_col, r = round(apply(C, 1, max), 3),
                  margin = round(margin, 3), true_group = true_group,
                  label_correct = agree, stringsAsFactors = FALSE)
say("")
print(tab, row.names = FALSE)
say("")
say("bijection: %s | min margin over runner-up: %.3f (threshold %.2f) | labels correct: %d/%d",
    if (bijective) "YES (1-to-1 both directions)" else "NO", min(margin), min_margin,
    sum(agree), length(agree))

# A weak or non-bijective match cannot support a claim about the labels in EITHER
# direction, so it is neither "confirmed" nor "disagree".
conclusive <- bijective && min(margin) >= min_margin
if (!conclusive)
  say("MATCH IS INCONCLUSIVE -- %s; the label comparison below is not evidence",
      if (!bijective) "no 1-to-1 mutual best match"
      else sprintf("min margin %.3f is under the %.2f threshold", min(margin), min_margin))

# ------------------------------------------------------------------ refits --

fit <- function(m, grp, label) {
  m <- m[rowSums(m) >= 10, , drop = FALSE]
  g <- factor(grp, levels = c("control", "case"))
  dds <- DESeq(DESeqDataSetFromMatrix(m, data.frame(g, row.names = colnames(m)), ~g),
               quiet = TRUE)
  r <- results(dds, contrast = c("g", "case", "control"))
  say("%-28s %5d genes, %4d at |FC|>1.5 & p<0.05, %4d at padj<0.05", label, nrow(r),
      sum(abs(r$log2FoldChange) > log2(1.5) & r$pvalue < 0.05, na.rm = TRUE),
      sum(r$padj < 0.05, na.rm = TRUE))
  r
}
say("")
r_geo <- fit(as.matrix(e), geo_as_binary, "ARCHS4, GEO labels:")
r_fix <- fit(as.matrix(e), true_group, "ARCHS4, matched labels:")
r_sub <- fit(as.matrix(sub), sub_group, "submitter counts:")

# ------------------------------------------------------------------ genes --

expect <- c(setNames(rep("down", length(deg_chr(deg_setting(args, "--down", params, "crosscheck.expected_down")))),
                     deg_chr(deg_setting(args, "--down", params, "crosscheck.expected_down"))),
            setNames(rep("up", length(deg_chr(deg_setting(args, "--up", params, "crosscheck.expected_up")))),
                     deg_chr(deg_setting(args, "--up", params, "crosscheck.expected_up"))),
            setNames(rep("down", length(deg_chr(deg_setting(args, "--ko", params, "crosscheck.ko")))),
                     deg_chr(deg_setting(args, "--ko", params, "crosscheck.ko"))))
gene_tab <- NULL
if (length(expect)) {
  g <- names(expect)
  pull <- function(r) {
    i <- match(toupper(g), toupper(rownames(r)))
    list(fc = round(2^r$log2FoldChange[i], 2), p = signif(r$pvalue[i], 3),
         dir = ifelse(is.na(i), NA_character_,
                      ifelse(r$log2FoldChange[i] > 0, "up", "down")),
         found = !is.na(i))
  }
  a <- pull(r_geo); b <- pull(r_fix); s <- pull(r_sub)
  gene_tab <- data.frame(gene = g, expected = unname(expect),
    geo_FC = a$fc, geo_dir = a$dir, geo_ok = unname(expect) == a$dir,
    matched_FC = b$fc, matched_p = b$p, matched_ok = unname(expect) == b$dir,
    submitter_FC = s$fc, submitter_ok = unname(expect) == s$dir,
    stringsAsFactors = FALSE)
  say("")
  print(gene_tab, row.names = FALSE)
  # A gene absent from a fit is not a failed direction; counting it as one silently
  # deflated every agreement ratio below.
  missing <- g[!b$found]
  if (length(missing))
    say("\n%d expected gene(s) absent from the ARCHS4 fit and excluded from the ratios: %s",
        length(missing), paste(missing, collapse = ", "))
  n_test <- sum(b$found)
  say("")
  say("direction agreement with the expected/published sign (of %d testable gene(s)):", n_test)
  say("  GEO labels        %d/%d", sum(gene_tab$geo_ok, na.rm = TRUE), n_test)
  say("  matched labels    %d/%d", sum(gene_tab$matched_ok, na.rm = TRUE), n_test)
  say("  submitter counts  %d/%d", sum(gene_tab$submitter_ok, na.rm = TRUE), n_test)
}

write.table(tab, file.path(outdir, "sample_match.tsv"), sep = "\t",
            row.names = FALSE, quote = FALSE)
if (!is.null(gene_tab))
  write.table(gene_tab, file.path(outdir, "paper_genes.tsv"), sep = "\t",
              row.names = FALSE, quote = FALSE)
verdict <- if (!conclusive) "INCONCLUSIVE" else
  if (all(agree)) "labels_confirmed" else "LABELS_DISAGREE"
writeLines(toJSON(list(analysis_id = analysis_id, factor = design_col,
  bijective = bijective, min_margin = min(margin), margin_threshold = min_margin,
  conclusive = conclusive, n_labels_correct = sum(agree), n_samples = length(agree),
  mislabelled = if (conclusive) tab$gsm[!agree] else character(),
  verdict = verdict), auto_unbox = TRUE, pretty = TRUE, digits = NA),
  file.path(outdir, "sample_match.json"))
say("")
say("VERDICT: %s", switch(verdict,
  INCONCLUSIVE = "INCONCLUSIVE (match too weak to judge the labels)",
  labels_confirmed = "labels confirmed",
  sprintf("LABELS DISAGREE for %d/%d samples", sum(!agree), length(agree))))
