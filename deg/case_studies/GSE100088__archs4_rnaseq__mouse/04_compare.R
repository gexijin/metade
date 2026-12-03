#!/usr/bin/env Rscript

# deg/R/04_compare.R -- the verdict on one executed unit.
#
# Checks, in increasing order of what they can catch:
#
#   1 sample_identity   ARCHS4's own per-row title/characteristics vs GEOmetadb.
#                       The only check that can catch a counts-to-GSM mis-join,
#                       which is the worst silent failure available at 48k-unit
#                       scale: every downstream number stays plausible.
#   2 design_fidelity   PER CONTRAST, from the stored de_contrast rows: the factor
#                       column exists, both arms are levels of it, the included GSMs
#                       satisfy every stratum, and each arm keeps >=2 samples inside
#                       the included set.  Looking only at the first design column
#                       stopped testing anything the moment a unit had two factors.
#   3 agreement         pipeline vs the hand-written fit in 03_independent_deseq2.R,
#                       across every shared numeric column, not just log2FC.
#   4 positive_control  expected direction for a named gene.  Derived AUTOMATICALLY
#                       from the contrast's own annotation when it names a knocked
#                       out / knocked down / overexpressed gene, so this costs
#                       nothing per unit and needs no per-study curation.
#   5 stat_sanity       genes tested, DEG counts, p-value histogram shape.
#   6 bookkeeping       de_study/de_result rows against the stored result_path.
#   7 reference_fit     whether 03 inferred its comparison unaided or was steered.
#
# Per-dataset expectations come from deg/units/<analysis_id>.json; flags override.
#
# Usage (from the repository root):
#   Rscript deg/R/04_compare.R GSE100088__archs4_rnaseq__mouse [--expect-down MED12]

suppressPackageStartupMessages({
  library(DBI); library(RSQLite); library(jsonlite); library(rhdf5)
})
source("deg/case_studies/GSE100088__archs4_rnaseq__mouse/case_common.R")

args <- commandArgs(trailingOnly = TRUE)
analysis_id <- deg_analysis_id(args)
parts <- deg_id_parts(analysis_id)
gse <- parts$gse; organism <- parts$organism
params <- deg_params(analysis_id)
outdir <- deg_unit_dir(analysis_id)
TEST_DB <- deg_store(analysis_id)
if (!file.exists(TEST_DB))
  stop("no isolated store at ", TEST_DB, "; run 01 and 02 first", call. = FALSE)

checks <- list()
record <- function(name, pass, detail, extra = NULL) {
  checks[[name]] <<- c(list(pass = pass, detail = detail), extra)
  cat(sprintf("[%s] %-22s %s\n",
              if (isTRUE(pass)) "PASS" else if (is.na(pass)) "INFO" else "FAIL",
              name, detail))
}

store <- dbConnect(SQLite(), TEST_DB, flags = SQLITE_RO)
geo <- dbConnect(SQLite(), "data/GEOmetadb/GEOmetadb.sqlite", flags = SQLITE_RO)
on.exit({ dbDisconnect(store); dbDisconnect(geo) }, add = TRUE)

coldata <- deg_read_coldata(analysis_id)
design_cols <- deg_design_cols(coldata)

contrasts <- dbGetQuery(store, "SELECT * FROM de_contrast WHERE analysis_id = ?
                                ORDER BY ordinal", params = list(analysis_id))
res_row <- dbGetQuery(store, "SELECT * FROM de_result WHERE analysis_id = ?",
                      params = list(analysis_id))
tag <- function(cid) if (nrow(contrasts) > 1L) paste0("[", substr(cid, 5, 12), "]") else ""

# ------------------------------------------------------- 1. sample identity --

a4 <- deg_archs4_sample_meta(organism, coldata$gsm)
gt <- dbGetQuery(geo, sprintf(
  "SELECT gsm, title, characteristics_ch1 FROM gsm WHERE gsm IN (%s)",
  paste(rep("?", length(coldata$gsm)), collapse = ",")),
  params = as.list(coldata$gsm))
gt <- gt[match(coldata$gsm, gt$gsm), , drop = FALSE]
# ARCHS4 joins characteristic pairs with "," where GEOmetadb uses ";\t"; compare on
# a separator-insensitive normalization rather than byte equality.
norm <- function(x) gsub("[[:space:],;]+", " ", trimws(tolower(x)))
title_ok <- all(a4$found) && identical(norm(a4$title), norm(gt$title))
char_ok <- identical(norm(a4$characteristics), norm(gt$characteristics_ch1))
record("sample_identity", title_ok && char_ok,
       sprintf("%d/%d GSMs found in ARCHS4; titles %s, characteristics %s",
               sum(a4$found), nrow(coldata),
               if (title_ok) "identical" else "DIFFER",
               if (char_ok) "identical" else "DIFFER"))

# ------------------------------------------------------- 2. design fidelity --

# Every contrast is checked against its OWN factor, strata and included sample set.
# Marginal arm sizes over the whole unit are the wrong quantity as soon as a
# contrast is stratified: what has to be replicated is each arm INSIDE the stratum.
if (!nrow(contrasts)) {
  record("design_fidelity", FALSE, "no de_contrast rows; did 02 run?")
} else {
  problems <- character(); summaries <- character(); detail <- list()
  for (i in seq_len(nrow(contrasts))) {
    cc <- contrasts[i, ]
    lbl <- paste0(cc$factor, " ", cc$numerator, " vs ", cc$denominator)
    inc <- fromJSON(cc$included_gsms_json)
    strata <- fromJSON(cc$strata_json, simplifyDataFrame = FALSE)
    if (!cc$factor %in% design_cols) {
      problems <- c(problems, sprintf("%s: factor absent from colData", lbl)); next
    }
    if (!all(inc %in% coldata$gsm)) {
      problems <- c(problems, sprintf("%s: included GSMs not in colData", lbl)); next
    }
    sub <- coldata[match(inc, coldata$gsm), , drop = FALSE]
    bad_stratum <- vapply(strata, function(s) {
      !s$factor %in% design_cols || !all(sub[[s$factor]] == s$level)
    }, logical(1))
    if (length(bad_stratum) && any(bad_stratum))
      problems <- c(problems, sprintf("%s: included samples violate a stratum", lbl))
    arm <- sub[[cc$factor]]
    n_num <- sum(arm == cc$numerator); n_den <- sum(arm == cc$denominator)
    if (!cc$numerator %in% arm || !cc$denominator %in% arm)
      problems <- c(problems, sprintf("%s: an arm is not a level in colData", lbl))
    if (n_num < 2L || n_den < 2L)
      problems <- c(problems, sprintf("%s: unreplicated arm (%d vs %d)", lbl, n_num, n_den))
    if (anyNA(arm))
      problems <- c(problems, sprintf("%s: unmapped sample in the factor column", lbl))
    # The executor's own arm_counts must agree with a recount from colData.
    stored <- fromJSON(cc$arm_counts_json)
    if (!identical(as.integer(c(stored$numerator, stored$denominator)),
                   as.integer(c(n_num, n_den))))
      problems <- c(problems, sprintf("%s: arm_counts disagree with colData", lbl))
    summaries <- c(summaries, sprintf("%s (%d v %d%s)", lbl, n_num, n_den,
                                      if (length(strata))
                                        sprintf(", %d stratum", length(strata)) else ""))
    detail[[cc$contrast_id]] <- list(factor = cc$factor, numerator = cc$numerator,
      denominator = cc$denominator, n_numerator = n_num, n_denominator = n_den,
      n_strata = length(strata),
      titles_by_arm = lapply(split(sub$title, arm), as.character))
  }
  record("design_fidelity", !length(problems),
         if (length(problems)) paste(problems, collapse = "; ")
         else sprintf("%d contrast(s): %s", nrow(contrasts),
                      paste(summaries, collapse = "; ")),
         list(contrasts = detail))
}

# ------------------------------------------------------- 3. agreement --------

# 03 fits ONE two-group comparison.  With several contrasts there is nothing to
# compare it to unless the unit's params say which contrast it corresponds to;
# guessing would risk comparing the pipeline against a different question and
# calling the disagreement a bug.
ind_path <- file.path(outdir, "independent.csv")
ind_meta <- if (file.exists(file.path(outdir, "independent.json")))
  fromJSON(file.path(outdir, "independent.json")) else NULL
cmp_cid <- deg_setting(args, "--contrast-id", params, "compare.contrast_id")
if (is.null(cmp_cid) && nrow(res_row) == 1L) cmp_cid <- res_row$contrast_id[[1]]

results_of <- function(cid) {
  path <- res_row$result_path[res_row$contrast_id == cid]
  if (!length(path) || !file.exists(path[[1]])) return(NULL)
  read.csv(path[[1]], stringsAsFactors = FALSE)
}
p <- if (!is.null(cmp_cid)) results_of(cmp_cid) else NULL

if (is.null(cmp_cid)) {
  record("agreement", NA, sprintf("%d contrasts and no compare.contrast_id in params; %s",
                                  nrow(res_row), "not comparable to a single reference fit"))
} else if (is.null(p) || !file.exists(ind_path)) {
  record("agreement", FALSE, "missing pipeline result CSV or independent.csv")
} else {
  q <- read.csv(ind_path, stringsAsFactors = FALSE)
  shared <- intersect(p$ensembl_gene, q$ensembl_gene)
  pp <- p[match(shared, p$ensembl_gene), ]; qq <- q[match(shared, q$ensembl_gene), ]
  # Every column both tables carry, not just log2FC.  The shrunken estimate is the
  # one with any plausible stochasticity, and comparing only the raw effect left it
  # untested while the summary line implied full agreement.
  num_cols <- intersect(intersect(names(p), names(q)),
    c("base_mean", "log2_fold_change", "standard_error", "shrunken_log2_fold_change",
      "shrunken_lfc_posterior_sd", "statistic", "p_value", "adjusted_p_value"))
  col_diff <- vapply(num_cols, function(cn) {
    a <- pp[[cn]]; b <- qq[[cn]]
    if (!identical(is.na(a), is.na(b))) return(Inf)   # NA in different places
    d <- max(abs(a - b), na.rm = TRUE)
    scale <- max(1, max(abs(c(a, b)), na.rm = TRUE))
    if (is.finite(d)) d / scale else 0
  }, numeric(1))
  worst <- if (length(col_diff)) names(col_diff)[which.max(col_diff)] else NA_character_
  maxd <- max(abs(pp$log2_fold_change - qq$log2_fold_change), na.rm = TRUE)
  pear <- cor(pp$log2_fold_change, qq$log2_fold_change, use = "complete.obs")
  spear <- cor(pp$log2_fold_change, qq$log2_fold_change, method = "spearman",
               use = "complete.obs")
  sp <- pp$ensembl_gene[which(pp$adjusted_p_value < 0.05)]
  sq <- qq$ensembl_gene[which(qq$adjusted_p_value < 0.05)]
  # No DEGs on EITHER side is perfect agreement, not a missing Jaccard.  Treating
  # NA as failure marked correct null studies FAIL, and 04 exits nonzero on FAIL.
  jac <- deg_jaccard(sp, sq)
  same_n <- nrow(p) == nrow(q) && length(shared) == nrow(p)
  # Same data, same model, same seed: anything short of near-identity means the
  # pipeline is doing something the plain fit is not.
  record("agreement",
         same_n && all(col_diff < 1e-8) && (is.na(jac) || jac == 1),
         sprintf("%d shared genes; pearson %.6f spearman %.6f; max |dLFC| %.2e; %s; DEG Jaccard %s",
                 length(shared), pear, spear, maxd,
                 sprintf("worst of %d columns: %s %.2e rel", length(num_cols), worst,
                         max(col_diff)),
                 if (is.na(jac)) "n/a (no DEGs either side)"
                 else sprintf("%.3f (%d vs %d)", jac, length(sp), length(sq))),
         list(contrast_id = cmp_cid, n_shared = length(shared), pearson = pear,
              spearman = spear, max_abs_lfc_diff = maxd, deg_jaccard = jac,
              n_deg_pipeline = length(sp), n_deg_independent = length(sq),
              column_rel_diff = as.list(col_diff)))
}

# ------------------------------------------------------- 4. positive control --

# Derived from the contrast's OWN stored annotation, so it runs on every unit whose
# design names a perturbed gene -- no per-study curation, which is what makes it
# affordable as a sweep-wide label-integrity screen.
DIRECTION_OF_ACTION <- c(knockout = "down", knockdown = "down", deletion = "down",
                         overexpression = "up")
EXPECT_COLS <- c("contrast_id", "gene", "direction", "source")
expect_df <- function(contrast_id, genes, direction, source) {
  if (!length(genes)) return(NULL)
  data.frame(contrast_id = contrast_id, gene = genes, direction = direction,
             source = source, stringsAsFactors = FALSE)[, EXPECT_COLS]
}

auto_expect <- do.call(rbind, lapply(seq_len(nrow(contrasts)), function(i) {
  cc <- contrasts[i, ]
  ann <- tryCatch(fromJSON(cc$biological_annotation_json), error = function(e) NULL)
  if (is.null(ann) || !identical(ann$entity_class, "gene")) return(NULL)
  gene <- trimws(ann$focal_entity %||% "")
  if (length(gene) != 1L || is.na(gene) || !nzchar(gene)) return(NULL)
  dir <- unname(DIRECTION_OF_ACTION[ann$action %||% ""])
  if (is.na(dir)) return(NULL)
  expect_df(cc$contrast_id, gene, dir, paste0("annotation:", ann$action))
}))

manual_down <- deg_chr(deg_setting(args, "--expect-down", params, "compare.expect_down"))
manual_up <- deg_chr(deg_setting(args, "--expect-up", params, "compare.expect_up"))
manual <- if (is.null(cmp_cid)) {
  # An explicit expectation names a gene and a direction but not a comparison.  With
  # several contrasts and none nominated, applying it to all of them would invent
  # failures for the contrasts it was never about.
  if (length(c(manual_down, manual_up)))
    record("positive_control_params", NA,
           sprintf("%d expectation(s) not applied: set compare.contrast_id to name the comparison",
                   length(c(manual_down, manual_up))))
  NULL
} else rbind(expect_df(cmp_cid, manual_down, "down", "params"),
             expect_df(cmp_cid, manual_up, "up", "params"))

expect <- rbind(auto_expect, manual)
if (!is.null(expect) && nrow(expect)) {
  # An explicit expectation wins over the auto-derived one for the same gene.
  expect <- expect[!duplicated(paste(expect$contrast_id, toupper(expect$gene)),
                               fromLast = TRUE), , drop = FALSE]
  for (i in seq_len(nrow(expect))) {
    e <- expect[i, ]
    r <- results_of(e$contrast_id)
    nm <- paste0("positive_control_", toupper(e$gene), tag(e$contrast_id))
    if (is.null(r)) { record(nm, FALSE, "no result CSV for this contrast"); next }
    hit <- deg_resolve_gene(r$archs4_gene_symbol, r$base_mean, e$gene)
    if (is.na(hit$index)) {
      # An operator who named the gene asserted it is there; the auto-derived
      # expectation is a guess from the design, so a miss is only informational.
      record(nm, if (e$source == "params") FALSE else NA,
             sprintf("%s (%s)", hit$note, e$source)); next
    }
    lfc <- r$log2_fold_change[[hit$index]]; padj <- r$adjusted_p_value[[hit$index]]
    want <- if (e$direction == "down") lfc < 0 else lfc > 0
    sig <- !is.na(padj) && padj < 0.05
    # Three outcomes, not two.  A floxed-exon conditional knockout often keeps its
    # gene-level counts, so a null is evidence about the biology and stays INFO.  A
    # SIGNIFICANT move in the wrong direction is not biology -- it is the shape a
    # scrambled GSM->condition mapping makes, and it fails.
    verdict <- if (sig && want) "confirmed" else if (sig && !want) "CONTRADICTED" else "not confirmed"
    record(nm, if (verdict == "confirmed") TRUE else if (verdict == "CONTRADICTED") FALSE else NA,
           sprintf("expected %s (%s); observed log2FC %+.3f (baseMean %.0f), padj %s -> %s%s",
                   e$direction, e$source, lfc, r$base_mean[[hit$index]],
                   if (is.na(padj)) "NA" else signif(padj, 3), verdict,
                   if (nzchar(hit$note)) paste0("; ", hit$note) else ""),
           list(gene = toupper(e$gene), expected = e$direction, source = e$source,
                contrast_id = e$contrast_id, log2fc = lfc, padj = padj,
                base_mean = r$base_mean[[hit$index]], n_symbol_rows = hit$n))
  }
}

# ------------------------------------------------------- 5. statistical sanity --

for (i in seq_len(nrow(res_row))) {
  r <- results_of(res_row$contrast_id[[i]])
  if (is.null(r)) next
  pv <- r$p_value[!is.na(r$p_value)]
  hist_counts <- as.integer(table(cut(pv, breaks = seq(0, 1, 0.1), include.lowest = TRUE)))
  # A well-behaved test gives a roughly flat histogram with a spike in the first
  # bin.  Heaviness at the RIGHT end, or a hump in the middle, indicates a
  # misspecified model rather than signal.
  flat <- mean(hist_counts[3:9])
  ushape <- hist_counts[[10]] > 1.5 * flat
  hump <- max(hist_counts[4:7]) > 1.5 * flat
  n_deg <- sum(r$adjusted_p_value < 0.05, na.rm = TRUE)
  record(paste0("stat_sanity", tag(res_row$contrast_id[[i]])), !ushape && !hump,
         sprintf("%d genes tested, %d padj<0.05 (%d up, %d down), %d padj=NA; p-hist %s%s%s",
                 nrow(r), n_deg,
                 sum(r$adjusted_p_value < 0.05 & r$log2_fold_change > 0, na.rm = TRUE),
                 sum(r$adjusted_p_value < 0.05 & r$log2_fold_change < 0, na.rm = TRUE),
                 sum(is.na(r$adjusted_p_value)), paste(hist_counts, collapse = "/"),
                 if (ushape) "  <- right tail heavy, model may be misspecified" else "",
                 if (hump) "  <- mid hump, model may be misspecified" else ""),
         list(n_genes = nrow(r), n_deg = n_deg, p_hist = hist_counts))
}

# ------------------------------------------------------- 6. bookkeeping ------

study <- dbGetQuery(store, "SELECT * FROM de_study WHERE analysis_id = ?",
                    params = list(analysis_id))
script <- dbGetQuery(store, "SELECT n_contrasts, canonical_hash FROM de_script
                            WHERE analysis_id = ?", params = list(analysis_id))
# The stored result_path is authoritative; a directory glob would silently accept a
# CSV left behind by an earlier run under a different design.
paths <- res_row$result_path[res_row$status == "ok"]
csv_ok <- length(paths) == sum(res_row$status == "ok") &&
  all(!is.na(paths)) && all(file.exists(paths)) && all(file.size(paths) > 0)
ok <- nrow(study) == 1L && study$status[[1]] == "ok" &&
  study$n_contrasts_ok[[1]] == study$n_contrasts_planned[[1]] &&
  study$n_contrasts_planned[[1]] == script$n_contrasts[[1]] &&
  nrow(res_row) == script$n_contrasts[[1]] &&
  study$canonical_hash[[1]] == script$canonical_hash[[1]] &&
  all(res_row$canonical_hash == script$canonical_hash[[1]]) &&
  all(res_row$status == "ok") && csv_ok
record("bookkeeping", ok,
       sprintf("de_study %s, %d/%d contrasts ok, %d de_result row(s), %d/%d result CSV(s) present",
               if (nrow(study)) study$status[[1]] else "MISSING",
               study$n_contrasts_ok[[1]] %||% 0L, study$n_contrasts_planned[[1]] %||% 0L,
               nrow(res_row), sum(!is.na(paths) & file.exists(paths)), length(paths)))

# ------------------------------------------------------- 7. reference fit ----

# Informational, and the reason it exists: 03 accepts --key/--numerator/--denominator,
# so a perfect agreement can be manufactured by telling the reference what to find.
# Recording it keeps check 3 honest about which of the two it was.
if (is.null(ind_meta)) {
  record("reference_fit", NA, "no independent.json; run 03 to record how the reference was derived")
} else {
  record("reference_fit", NA,
         sprintf("%s: %s '%s' vs '%s' (%d v %d)",
                 if (isTRUE(ind_meta$inferred)) "inferred unaided from characteristics_ch1"
                 else "STEERED by params/flags -- agreement is not an independent reproduction",
                 ind_meta$key, ind_meta$numerator, ind_meta$denominator,
                 ind_meta$n_numerator, ind_meta$n_denominator),
         list(inferred = ind_meta$inferred, key = ind_meta$key,
              numerator = ind_meta$numerator, denominator = ind_meta$denominator))
}

# ------------------------------------------------------- verdict ------------

hard <- vapply(checks, function(c) isTRUE(c$pass), logical(1))
soft <- vapply(checks, function(c) is.na(c$pass), logical(1))
verdict <- if (all(hard | soft)) "PASS" else "FAIL"
cat(sprintf("\nVERDICT: %s  (%d pass, %d informational, %d fail)\n", verdict,
            sum(hard), sum(soft), sum(!hard & !soft)))

writeLines(toJSON(list(analysis_id = analysis_id, gse = gse, organism = organism,
                       verdict = verdict, checks = checks),
                  auto_unbox = TRUE, na = "null", pretty = TRUE, digits = NA),
           file.path(outdir, "verdict.json"))
cat("wrote", file.path(outdir, "verdict.json"), "\n")
if (verdict != "PASS") quit(status = 1L)
