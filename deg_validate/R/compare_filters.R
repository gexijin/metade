#!/usr/bin/env Rscript

# compare_filters.R — head-to-head comparison of low-count gene filters on a
# stored unit's real contrasts.
#
#   Rscript deg_validate/R/compare_filters.R <analysis_id>... [--sf=ratio|poscounts]
#
# WHY. The executor pre-filters with `rowSums(counts) >= 10`, an ABSOLUTE
# threshold that is independent of both library size and sample count. At 9
# samples that demands ~1.1 counts/sample; at 44 samples, 0.23. Larger units
# therefore admit proportionally more near-zero genes. Measured on GSE101132
# (44 samples): 57,069 genes pass, 19.6% of them with baseMean < 1, and the
# p-value histogram's right tail is 2.9x its middle -- which is what tripped
# that unit's stat_sanity FAIL. Restricting to baseMean > 5 flattens it to 0.96,
# so the tail is a filtering artifact, not a modelling failure.
#
# The pre-filter is not merely cosmetic. It feeds size-factor estimation, the
# dispersion trend fit, and the number of tests entering BH. DESeq2's own
# independent filtering does not rescue it: it chooses a baseMean threshold that
# maximises rejections, and on GSE101132 it left only 6-14% of genes as padj=NA
# while 19.6% had baseMean < 1.
#
# CANDIDATES
#   current       rowSums(counts) >= 10                       (status quo)
#   fbe_design    edgeR::filterByExpr(counts, design=mm)      (see below: do not use)
#   fbe_group     edgeR::filterByExpr(counts, group=g)        at edgeR's DEFAULTS
#   fbe_chosen    the same, at PRODUCTION's parameters        (what ships)
#   count_in_n    rowSums(counts >= 10) >= MinSampleSize      (no edgeR dep)
#   cpm_in_n      rowSums(cpm >= 1) >= MinSampleSize          (classic)
#
# MinSampleSize is edgeR's effective smallest group size, 1/max(hat(design)), so
# every scaling candidate adapts to the contrast's own replication rather than
# to the unit's total sample count.
#
# fbe_group and fbe_chosen differ ONLY in the three parameters. Reporting the
# defaults as "filterByExpr" would have made this tool confirm a column the
# executor does not run: the shipped parameters are deliberately more permissive
# (5/10/0.5 vs 10/15/0.7) because the defaults cost ~12% of DEGs on low-signal
# contrasts. See docs/plan_gene_filter.md.

suppressPackageStartupMessages({ library(DESeq2); library(edgeR) })
source(file.path(dirname(sub("^--file=", "",
        grep("^--file=", commandArgs(FALSE), value = TRUE)[1])), "unit_common.R"))

# This one script couples to production ON PURPOSE, and it is the only deg_validate
# script that does. audit_unit.R re-derives everything independently because its job
# is to audit; this script's job is to PREDICT what the executor will do, so a
# retyped copy of the parameters or of the group rule would make it silently
# authoritative about the wrong thing. stage2_common.R sources geomine_common.R by
# relative path, hence the wd swap.
STAGE2 <- new.env(parent = globalenv())
local({
  old <- setwd(REPO_ROOT); on.exit(setwd(old), add = TRUE)
  sys.source("R/stage2_common.R", envir = STAGE2)
})

argv <- commandArgs(TRUE)
SFTYPE <- sub("^--sf=", "", grep("^--sf=", argv, value = TRUE))
if (!length(SFTYPE)) SFTYPE <- "ratio"
UNITS <- grep("^--", argv, value = TRUE, invert = TRUE)
if (!length(UNITS)) stop("usage: compare_filters.R <analysis_id>... [--sf=ratio|poscounts]", call. = FALSE)
ALPHA <- 0.05

filters <- list(
  current      = function(m, mm, n, g) STAGE2$stage2_gene_filter(m, g, "rowsums10"),
  fbe_design   = function(m, mm, n, g) edgeR::filterByExpr(m, design = mm),
  fbe_group    = function(m, mm, n, g) edgeR::filterByExpr(m, group = g),
  fbe_chosen   = function(m, mm, n, g) STAGE2$stage2_gene_filter(m, g, "filterbyexpr"),
  count_in_n   = function(m, mm, n, g) rowSums(m >= 10L) >= n & rowSums(m) >= 15L,
  cpm_in_n     = function(m, mm, n, g) rowSums(edgeR::cpm(m) >= 1) >= n & rowSums(m) >= 15L)
cat(sprintf("fbe_chosen = filterByExpr(group=, min.count=%d, min.total.count=%d, min.prop=%.1f)\n",
            STAGE2$STAGE2_FBE_MIN_COUNT, STAGE2$STAGE2_FBE_MIN_TOTAL_COUNT,
            STAGE2$STAGE2_FBE_MIN_PROP))

# One fit per (filter, sample set, formula): a unit whose 11 contrasts share a
# sample set then costs 4 fits rather than 44.
fit_cache <- new.env(parent = emptyenv())
cached_fit <- function(m, cd, form, key) {
  if (!is.null(fit_cache[[key]])) return(fit_cache[[key]])
  set.seed(1)
  dds <- DESeq(DESeqDataSetFromMatrix(m, cd, form), quiet = TRUE, sfType = SFTYPE)
  fit_cache[[key]] <- dds
  dds
}

rows <- list()
for (aid in UNITS) {
  cat(sprintf("\n=== %s (sfType=%s) ===\n", aid, SFTYPE))
  u <- load_unit(aid)
  for (ct in u$design$contrasts) {
    fi <- fit_inputs(u, ct)
    # Prefer the CONTRAST'S group over the full design matrix. 1/max(hat(mm))
    # collapses to 1 whenever any nuisance level is a singleton -- GSE101132's
    # ragged biological_replicate does exactly that -- which silently disables
    # the scaling. The group is production's own (stage2_filter_group), so this is
    # the 2x2 CELL on an interaction and the primary factor otherwise; retyping the
    # marginal rule here would make the tool disagree with the executor on exactly
    # the contrasts where the choice matters.
    grp <- STAGE2$stage2_filter_group(fi$colData, ct)
    n  <- min_sample_size_group(grp)
    n_design <- min_sample_size(fi$mm)
    lab <- sprintf("%s %s vs %s", ct$factor, ct$numerator, ct$denominator)
    cat(sprintf("\n  %s | n=%d | %s | MinSampleSize group %.2f / design %.2f | median lib %.1fM\n",
                substr(ct$contrast_id, 5, 12), length(fi$gsms), deparse(fi$formula),
                n, n_design, median(colSums(fi$counts)) / 1e6))
    for (fname in names(filters)) {
      keep <- filters[[fname]](fi$counts, fi$mm, n, grp)
      m <- fi$counts[keep, , drop = FALSE]
      dds <- cached_fit(m, fi$colData, fi$formula,
                        digest(list(fname, sort(fi$gsms), deparse(fi$formula))))
      r <- results(dds, contrast = c(ct$factor, ct$numerator, ct$denominator))
      okp <- !is.na(r$pvalue)
      h <- as.integer(table(cut(r$pvalue[okp], seq(0, 1, 0.1))))
      okq <- !is.na(r$padj)
      rows[[length(rows) + 1]] <- data.frame(
        analysis_id = aid, contrast_id = ct$contrast_id, contrast = lab,
        n_samples = length(fi$gsms), min_sample_size = n, filter = fname,
        n_genes = nrow(m), pct_basemean_lt1 = 100 * mean(r$baseMean < 1),
        n_padj_na = sum(!okq), n_deg = sum(okq & r$padj < ALPHA),
        right_tail = h[10] / mean(h[5:7]), stringsAsFactors = FALSE)
      cat(sprintf("    %-13s genes %6d  baseMean<1 %5.1f%%  padj=NA %6d  DEG %6d  right-tail %.2f\n",
                  fname, nrow(m), 100 * mean(r$baseMean < 1), sum(!okq),
                  sum(okq & r$padj < ALPHA), h[10] / mean(h[5:7])))
    }
  }
}

out <- do.call(rbind, rows)
dir.create(file.path(REPO_ROOT, "deg_validate", "filter_comparison"),
           recursive = TRUE, showWarnings = FALSE)
write.csv(out, file.path(REPO_ROOT, "deg_validate", "filter_comparison",
                         paste0("filters_", SFTYPE, ".csv")), row.names = FALSE)

cat("\n=== summary by filter (median over contrasts) ===\n")
agg <- aggregate(cbind(n_genes, pct_basemean_lt1, n_deg, right_tail) ~ filter, out, median)
print(agg[match(names(filters), agg$filter), ], row.names = FALSE, digits = 4)
