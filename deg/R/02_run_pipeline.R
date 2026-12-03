#!/usr/bin/env Rscript

# deg/R/02_run_pipeline.R -- run the UNMODIFIED Stage-3 executor against the
# isolated per-unit store built by 01_export_unit.R.
#
# Nothing under R/ is touched or reimplemented here: the whole point is to test the
# production code path.  The only difference from a real sweep is where the three
# environment variables point.  GEOMINE_DE_RESULTS is set to "deg", which lands the
# per-contrast CSVs at deg/<analysis_id>/<contrast_id>.csv -- the executor already
# appends the analysis_id -- so a unit's inputs, store, and results share one
# directory and one lifetime.
#
# Wall-clock and peak RSS are captured because they are the two numbers that size
# the HPC job -- at 48,149 validated units, per-unit cost is the entire budget
# question, and the dominant term is the ARCHS4 h5 read, not the DESeq2 fit.
#
# Usage (from the repository root):
#   Rscript deg/R/02_run_pipeline.R GSE100088__archs4_rnaseq__mouse [...] [--force]
#     [--filter=rowsums10|filterbyexpr]
#
# --filter is forwarded as GEOMINE_GENE_FILTER and nothing more: the selector lives
# in R/stage2_common.R and is NOT reimplemented here, or this script would stop
# testing the production path.  Omitted, the executor uses its own default.

# Deliberately standalone apart from deg_common: this script sources nothing from
# R/, so that a broken helper there cannot make the executor look like it ran when
# it did not.
source("deg/R/deg_common.R")

args <- commandArgs(trailingOnly = TRUE)
force <- deg_flag(args, "--force")
gene_filter <- sub("^--filter=", "", grep("^--filter=", args, value = TRUE))
if (length(gene_filter) > 1L) stop("--filter given more than once", call. = FALSE)
ids <- args[!grepl("^--", args)]
if (!length(ids)) stop("usage: Rscript deg/R/02_run_pipeline.R <analysis_id> [...]", call. = FALSE)

run_id <- paste0("deg-test-", format(Sys.time(), "%Y%m%d-%H%M%S"))

# /usr/bin/time reports peak RSS; the flag differs by platform and the tool is not
# guaranteed to exist, so fall back to a plain run rather than failing.
darwin <- identical(unname(Sys.info()[["sysname"]]), "Darwin")
timer <- if (file.exists("/usr/bin/time")) {
  c("/usr/bin/time", if (darwin) "-l" else "-v")
} else character()

for (id in ids) {
  outdir <- deg_unit_dir(id)
  test_db <- deg_store(id)
  if (!file.exists(test_db))
    stop("run deg/R/01_export_unit.R ", id, " first; ", test_db, " does not exist",
         call. = FALSE)
  dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
  logfile <- file.path(outdir, "pipeline.log")

  env <- c(sprintf("GEOMINE_STAGE2_DB=%s", test_db),
           sprintf("GEOMINE_DE_RESULTS=%s", DEG_ROOT),
           sprintf("GEOMINE_RUN_ID=%s", run_id),
           if (length(gene_filter)) sprintf("GEOMINE_GENE_FILTER=%s", gene_filter))

  cmd <- c(timer, "Rscript", "R/execute_deseq2.R", "--analysis-id", id,
           if (force) "--force")
  cat(sprintf("=== %s ===\nrun_id %s\n$ %s\n", id, run_id,
              paste(c(env, cmd), collapse = " ")))

  t0 <- Sys.time()
  out <- system2(cmd[[1]], cmd[-1], env = env, stdout = TRUE, stderr = TRUE)
  status <- attr(out, "status") %||% 0L
  elapsed <- as.numeric(difftime(Sys.time(), t0, units = "secs"))

  peak_rss <- {
    m <- grep("maximum resident set size", out, value = TRUE)
    if (!length(m)) NA_real_ else {
      n <- as.numeric(sub("^\\s*([0-9]+).*", "\\1", m[[1]]))
      # Darwin reports bytes, GNU time reports kilobytes.
      if (darwin) n / 1024^3 else n / 1024^2
    }
  }

  writeLines(c(sprintf("# %s", id), sprintf("# run_id %s", run_id),
               sprintf("# store %s", test_db),
               sprintf("# gene_filter %s",
                       if (length(gene_filter)) gene_filter else "(executor default)"),
               sprintf("# started %s", format(t0)),
               sprintf("# elapsed_s %.1f", elapsed),
               sprintf("# peak_rss_gb %s", if (is.na(peak_rss)) "NA" else sprintf("%.2f", peak_rss)),
               sprintf("# exit_status %d", as.integer(status)), "", out), logfile)

  cat(paste(out, collapse = "\n"), "\n", sep = "")
  cat(sprintf("elapsed %.1f s | peak RSS %s | exit %d | log %s\n\n", elapsed,
              if (is.na(peak_rss)) "NA" else sprintf("%.2f GB", peak_rss),
              as.integer(status), logfile))
  if (!identical(as.integer(status), 0L))
    stop(id, ": executor exited ", status, call. = FALSE)
}
