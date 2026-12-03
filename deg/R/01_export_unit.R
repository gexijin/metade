#!/usr/bin/env Rscript

# deg/R/01_export_unit.R -- export one validated analysis unit for human review and
# build an isolated Stage-2 store holding only that unit.
#
# The production store data/geomine_stage2.sqlite is opened READ-ONLY (SQLITE_RO)
# and is never written.  Everything the executor needs is copied into
# deg/<analysis_id>/stage2_test.sqlite, which is a few KB: this both protects the
# 74k-row production artifact and rehearses the pattern the HPC sweep will use,
# where a work-list slice travels to the node rather than the whole store.
#
# The store is PER UNIT.  A single shared deg/stage2_test.sqlite was deleted and
# rebuilt on every invocation, so exporting unit B silently destroyed unit A's
# execution bookkeeping -- after which A's checks in 04/05 described a store that no
# longer contained it.
#
# Usage (from the repository root):
#   Rscript deg/R/01_export_unit.R GSE100088__archs4_rnaseq__mouse [...]
#
# Writes per unit into deg/<analysis_id>/:
#   design.R          the verbatim LLM-generated declarative design (what is hashed)
#   brief.md          the exact mode="reanalyse" brief the model was shown
#   canonical.json    the validated canonical design + canonical hash
#   coldata.tsv       the materialized colData joined to the raw GEO sample fields
#   stage2_test.sqlite  isolated de_script/de_codegen_run for the executor

source("deg/R/deg_common.R")
suppressPackageStartupMessages(source("R/stage2_common.R"))
# canonical_coldata() lives with the executor; sourcing it is inert.
local({
  e <- new.env(parent = globalenv())
  sys.source("R/execute_deseq2.R", envir = e, toplevel.env = e)
  assign("canonical_coldata", get("canonical_coldata", envir = e), envir = globalenv())
})

PROD_DB <- "data/geomine_stage2.sqlite"

args <- commandArgs(trailingOnly = TRUE)
ids <- args[!grepl("^--", args)]
if (!length(ids)) stop("usage: Rscript deg/R/01_export_unit.R <analysis_id> [...]", call. = FALSE)

prod <- dbConnect(SQLite(), PROD_DB, flags = SQLITE_RO)
geo <- open_geometadb()
on.exit({ dbDisconnect(prod); dbDisconnect(geo) }, add = TRUE)

copy_row <- function(test, table, where, params) {
  df <- dbGetQuery(prod, sprintf("SELECT * FROM %s WHERE %s", table, where), params = params)
  if (nrow(df)) {
    existing <- dbGetQuery(test, sprintf("SELECT * FROM %s LIMIT 0", table))
    df <- df[, intersect(names(existing), names(df)), drop = FALSE]
    dbWriteTable(test, table, df, append = TRUE)
  }
  nrow(df)
}

for (analysis_id in ids) {
  msg("=== %s ===", analysis_id)
  row <- dbGetQuery(prod, "SELECT s.*, r.model AS run_model, r.effort AS run_effort,
    r.design_src AS run_design_src, r.prompt_hash AS run_prompt_hash,
    r.snapshot AS run_snapshot
    FROM de_script s JOIN de_codegen_run r ON r.run_id = s.run_id
    WHERE s.analysis_id = ?", params = list(analysis_id))
  if (nrow(row) != 1L) stop("no stored design for ", analysis_id, call. = FALSE)
  if (row$status[[1]] != "validated")
    stop(analysis_id, " is not validated (status=", row$status[[1]], ")", call. = FALSE)

  outdir <- deg_unit_dir(analysis_id)
  dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

  # --- the generated code, verbatim ------------------------------------------
  code <- row$script[[1]]
  stopifnot(identical(stage2_hash(code), row$code_hash[[1]]))
  writeLines(c(
    sprintf("# LLM-generated declarative design for %s", analysis_id),
    sprintf("# run_id      %s", row$run_id[[1]]),
    sprintf("# model       %s (effort %s)", row$run_model[[1]], row$run_effort[[1]]),
    sprintf("# design_src  %s", row$run_design_src[[1]]),
    sprintf("# code_hash   %s", row$code_hash[[1]]),
    sprintf("# generated   %s", row$run_at[[1]]),
    "# Verbatim as stored; any reformatting would change code_hash.",
    "", code), file.path(outdir, "design.R"))

  # --- brief, canonical design, colData ---------------------------------------
  unit <- data.frame(gse = row$gse[[1]], organism = row$organism[[1]],
                     platform = row$platform[[1]], analysis_id = analysis_id,
                     gsms_json = row$gsms_json[[1]], stringsAsFactors = FALSE)
  u <- prepare_analysis_unit(geo, unit)
  if (u$brief_hash != row$brief_hash[[1]])
    stop("brief hash changed since codegen; the design is stale", call. = FALSE)

  writeLines(c(
    sprintf("<!-- brief_hash %s (stored %s) -->", u$brief_hash, row$brief_hash[[1]]),
    sprintf("<!-- mode reanalyse, snapshot %s -->", GEOMETADB_SNAPSHOT),
    "", u$brief), file.path(outdir, "brief.md"))

  canonical <- validate_stored_design(code, u)
  ch <- attr(canonical, "canonical_hash")
  if (ch != row$canonical_hash[[1]])
    stop("canonical hash disagrees with the stored value", call. = FALSE)
  writeLines(stage2_json(list(analysis_id = analysis_id, canonical_hash = ch,
                              design = canonical), pretty = TRUE),
             file.path(outdir, "canonical.json"))

  cd <- canonical_coldata(canonical, u)
  raw <- u$samples[match(cd$.gsm, u$samples$gsm), , drop = FALSE]
  design_cols <- setdiff(names(cd), ".gsm")
  tsv <- data.frame(gsm = cd$.gsm, title = raw$title,
                    source_name = raw$source_name_ch1,
                    characteristics = raw$characteristics_ch1,
                    cd[, design_cols, drop = FALSE], stringsAsFactors = FALSE)
  write.table(tsv, file.path(outdir, "coldata.tsv"), sep = "\t",
              row.names = FALSE, quote = TRUE, na = "")

  # --- isolated store, rebuilt for THIS unit only -----------------------------
  test_db <- deg_store(analysis_id)
  unlink(paste0(test_db, c("", "-wal", "-shm")))
  test <- dbConnect(SQLite(), test_db)
  invisible(dbExecute(test, "PRAGMA journal_mode=WAL"))
  invisible(init_execution_store(test))
  copy_row(test, "de_script", "analysis_id = ?", list(analysis_id))
  copy_row(test, "de_codegen_run", "run_id = ?", list(row$run_id[[1]]))
  dbDisconnect(test)

  msg("%s: %d samples, %d contrast(s), canonical %s",
      analysis_id, nrow(u$samples), length(canonical$contrasts), substr(ch, 1, 12))
  for (cc in canonical$contrasts)
    msg("  contrast %s: %s  %s vs %s  (n=%d)  formula %s", cc$contrast_id,
        cc$factor, cc$numerator, cc$denominator, length(cc$included_gsms),
        cc$raw_execution$formula)
  msg("  exported -> %s/  (store %s)", outdir, basename(test_db))
}
