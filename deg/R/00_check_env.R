#!/usr/bin/env Rscript

# deg/R/00_check_env.R -- hard preflight for a Stage-3 execution run.
#
# Read-only and side-effect free: it opens no store for write, calls no LLM, and
# fits nothing.  Exits nonzero on the first unmet requirement so it can gate a
# batch launcher.  This is also the script to run on an HPC node before submitting
# the full sweep -- every check below is one the executor performs implicitly and
# reports only as a mid-run error.
#
# Usage (from the repository root):
#   Rscript deg/R/00_check_env.R [analysis_id ...]
#
# With no analysis_id it checks packages and data files only.  With one or more, it
# additionally verifies each unit is validated and that its codegen provenance still
# matches the current constants -- the same gate execute_one() enforces at
# R/execute_deseq2.R:162-170 -- and requires only the ARCHS4 matrices those units
# actually need.

source("deg/R/deg_common.R")

args <- commandArgs(trailingOnly = TRUE)
ids <- args[!grepl("^--", args)]
failures <- character()

note <- function(fmt, ...) cat(sprintf(fmt, ...), "\n", sep = "")
fail <- function(fmt, ...) failures <<- c(failures, sprintf(fmt, ...))

check <- function(label, ok, detail = "") {
  note("  [%s] %-34s %s", if (ok) "ok" else "FAIL", label, detail)
  if (!ok) fail("%s%s", label, if (nzchar(detail)) paste0(" (", detail, ")") else "")
  invisible(ok)
}

# ------------------------------------------------------------------ R and packages --

note("R: %s", R.version.string)
note("wd: %s", getwd())
note("")
note("Packages")

# Executor dependency set.  ashr rather than apeglm is deliberate: the shrinkage
# estimator is pinned by STAGE2_LFC_SHRINK_TYPE in R/execute_deseq2.R, and apeglm is
# NOT required.  SummarizedExperiment is only reached on the interaction path
# (interaction_contrast_vector) but ships with DESeq2 anyway.  edgeR supplies the
# low-count pre-filter (stage2_gene_filter) and is a PRODUCTION dependency of
# R/stage2_common.R, not a deg/-only one: a bulk node without it fails inside every
# contrast rather than here.
REQUIRED_PKGS <- c("DBI", "RSQLite", "jsonlite", "digest", "filelock",
                   "rhdf5", "DESeq2", "edgeR", "ashr", "SummarizedExperiment",
                   "matrixStats")

for (p in REQUIRED_PKGS) {
  have <- requireNamespace(p, quietly = TRUE)
  check(p, have, if (have) as.character(packageVersion(p)) else "not installed")
}

# ------------------------------------------------------------------ data files --

note("")
note("Data files")

size_of <- function(f) sprintf("%.1f GB  %s", file.size(f) / 1024^3, f)

DATA_FILES <- c(GEOmetadb = "data/GEOmetadb/GEOmetadb.sqlite",
                stage2_store = "data/geomine_stage2.sqlite")
for (nm in names(DATA_FILES)) {
  f <- DATA_FILES[[nm]]
  ok <- file.exists(f)
  check(nm, ok, if (ok) size_of(f) else f)
}

# Only the matrices the requested units actually need.  A node staging one organism
# should not fail preflight for the other; with no units named, require at least one
# so a bare environment check still catches an empty data/external.
present <- vapply(DEG_H5, file.exists, logical(1))
if (length(ids)) {
  for (org in unique(vapply(ids, function(i) deg_id_parts(i)$organism, character(1)))) {
    f <- unname(DEG_H5[org])            # NA, not an error, for an unknown organism
    check(paste0("archs4_", org), !is.na(f) && file.exists(f),
          if (!is.na(f) && file.exists(f)) size_of(f)
          else if (is.na(f)) "no ARCHS4 matrix is configured for this organism"
          else paste("required by a named unit:", f))
  }
} else {
  for (org in names(DEG_H5))
    note("  [%s] %-34s %s", if (present[[org]]) "ok" else "--", paste0("archs4_", org),
         if (present[[org]]) size_of(DEG_H5[[org]]) else paste("absent:", DEG_H5[[org]]))
  check("archs4_any", any(present),
        if (any(present)) paste(names(present)[present], collapse = ", ")
        else "no ARCHS4 matrix under data/external/ARCHS4")
}

if (length(failures)) {
  note("")
  note("PREFLIGHT FAILED (%d): %s", length(failures), paste(failures, collapse = "; "))
  quit(status = 1L)
}

# ------------------------------------------------------------------ provenance --

# Sourced only after the file checks pass: stage2_common.R reads the GEOmetadb
# metaInfo table at load time to resolve GEOMETADB_SNAPSHOT.
suppressPackageStartupMessages(source("R/stage2_common.R"))

note("")
note("Provenance constants")
note("  DESIGN_SRC      %s", DESIGN_SRC)
note("  EXECUTION_SRC   %s", EXECUTION_SRC)
note("  STAGE2_MODEL    %s (effort %s)", STAGE2_MODEL, STAGE2_EFFORT)
note("  prompt_hash     %s", CURRENT_STAGE2_PROMPT_HASH)
note("  snapshot        %s", GEOMETADB_SNAPSHOT)

# Read, do not assume.  Falling back to the literal "ashr" on error made the
# preflight report the expected value precisely when it could not verify it.
shrink <- tryCatch({
  e <- new.env(); sys.source("R/execute_deseq2.R", envir = e, toplevel.env = e)
  get("STAGE2_LFC_SHRINK_TYPE", envir = e)
}, error = function(e) NULL)
check("lfc_shrinkage", identical(shrink, "ashr"),
      if (is.null(shrink)) "could not read STAGE2_LFC_SHRINK_TYPE" else shrink)

# ------------------------------------------------------------------ units --

if (length(ids)) {
  note("")
  note("Analysis units")
  con <- dbConnect(SQLite(), "data/geomine_stage2.sqlite", flags = SQLITE_RO)
  on.exit(dbDisconnect(con), add = TRUE)
  for (id in ids) {
    row <- dbGetQuery(con, "SELECT s.status, s.organism, s.n_samples, s.n_contrasts,
      r.model, r.effort, r.design_src, r.prompt_hash, r.snapshot
      FROM de_script s JOIN de_codegen_run r ON r.run_id = s.run_id
      WHERE s.analysis_id = ?", params = list(id))
    if (nrow(row) != 1L) { check(id, FALSE, "no stored design"); next }
    stale <- c(
      if (row$status != "validated") paste0("status=", row$status),
      if (row$design_src != DESIGN_SRC) "design_src",
      if (row$model != STAGE2_MODEL) "model",
      if (row$effort != STAGE2_EFFORT) "effort",
      if (row$prompt_hash != CURRENT_STAGE2_PROMPT_HASH) "prompt_hash",
      if (row$snapshot != GEOMETADB_SNAPSHOT) "snapshot")
    check(id, !length(stale),
          if (length(stale)) paste("stale:", paste(stale, collapse = ",")) else
            sprintf("%s, %d samples, %d contrast(s)", row$organism,
                    row$n_samples, row$n_contrasts))
  }

  note("")
  note("Unit params (deg/units/)")
  for (id in ids) {
    f <- deg_params_path(id)
    if (!file.exists(f)) {
      note("  [--] %-34s %s", id, "no params file; defaults only")
      next
    }
    p <- tryCatch(deg_params(id), error = function(e) conditionMessage(e))
    check(basename(f), is.list(p),
          if (is.list(p)) sprintf("%d section(s): %s", length(p),
                                  paste(names(p), collapse = ", ")) else p)
  }
}

note("")
if (length(failures)) {
  note("PREFLIGHT FAILED (%d): %s", length(failures), paste(failures, collapse = "; "))
  quit(status = 1L)
}
note("PREFLIGHT OK")
