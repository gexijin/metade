#!/usr/bin/env Rscript

# deg/R/deg_common.R -- plumbing shared by the general harness (00, 01, 02).
#
# WHAT BELONGS HERE
#
# Arguments, analysis-id parsing, output paths, the per-unit store path, the params
# lookup, and the ARCHS4 matrix locations.  Nothing here knows what an experiment
# is: no characteristics parsing, no expression matrix reading, no gene lookup, no
# statistics.  Every per-dataset fact -- which gene is the positive control, which
# submitter table to fetch, which column-name regex encodes the condition -- lives
# in deg/units/<analysis_id>.json and reaches the scripts through deg_params().
#
# A dataset-specific constant appearing in deg/R/ is a bug in this design.
#
# WHAT DOES NOT BELONG HERE, AND WHY
#
# The analysis helpers that 03/04/05 were built on -- characteristics parsing,
# Jaccard, the ARCHS4 readers, the coldata reader, gene-symbol resolution -- live in
# deg/case_studies/<analysis_id>/case_common.R instead.  They were written around
# GSE100088 and carry its shape; see the header there.  That file sources this one,
# so the two never disagree about a path or an id.
#
# deg/units/*.json and deg/case_studies/ are tracked; deg/<analysis_id>/ is a
# gitignored output directory.  Audit INPUTS are reproducible from git, audit
# OUTPUTS are not committed.
#
# This is harness code, NOT pipeline code: nothing here sources R/.  Sourcing it is
# inert.

suppressPackageStartupMessages({ library(jsonlite) })

DEG_ROOT  <- "deg"
DEG_UNITS <- file.path(DEG_ROOT, "units")

`%||%` <- function(x, y) if (is.null(x) || !length(x)) y else x

deg_say <- function(fmt, ...) cat(sprintf(fmt, ...), "\n", sep = "")

# ------------------------------------------------------------------ options --

deg_opt <- function(args, flag, default = NULL) {
  i <- match(flag, args)
  if (is.na(i) || i == length(args)) default else args[[i + 1L]]
}

deg_flag <- function(args, flag) flag %in% args

# The analysis_id is the first non-flag argument, so `--force` before the id is
# not silently taken as the id.
deg_analysis_id <- function(args) {
  if (!length(args)) stop("no analysis_id given", call. = FALSE)
  # A bare word that does NOT follow a flag.  Without the second condition,
  # `--expect-down MED12` would offer MED12 as an analysis_id.
  follows_flag <- c(FALSE, grepl("^--", head(args, -1L)))
  ids <- args[!grepl("^--", args) & !follows_flag]
  if (!length(ids)) stop("no analysis_id given", call. = FALSE)
  ids[[1]]
}

# Accepts a JSON array, a comma-separated string, or NULL, and always returns a
# character vector.  Params files and command lines therefore spell lists the same
# way from the caller's point of view.
deg_chr <- function(x) {
  if (is.null(x) || !length(x)) return(character())
  x <- as.character(unlist(x, use.names = FALSE))
  x <- trimws(unlist(strsplit(x, ",", fixed = TRUE)))
  x[!is.na(x) & nzchar(x)]
}

# ------------------------------------------------------------------ units --

deg_id_parts <- function(analysis_id) {
  p <- strsplit(analysis_id, "__", fixed = TRUE)[[1]]
  if (length(p) != 3L)
    stop("analysis_id must be <GSE>__<platform>__<organism>, got: ", analysis_id,
         call. = FALSE)
  list(gse = p[[1]], platform = p[[2]], organism = p[[3]])
}

deg_unit_dir <- function(analysis_id) file.path(DEG_ROOT, analysis_id)

# One isolated Stage-2 store PER UNIT, inside that unit's output directory.
#
# A single shared deg/stage2_test.sqlite was a footgun: exporting unit B wiped
# unit A's execution bookkeeping, after which A's bookkeeping check and its
# denominator lookup silently referred to a store that no longer described it.
# Per-unit stores also rehearse the HPC pattern more honestly -- a work-list slice
# travels with its unit.
deg_store <- function(analysis_id)
  file.path(deg_unit_dir(analysis_id), "stage2_test.sqlite")

deg_params_path <- function(analysis_id)
  file.path(DEG_UNITS, paste0(analysis_id, ".json"))

# Missing params file is not an error: a unit with no study-specific knowledge yet
# is exactly the common case, and every consumer has a defensible default.
deg_params <- function(analysis_id) {
  f <- deg_params_path(analysis_id)
  if (!file.exists(f)) return(list())
  p <- fromJSON(f, simplifyVector = FALSE)
  if (!is.null(p$analysis_id) && !identical(p$analysis_id, analysis_id))
    stop("params file names a different unit: ", p$analysis_id, " != ", analysis_id,
         call. = FALSE)
  p
}

# deg_param(p, "crosscheck.pos_pattern") -- dotted path, NULL when absent.
deg_param <- function(params, path, default = NULL) {
  v <- params
  for (k in strsplit(path, ".", fixed = TRUE)[[1]]) {
    if (!is.list(v) || is.null(v[[k]])) return(default)
    v <- v[[k]]
  }
  if (is.null(v) || !length(v)) default else v
}

# Resolution order: explicit command-line flag, then the unit's params file, then
# the built-in default.  A study-specific value can therefore be recorded once and
# still be overridden ad hoc while investigating.
deg_setting <- function(args, flag, params, path, default = NULL) {
  v <- deg_opt(args, flag)
  if (!is.null(v)) return(v)
  deg_param(params, path, default)
}

# ------------------------------------------------------------------ ARCHS4 --

DEG_H5 <- c(human = "data/external/ARCHS4/human_gene_v2.latest.h5",
            mouse = "data/external/ARCHS4/mouse_gene_v2.latest.h5")

deg_h5 <- function(organism) {
  if (!organism %in% names(DEG_H5))
    stop("no ARCHS4 matrix configured for organism '", organism, "'; deg/ covers ",
         paste(names(DEG_H5), collapse = "/"), call. = FALSE)
  f <- DEG_H5[[organism]]
  if (!file.exists(f)) stop("missing ARCHS4 matrix: ", f, call. = FALSE)
  f
}
