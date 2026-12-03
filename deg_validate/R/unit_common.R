#!/usr/bin/env Rscript

# unit_common.R — shared loading for the deg_validate audit scripts.
#
# Everything dataset-specific is read from a stored unit's RESULT artifacts:
#   canonical.json  design — factors, raw->level maps, and per contrast the
#                   frozen `included_gsms`, `adjusters` and `strata`
#   coldata.tsv     production's materialized levels, used only as a cross-check
#
# The sample->level assignment is re-derived from GEOmetadb through the design's
# own maps, so the mapping is audited rather than trusted.
#
# Sourced by audit_unit.R and compare_filters.R; both live in deg_validate/R/,
# so the repo root is two levels up from the CALLING script.

suppressPackageStartupMessages({
  library(DBI); library(RSQLite); library(rhdf5); library(jsonlite); library(digest)
})

REPO_ROOT <- Sys.getenv("GEOMINE_ROOT", normalizePath(file.path(dirname(
               sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])),
               "..", ".."), mustWork = FALSE))
GEOMETADB <- file.path(REPO_ROOT, "data/GEOmetadb/GEOmetadb.sqlite")
ARCHS4_H5 <- c(human = file.path(REPO_ROOT, "data/external/ARCHS4/human_gene_v2.latest.h5"),
               mouse = file.path(REPO_ROOT, "data/external/ARCHS4/mouse_gene_v2.latest.h5"))
ABSENT <- "NA"   # the pipeline's sentinel for a field a sample does not carry

# GEOmetadb stores characteristics as a ";"-delimited "key: value" blob. The
# design references normalized key names, so normalize the same way.
#
# "The same way" is exact, not approximate: production's norm_tag() maps SPACES to
# "_" and DELETES every other non-alphanumeric. Collapsing all punctuation to "_"
# instead -- which this did -- turns "genotype/variation" into "genotype_variation"
# where the design says "genotypevariation", so derive() finds no key, every sample
# becomes the ABSENT sentinel, and the factor silently comes out all-NA. It is a
# retyped copy rather than an import because this tool must not share code with the
# pipeline it audits; the all-NA guard in derive() is what keeps a future drift loud.
norm_key <- function(x) {
  x <- tolower(trimws(x))
  gsub("[^a-z0-9_]", "", gsub(" ", "_", x))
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

# Loads design, colData (independently derived + cross-checked) and counts.
load_unit <- function(analysis_id, verbose = TRUE) {
  prod_dir <- file.path(REPO_ROOT, "deg", analysis_id)
  if (!dir.exists(prod_dir)) stop("no stored unit at ", prod_dir, call. = FALSE)
  design <- fromJSON(file.path(prod_dir, "canonical.json"), simplifyDataFrame = FALSE)$design
  GSE <- design$gse

  con <- dbConnect(SQLite(), GEOMETADB, flags = SQLITE_RO); on.exit(dbDisconnect(con), add = TRUE)
  gsm_meta <- dbGetQuery(con, "
    SELECT g.gsm, g.title, g.source_name_ch1, g.gpl, g.characteristics_ch1
    FROM gse_gsm j JOIN gsm g ON j.gsm=g.gsm
    WHERE j.gse=? ORDER BY g.gsm", params = list(GSE))
  stopifnot(nrow(gsm_meta) > 0)

  # Scope: the unit's own samples. A series routinely carries GSMs the unit
  # excludes -- assay arms with no ARCHS4 counts, or raw values the design does
  # not map -- and demanding a level for those would fail on samples no fit sees.
  prod_cd <- read.delim(file.path(prod_dir, "coldata.tsv"), stringsAsFactors = FALSE,
                        na.strings = character(0), check.names = FALSE)
  missing <- setdiff(prod_cd$gsm, gsm_meta$gsm)
  if (length(missing)) stop("unit GSM(s) absent from GEOmetadb: ",
                            paste(missing, collapse = ", "), call. = FALSE)
  if (verbose) cat(sprintf("series has %d GSM(s); unit analyses %d\n",
                           nrow(gsm_meta), nrow(prod_cd)))
  gsm_meta <- gsm_meta[match(prod_cd$gsm, gsm_meta$gsm), ]
  chars <- lapply(gsm_meta$characteristics_ch1, parse_chars); names(chars) <- gsm_meta$gsm

  # Whitespace normalisation for the non-characteristic sources, matching what the
  # design's raw values were mapped from.
  flat_ws <- function(x) trimws(gsub(" {2,}", " ", gsub("[\t\r\n]+", " ", as.character(x))))

  derive <- function(f) {
    # source_kind is part of the design, and a factor read off the TITLE or the
    # source name is not exotic: 7 of the 61 factors across the stored units use
    # one. Handling only "characteristic" silently produced an all-NA column for
    # each of them, which the mismatch check then failed to notice.
    kind <- if (is.null(f$source_kind)) "characteristic" else f$source_kind
    raw <- switch(kind,
      characteristic = vapply(chars, function(cc) {
        v <- cc[[f$source_field]]; if (is.null(v)) ABSENT else v }, character(1)),
      title          = flat_ws(gsm_meta$title),
      source_name    = flat_ws(gsm_meta$source_name_ch1),
      sample_column  = {
        if (!f$source_field %in% names(gsm_meta))
          stop(sprintf("factor %s: sample_column '%s' is not a loaded GSM column",
                       f$name, f$source_field), call. = FALSE)
        flat_ws(gsm_meta[[f$source_field]])
      },
      stop(sprintf("factor %s: unsupported source_kind '%s'", f$name, kind), call. = FALSE))
    raw[is.na(raw) | !nzchar(raw)] <- ABSENT
    map <- setNames(vapply(f$map, `[[`, character(1), "level"),
                    vapply(f$map, `[[`, character(1), "raw"))
    lvl <- unname(map[raw]); lvl[is.na(lvl) & raw == ABSENT] <- ABSENT
    if (anyNA(lvl)) stop(sprintf("factor %s: raw value(s) not in the design map: %s", f$name,
                                 paste(unique(raw[is.na(lvl)]), collapse = " | ")), call. = FALSE)
    out <- factor(lvl, levels = unlist(f$levels))
    # A factor no sample matched is a LOOKUP failure, not data. Left alone it is an
    # all-NA column that the mismatch check below cannot see (NA != "WT" is NA, and
    # which() drops it), so the audit reports "0 mismatch" on a factor it never
    # derived. Refuse instead.
    if (all(is.na(out)))
      stop(sprintf("factor %s: no sample matched source_field '%s' -- available keys: %s",
                   f$name, f$source_field,
                   paste(sort(unique(unlist(lapply(chars, names)))), collapse = ", ")),
           call. = FALSE)
    out
  }
  cd <- data.frame(gsm = gsm_meta$gsm, stringsAsFactors = FALSE)
  for (f in design$factors) cd[[f$name]] <- derive(f)
  rownames(cd) <- cd$gsm

  mism <- 0L
  for (nm in vapply(design$factors, `[[`, character(1), "name")) {
    if (!nm %in% names(prod_cd)) next
    mine <- as.character(cd[prod_cd$gsm, nm])
    # is.na() first: `NA != "WT"` is NA and which() DROPS it, so a derivation that
    # produced nothing at all used to count as zero disagreements.
    bad <- which(is.na(mine) | mine != prod_cd[[nm]])
    mism <- mism + length(bad)
  }
  if (verbose) cat(sprintf("level mapping re-derived from GEOmetadb: %d factor(s), %d sample(s), %d mismatch vs coldata.tsv\n",
                           length(design$factors), nrow(prod_cd), mism))
  if (mism) stop("independent level derivation disagrees with the stored colData", call. = FALSE)

  h5 <- ARCHS4_H5[[design$organism]]
  if (is.null(h5) || !file.exists(h5)) stop("no ARCHS4 matrix for ", design$organism, call. = FALSE)
  idx <- grep(paste0("\\b", GSE, "\\b"), as.character(h5read(h5, "meta/samples/series_id")))
  if (!length(idx)) stop("series absent from the ARCHS4 matrix", call. = FALSE)
  a4 <- as.character(h5read(h5, "meta/samples/geo_accession"))[idx]
  genes <- as.character(h5read(h5, "meta/genes/ensembl_gene"))
  symb  <- as.character(h5read(h5, "meta/genes/symbol"))
  expr <- t(h5read(h5, "data/expression", index = list(idx, NULL)))
  rownames(expr) <- genes; colnames(expr) <- a4; H5close()
  if (anyDuplicated(rownames(expr))) expr <- rowsum(expr, rownames(expr), reorder = FALSE)
  storage.mode(expr) <- "integer"
  if (verbose) cat(sprintf("ARCHS4: %d genes x %d samples\n", nrow(expr), ncol(expr)))

  list(analysis_id = analysis_id, prod_dir = prod_dir, design = design, gse = GSE,
       colData = cd, prod_colData = prod_cd, counts = expr,
       symbol = setNames(symb, genes))
}

# The fit inputs for one contrast: its frozen sample set, its formula, and the
# UNFILTERED counts. Gene filtering is left to the caller so filters can be
# compared on identical inputs.
fit_inputs <- function(u, ct) {
  gsms <- unlist(ct$included_gsms)
  x <- u$colData[gsms, , drop = FALSE]
  # The modifier is part of the MODEL, not just of the contrast vector: production
  # fits ~factor * modifier. Omitting it here fitted a main-effects-only model and
  # then read an interaction off it, so every interaction contrast was audited
  # against the wrong fit.
  is_int <- identical(ct$type, "interaction") && !is.null(ct$modifier_factor)
  vars <- c(unlist(ct$adjusters), ct$factor, if (is_int) ct$modifier_factor)
  # A stratum can leave an adjuster constant; a one-level factor cannot enter a
  # formula, so drop it rather than failing on rank.
  keep <- vars[vapply(vars, function(v) nlevels(droplevels(x[[v]])) > 1, logical(1))]
  for (v in keep) x[[v]] <- droplevels(x[[v]])
  crossed <- is_int && all(c(ct$factor, ct$modifier_factor) %in% keep)
  rhs <- if (crossed)
    paste(c(setdiff(keep, c(ct$factor, ct$modifier_factor)),
            paste(ct$factor, "*", ct$modifier_factor)), collapse = " + ")
  else paste(keep, collapse = " + ")
  form <- as.formula(paste("~", rhs))
  mm <- model.matrix(form, x)
  if (qr(mm)$rank < ncol(mm)) stop("model matrix is rank deficient", call. = FALSE)
  list(gsms = gsms, colData = x, formula = form, mm = mm,
       counts = u$counts[, gsms, drop = FALSE], dropped = setdiff(vars, keep))
}

# edgeR's effective smallest group size for a design matrix: the reciprocal of
# the largest leverage. For a one-factor design this is exactly the smallest
# group's n; with adjusters it is the design's effective replication.
min_sample_size <- function(mm, large.n = 10, min.prop = 0.7) {
  n <- 1 / max(stats::hat(mm))
  if (n > large.n) large.n + (n - large.n) * min.prop else n
}

# The same capped smallest-group rule, from a grouping factor rather than a
# design matrix. Preferred: a single-sample nuisance level drives max(hat()) to
# 1 and silently turns the design-based version into "expressed anywhere".
min_sample_size_group <- function(g, large.n = 10, min.prop = 0.7) {
  tb <- table(droplevels(as.factor(g)))
  n <- min(tb[tb > 0])
  if (n > large.n) large.n + (n - large.n) * min.prop else as.numeric(n)
}
