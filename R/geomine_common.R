#!/usr/bin/env Rscript

# geomine_common.R — shared helpers for the GEOmine annotation + reanalysis
# pipeline. Sourced by annotate_gse.R (metadata -> LLM annotation) and
# run_llm_deseq2.R (brief -> LLM-derived design -> generated DESeq2 code).
#
# Two data sources, joined on GSM accession (a primary key, never on title):
#   GEOmetadb.sqlite   study + sample metadata for every GEO series (offline)
#   ARCHS4 *.h5        uniformly-reprocessed read counts (human/mouse)
#
# Nothing here calls an LLM or a network service; it is pure local I/O plus the
# deterministic design analysis that becomes the LLM's input and, later, the
# DESeq2 colData.

suppressPackageStartupMessages({
  library(DBI)
  library(RSQLite)
})

# ------------------------------------------------------------------ config --

GEOMETADB   <- Sys.getenv("GEOMINE_GEOMETADB", "data/GEOmetadb/GEOmetadb.sqlite")
# Override the derived store for isolated benchmarks. The source GEOmetadb stays
# fixed and read-only; only our regenerable outputs move.
STORE_DB    <- Sys.getenv("GEOMINE_STORE_DB", "data/geomine.sqlite")
ARCHS4_H5   <- c(human = "data/external/ARCHS4/human_gene_v2.latest.h5",
                 mouse = "data/external/ARCHS4/mouse_gene_v2.latest.h5")

# Every GSM present in the ARCHS4 matrices, cached to disk. Rebuilt whenever an
# h5 file is newer than the cache.
ARCHS4_GSM_CACHE <- "data/cache/archs4_gsms.rds"

# GEOmetadb gsm columns carried into the attribute set alongside the parsed
# characteristics blob. Instrument/library vary within a series often enough to
# matter as candidate technical covariates, so they are triaged, not assumed
# constant. (GEOmetadb, unlike the series matrix, has no instrument_model.)
GEO_TECH_COLS <- c("source_name_ch1", "organism_ch1", "molecule_ch1", "gpl")

# Sentinel for a characteristic a sample simply does not carry. Absence is kept
# as a *level* (not converted to real NA and dropped): submitters routinely
# annotate only the treated arm, so the blank samples are usually the control,
# and dropping them would collapse a real two-group design. Rendered as "NA" in
# the brief so it reads as missing, not as a genuine category, and the prompts
# (annotate_gse.R, run_llm_deseq2.R) are told never to contrast against it.
# Collision note: a real characteristic value that is literally "NA" becomes
# indistinguishable from absence — vanishingly rare, and such a value almost
# always means "not applicable" anyway, so folding it into absence is harmless.
ABSENT <- "NA"

MAX_PAIR_TABLES <- 8

# Default cap on per-sample rows in a LABEL-mode brief; override per call with
# build_brief(max_sample_rows=) / brief_for(max_sample_rows=). Reanalysis is
# NEVER capped (default Inf) — it judges replication per level, so it must see
# every analysable sample. Curation does not: the vocabulary of every
# characteristic already appears ABOVE the table, with counts over the whole
# series, capped or not.
#
# This is a cost decision against a brutal distribution — measured on the
# snapshot, 4.7% of series hold 57.5% of all GSMs (286,148 series, median 10
# samples, p99 400, max 16,971). Total table rows across GEO by cap: 40 -> 4.4M,
# 100 -> 5.7M, 500 -> 7.7M, uncapped 10.3M. 500 truncates only 0.8% of series and
# costs 1.76x the rows of a 40-cap, which buys real per-sample title coverage on
# the mid-size series where curation signal actually lives.
MAX_LABEL_SAMPLE_ROWS <- 500

# treatment_protocol_ch1 is free-text prose, not a design factor, so it is never
# added to GEO_TECH_COLS / the triage. It is surfaced separately: constant across
# a series -> the "Constant" block; varying -> a per-sample column in the Samples
# table. Capped so a pathological multi-KB blob cannot dominate the prompt (the
# 100-GSE test set maxes at ~1.3 KB, so nothing real is truncated here).
MAX_PROTOCOL_CHARS <- 1200

BLOCK_NAME_HINTS <- c("subject", "donor", "patient", "individual", "participant",
                      "replicate", "litter", "animal", "volunteer", "twin", "pair")

# ----------------------------------------------------------------- helpers --

msg <- function(...) message(sprintf(...))

`%||%` <- function(a, b) if (is.null(a) || length(a) == 0 || is.na(a[1])) b else a

# Squeeze embedded tabs/newlines so a value cannot shift a TSV column or break a
# markdown line.
flatten_ws <- function(x) {
  x <- gsub("[\t\r\n]+", " ", as.character(x))
  trimws(gsub(" {2,}", " ", x))
}

# Normalise a characteristic key into a bare tag: "cell line" -> "cell_line".
norm_tag <- function(x) {
  x <- tolower(trimws(as.character(x)))
  x <- gsub(" ", "_", x)
  gsub("[^a-z0-9_]", "", x)
}

# Normalise a string for tolerant matching against a title or characteristic:
# case, spacing and punctuation are noise, so "LCL-161" and "lcl 161" agree.
#
# EXCEPT a +/- at a token boundary, which is not punctuation but part of the level
# NAME: "Wnt+" vs "Wnt-" (and CD4+/CD4-, ER+/ER-, +dox/-dox) differ ONLY by that
# sign, and stripping it collapsed both to "wnt" — every sample then matched
# whichever pattern was tried first, so the factor came out constant and its
# contrasts died with no error. A sign flanked by alphanumerics on BOTH sides is a
# separator ("LCL-161", "MDA-MB-231", "5-FU") and is still dropped; one at a
# boundary is spelled out so the two arms stay distinguishable.
#
# Diacritics fold to ASCII first: "naïve" used to lose the accented letter entirely
# ("nave") and so never matched a plan level "naive".
#
# Both sides of every comparison pass through here, so any deterministic transform
# preserves matching — only the collisions it removes change behaviour.
squash <- function(x) {
  x <- as.character(x)
  ascii <- iconv(x, to = "ASCII//TRANSLIT")
  x <- ifelse(is.na(ascii), x, ascii)   # unfoldable input keeps its raw form
  x <- tolower(x)
  x <- gsub("(?<![a-z0-9])\\+|\\+(?![a-z0-9])", "plus", x, perl = TRUE)
  x <- gsub("(?<![a-z0-9])-|-(?![a-z0-9])", "minus", x, perl = TRUE)
  gsub("[^a-z0-9]", "", x)
}

# R-safe column name that keeps duplicates visible rather than silently made
# unique (a reused title should fall back to accessions, not become "x_1").
clean_names <- function(x) {
  x <- tolower(trimws(as.character(x)))
  x <- gsub("[^a-z0-9]+", "_", x)
  x <- gsub("^_+|_+$", "", x)
  x[is.na(x) | x == ""] <- "sample"
  x
}

# --------------------------------------------------------- GEOmetadb reads --

open_geometadb <- function(path = GEOMETADB) {
  if (!file.exists(path)) stop("GEOmetadb not found: ", path, call. = FALSE)
  dbConnect(SQLite(), path, flags = SQLITE_RO)
}

# Read the snapshot identifier from the database itself. A copied constant can
# silently survive a GEOmetadb refresh and make output rows claim the wrong
# source provenance. `metaInfo` is GEOmetadb's own snapshot metadata and is the
# single source of truth used by annotation, codegen, and execution.
geometadb_snapshot <- function(path = GEOMETADB) {
  con <- open_geometadb(path)
  on.exit(dbDisconnect(con), add = TRUE)
  info <- dbGetQuery(con,
    "SELECT value FROM metaInfo WHERE name='creation timestamp'")$value
  info <- trimws(as.character(info))
  if (length(info) != 1L || is.na(info) || !nzchar(info))
    stop("GEOmetadb metaInfo has no unique creation timestamp: ", path,
         call. = FALSE)
  info
}

# Study-level fields. One row; the gse table is authoritative and series-wide.
get_study <- function(con, gse) {
  df <- dbGetQuery(con,
    "SELECT gse, title, summary, overall_design, type, pubmed_id,
            submission_date, last_update_date, contributor
     FROM gse WHERE gse = ?", params = list(gse))
  if (nrow(df) == 0) stop("No gse row for ", gse, call. = FALSE)
  as.list(df[1, ])
}

# GEO SuperSeries detection from a get_study() list. GEOmetadb did NOT import the
# SOFT `Series_relation` field, so the authoritative subseries list is unavailable
# offline; we key instead on the boilerplate GEO auto-writes for a super. The
# reliable signal is overall_design == "Refer to individual Series" (exact match
# to structural sample-partition detection, 12/12 on the 100-GSE test set). Older
# records use other explicit umbrella boilerplates, call themselves an umbrella,
# or put "SuperSeries" at the start of the title. Do NOT match any mention of
# "SuperSeries"/"SubSeries":
# constituent Series often say "This series is part of a SuperSeries", and that
# broad fallback falsely classified real children as umbrellas. A super bundles
# heterogeneous subseries into one sample bag. Stage 1 labels and tags the
# umbrella as a searchable record; Stage 2 skips it independently so reanalysis
# does not double-count the GSMs.
is_superseries <- function(study) {
  od <- tolower(flatten_ws(study$overall_design %||% ""))
  sm <- tolower(flatten_ws(study$summary %||% ""))
  ti <- tolower(flatten_ws(study$title %||% ""))
  txt <- paste(sm, od)
  grepl("^refer to (the )?individual series", od) ||
    grepl("this super ?series is composed of (the )?sub-?series", txt) ||
    grepl("this super ?series is an umbrella", txt) ||
    grepl("this reference series links data in (the )?following related series", txt) ||
    grepl("^super ?series([_: -]|$)", ti)
}

# Every sample of a series, in accession order. Joined via gse_gsm because a
# gsm's own series_id is a comma-joined blob.
get_samples <- function(con, gse) {
  df <- dbGetQuery(con,
    "SELECT s.gsm, s.title, s.source_name_ch1, s.organism_ch1,
            s.characteristics_ch1, s.molecule_ch1, s.gpl,
            s.treatment_protocol_ch1
     FROM gsm s JOIN gse_gsm m ON s.gsm = m.gsm
     WHERE m.gse = ? ORDER BY s.gsm", params = list(gse))
  df
}

# --------------------------------------------------- sample attribute mining --

# Parse one GEOmetadb characteristics_ch1 blob ("key: value;\tkey: value") into
# a named list. GEOmetadb stores the raw blob, not the series-matrix's split
# ":ch1" columns, so we do the splitting the series matrix would have done.
parse_characteristics <- function(blob) {
  kv <- list()
  if (is.na(blob) || !nzchar(blob)) return(kv)
  for (part in unlist(strsplit(as.character(blob), "\n|;"))) {
    part <- trimws(part)
    if (!nzchar(part) || !grepl(":", part)) next
    k <- norm_tag(sub(":.*$", "", part))
    v <- flatten_ws(sub("^[^:]*:", "", part))
    if (nzchar(k) && nzchar(v) && is.null(kv[[k]])) kv[[k]] <- v
  }
  kv
}

# Per-sample key/value list: parsed characteristics first, then the technical
# columns as fallback keys (only if not already supplied by a characteristic).
sample_attrs <- function(samples) {
  tech <- intersect(GEO_TECH_COLS, colnames(samples))
  lapply(seq_len(nrow(samples)), function(i) {
    kv <- parse_characteristics(samples$characteristics_ch1[i])
    for (cc in tech) {
      v <- flatten_ws(samples[[cc]][i])
      k <- norm_tag(sub("_ch1$", "", cc))
      if (!is.na(v) && nzchar(v) && is.null(kv[[k]])) kv[[k]] <- v
    }
    kv
  })
}

# Value of one key across samples, blanks -> ABSENT (a level, see above).
attr_column <- function(attrs, key) {
  v <- vapply(attrs, function(kv) kv[[key]] %||% NA_character_, character(1))
  v[is.na(v) | !nzchar(v)] <- ABSENT
  v
}

# Split keys into model-relevant buckets: a constant field cannot be a term; a
# field unique to every sample is an identifier, not a factor.
triage_attrs <- function(attrs, n) {
  keys <- unique(unlist(lapply(attrs, names)))
  out <- list(varying = character(), constant = character(), ident = character())
  for (k in keys) {
    lv <- unique(attr_column(attrs, k))
    if (length(lv) <= 1) {
      out$constant <- c(out$constant, k)
    } else if (length(lv) == n && n > 2) {
      out$ident <- c(out$ident, k)
    } else {
      out$varying <- c(out$varying, k)
    }
  }
  out
}

# Classify how two factors relate: can both enter a model? Shape of the cross-tab
# decides. ALIASED/NESTED mean one determines the other; only field names can say
# whether that is a redundant relabel or a real confound, so the notes ask the
# reader (here, the LLM) to supply that.
classify_pair <- function(a, b) {
  tab <- table(a, b)
  row_uni <- all(rowSums(tab > 0) == 1)
  col_uni <- all(colSums(tab > 0) == 1)
  if (row_uni && col_uni)
    return(list(verdict = "ALIASED", tab = tab,
      note = "split the samples identically; include only one, or their effects cannot be separated."))
  if (row_uni || col_uni)
    return(list(verdict = "NESTED", tab = tab,
      note = "one refines the other; the finer factor absorbs the coarser, do not fit both."))
  expected <- outer(rowSums(tab), colSums(tab)) / sum(tab)
  if (all(abs(tab - expected) < 1e-8))
    return(list(verdict = "orthogonal", tab = tab,
      note = "perfectly balanced; both effects estimable independently."))
  if (all(tab > 0))
    return(list(verdict = "crossed", tab = tab,
      note = "every combination observed but unbalanced; both estimable, not orthogonal."))
  list(verdict = "incomplete", tab = tab,
    note = "some combinations unobserved; main effects may be estimable, the interaction is not.")
}

named_blocks <- function(varying) {
  varying[vapply(varying, function(k)
    any(vapply(BLOCK_NAME_HINTS, function(h) grepl(h, k, fixed = TRUE), logical(1))),
    logical(1))]
}

# Infer a blocking variable (subject/donor) from titles: strip each factor value
# from the title, group by the residue. Heuristic, labelled as such downstream.
infer_blocking <- function(titles, attrs, varying) {
  resid <- squash(titles)
  for (k in varying) {
    vals <- attr_column(attrs, k)
    for (i in seq_along(resid)) {
      if (identical(vals[i], ABSENT)) next
      tok <- squash(vals[i])
      if (!is.na(tok) && nchar(tok) >= 2 && grepl(tok, resid[i], fixed = TRUE))
        resid[i] <- sub(tok, "", resid[i], fixed = TRUE)
    }
  }
  if (all(nchar(resid) == 0)) return(NULL)
  sizes <- table(resid)
  n_groups <- length(sizes)
  if (n_groups < 2 || n_groups == length(titles)) return(NULL)
  if (length(unique(as.integer(sizes))) != 1) return(NULL)
  k_rep <- unique(as.integer(sizes))
  if (k_rep < 2) return(NULL)
  crossing <- vapply(varying, function(kk) {
    vals <- attr_column(attrs, kk)
    all(vapply(split(vals, resid), function(v) length(unique(v)) == length(v), logical(1)))
  }, logical(1))
  list(block = resid, n_groups = n_groups, k = k_rep, crosses = varying[crossing])
}

# ----------------------------------------------------------- markdown brief --

# Build the LLM-facing brief as a single string (never written to disk — it is
# reconstructed from GEOmetadb on demand, so only annotations are persisted).
#
# TWO MODES, because the two stages need different things from the same metadata:
#
#   "reanalyse" — describes the series that can actually be FITTED. ARCHS4-absent
#     samples are already gone (brief_for), the mechanical design analysis is
#     included, and every sample is listed so replication is judged honestly.
#
#   "label" — describes the series as GEO published it. No counts involvement at
#     all, no design analysis, and the sample table is capped. Curation must cover
#     every series regardless of whether it can be reanalysed.
#
# The two modes produce DIFFERENT briefs for the same GSE, so their `brief_hash`
# values differ. That is correct: they are different inputs. Do not "fix" the
# mismatch by sharing a hash — change-detection is per stage.
build_brief <- function(gse, study, samples, attrs, tri, blocking, archs4 = NULL,
                        mode = c("reanalyse", "label"),
                        max_sample_rows = NULL) {
  mode <- match.arg(mode)
  label_mode <- identical(mode, "label")
  if (is.null(max_sample_rows))
    max_sample_rows <- if (label_mode) MAX_LABEL_SAMPLE_ROWS else Inf
  n <- nrow(samples)
  L <- character()
  add <- function(...) L <<- c(L, ...)

  add(paste0("# ", gse), "", paste0("*", flatten_ws(study$title), "*"), "")

  add("## Study", "")
  org <- paste(unique(na.omit(samples$organism_ch1)), collapse = ", ")
  if (!nzchar(org)) org <- "unknown"
  add(paste0("- Organism: ", org))
  add(paste0("- Samples: ", n))
  if (label_mode && n == 0L)
    add("- NOTE: GEOmetadb has study-level metadata for this Series but no joinable sample records; curate only what the study metadata supports.")
  # Say so when the series is larger than what is analysable, so the count above
  # reads as the real denominator. Only hint at a second assay when the excluded
  # fraction is large: a couple of missing samples just means ARCHS4 did not
  # process them, and asserting "a different assay" there would be wrong.
  if (!is.null(archs4) && !is.na(archs4$n_avail) &&
      archs4$n_avail > 0 && archs4$n_avail < archs4$n_total) {
    n_out <- archs4$n_total - archs4$n_avail
    add(sprintf(paste0("- NOTE: the GEO series holds %d samples; only the %d listed here have ",
                       "ARCHS4 RNA-seq counts and can be analysed. The other %s EXCLUDED ",
                       "everywhere in this brief (sample table, varying/constant triage, ",
                       "pairing) — judge replication and abstention over the %d shown, not %d.%s"),
                archs4$n_total, archs4$n_avail,
                if (n_out == 1) "one is" else sprintf("%d are", n_out),
                archs4$n_avail, archs4$n_total,
                if (n_out >= archs4$n_total / 3)
                  " An excluded fraction this large usually means the series bundles a second, non-RNA assay."
                else ""))
  }
  if (!is.null(archs4) && !is.na(archs4$n_avail) && archs4$n_avail == 0)
    add("- NOTE: none of these samples have ARCHS4 RNA-seq counts, so none can be reanalysed.")
  add(paste0("- Type: ", flatten_ws(study$type %||% "unknown")))
  if (!is.na(study$pubmed_id) && nzchar(as.character(study$pubmed_id)))
    add(paste0("- PubMed: ", study$pubmed_id))
  add(paste0("- Submitted: ", flatten_ws(study$submission_date %||% "unknown")))
  add("", "### Summary", "", flatten_ws(study$summary %||% "Not stated."), "")
  add("### Overall design", "",
      flatten_ws(study$overall_design %||% "Not stated."), "")

  # Treatment protocol is prose, not a factor: decide once whether it is constant
  # across the series (-> Constant block) or differs per sample (-> Samples table).
  prot <- if (!is.null(samples$treatment_protocol_ch1)) {
    p <- flatten_ws(samples$treatment_protocol_ch1)
    p[is.na(p) | !nzchar(p)] <- ABSENT
    p
  } else NULL
  prot_present  <- !is.null(prot) && any(prot != ABSENT)
  prot_constant <- prot_present && length(unique(prot)) == 1L
  # A varying protocol becomes a per-sample COLUMN in reanalyse mode, where its
  # dose/time prose disambiguates a factor level. In label mode it is listed ONCE
  # as its distinct values: measured over a 120-series sample, a protocol varies in
  # only 5% of series and then has a median of 2 distinct values, so repeating a
  # ~1KB blob down 40 rows costs four figures at 280k scale and says nothing new.
  prot_varies   <- prot_present && length(unique(prot)) > 1L && !label_mode
  prot_multi    <- prot_present && length(unique(prot)) > 1L && label_mode
  cap_prot <- function(x) {
    x <- gsub("|", "/", x, fixed = TRUE)   # a bare pipe would split the md cell
    if (nchar(x) > MAX_PROTOCOL_CHARS)
      x <- paste0(substr(x, 1, MAX_PROTOCOL_CHARS), " …[truncated]")
    x
  }

  # Constant fields once; varying fields as candidate factors.
  add("## Sample characteristics", "")
  const_lines <- vapply(tri$constant, function(k)
    paste0("- `", k, "`: ", unique(na.omit(attr_column(attrs, k)))[1]),
    character(1))
  if (prot_constant)
    const_lines <- c(const_lines,
                     paste0("- `treatment_protocol`: ", cap_prot(prot[1])))
  if (prot_multi) {
    u <- unique(prot[prot != ABSENT])
    const_lines <- c(const_lines, paste0(
      "- `treatment_protocol` (", length(u), " distinct across samples): ",
      paste0(vapply(u, cap_prot, character(1)), collapse = " || ")))
  }
  if (length(const_lines) > 0) {
    add("Constant across all samples:")
    add(unname(const_lines))
    add("")
  }
  if (length(tri$varying) > 0) {
    add("Varies across samples (candidate design factors):")
    has_absent <- FALSE
    for (k in tri$varying) {
      tb <- table(attr_column(attrs, k))
      if (ABSENT %in% names(tb)) has_absent <- TRUE
      add(paste0("- `", k, "`: ",
                 paste0(names(tb), " (n=", as.integer(tb), ")", collapse = ", ")))
    }
    add("")
    if (has_absent) {
      add(paste0("`", ABSENT, "` means GEO carries no value for that sample — it is ",
                 "NOT a biological group. Do not use it as a reference level or a ",
                 "contrast side, and do not count it toward a level's replication. ",
                 "Submitters often annotate only the treated arm, so these samples ",
                 "are frequently the control; infer the true grouping from the ",
                 "titles/design, and abstain if no clear counterpart exists."), "")
    }
  } else {
    add("No characteristic varies across samples; any grouping is in the titles or design prose.", "")
  }
  if (length(tri$ident) > 0)
    add(paste0("Unique per sample (identifiers, not factors): ",
               paste0("`", tri$ident, "`", collapse = ", ")), "")
  if (prot_varies)
    add(paste0("`treatment_protocol` differs across samples — shown per-sample ",
               "in the Samples table below. It is descriptive prose (dose, time, ",
               "vehicle), not a design factor; use it to interpret the factor ",
               "levels, not as a model term."), "")

  # Factor relationships (only the constraining ones, capped). DESIGN ANALYSIS —
  # omitted in label mode, which is not choosing factors or contrasts.
  if (!label_mode && length(tri$varying) >= 2) {
    add("## Factor relationships (mechanical)", "")
    combos <- utils::combn(tri$varying, 2, simplify = FALSE)
    cls <- lapply(combos, function(p)
      classify_pair(attr_column(attrs, p[1]), attr_column(attrs, p[2])))
    sev <- c(ALIASED = 1, NESTED = 2, incomplete = 3, crossed = 4, orthogonal = 5)
    ord <- order(sev[vapply(cls, function(x) x$verdict, character(1))])
    keep <- if (length(combos) > MAX_PAIR_TABLES) ord[seq_len(MAX_PAIR_TABLES)] else ord
    for (i in keep) {
      p <- combos[[i]]; cl <- cls[[i]]
      add(paste0("- `", p[1], "` x `", p[2], "` — ", cl$verdict, ": ", cl$note))
    }
    add("")
  }

  # Blocking / pairing. DESIGN ANALYSIS — omitted in label mode for the same reason.
  if (!label_mode) {
  add("## Blocking / pairing (mechanical)", "")
  named <- named_blocks(tri$varying)
  if (length(named) > 0)
    add(paste0("GEO names a repeated-measures field: ",
               paste0("`", named, "`", collapse = ", "), "."), "")
  if (is.null(blocking) && length(named) == 0) {
    add("No repeated structure detected in titles and no field names one.", "")
  } else if (!is.null(blocking)) {
    add(paste0("Heuristic: titles collapse into ", blocking$n_groups,
               " groups of ", blocking$k,
               " once factor values are stripped — signature of a paired design.",
               if (length(blocking$crosses) > 0)
                 paste0(" Within each group these factors differ: ",
                        paste0("`", blocking$crosses, "`", collapse = ", "), ".")
               else " (no factor varies cleanly within a group, weakening the case.)"),
        "")
  }
  }

  # Per-sample table (GSM key + title + varying factor values). Over the cap the
  # rows are a RANDOM sample, not the first N: GEO series are typically ordered by
  # group, so a head-N slice can show one arm only and hide the contrast entirely.
  # A random draw covers the design space. The distinct values of every varying
  # field, with counts over the WHOLE series, are already listed above, so a
  # truncated table costs curation nothing beyond per-sample titles.
  #
  # The draw is SEEDED FROM THE ACCESSION, because the brief must stay a pure
  # function of (snapshot, generator, gse) — that is what lets it go unstored and
  # `brief_hash` drive change detection. An unseeded sample would give the same
  # study a new hash every run. The global RNG is saved and restored so a caller
  # mid-sequence (select_gses.R draws its test set) is not perturbed.
  add("## Samples", "")
  idx <- seq_len(n)
  if (n > max_sample_rows) {
    old_seed <- if (exists(".Random.seed", .GlobalEnv))
      get(".Random.seed", .GlobalEnv) else NULL
    set.seed(suppressWarnings(as.integer(sub("^GSE", "", toupper(gse)))) %||% 1L)
    idx <- sort(sample.int(n, max_sample_rows))
    if (is.null(old_seed)) suppressWarnings(rm(".Random.seed", envir = .GlobalEnv))
    else assign(".Random.seed", old_seed, envir = .GlobalEnv)
    add(sprintf(paste0("Showing a random sample of %d of the %d samples (seeded by ",
                       "accession, so it is stable across runs). The value counts ",
                       "under \"Varies across samples\" above cover all %d."),
                max_sample_rows, n, n), "")
  }
  hdr <- c("gsm", "title", tri$varying, if (prot_varies) "treatment_protocol")
  add(paste0("| ", paste(hdr, collapse = " | "), " |"))
  add(paste0("|", paste(rep("---", length(hdr)), collapse = "|"), "|"))
  for (i in idx) {
    row <- c(samples$gsm[i], flatten_ws(samples$title[i]),
             vapply(tri$varying, function(k) attr_column(attrs, k)[i], character(1)),
             if (prot_varies) cap_prot(prot[i]))
    add(paste0("| ", paste(row, collapse = " | "), " |"))
  }
  add("")
  paste(L, collapse = "\n")
}

# Assemble everything the brief needs for one series, from GEOmetadb alone.
#
# mode="label" (curation, ~280k series) NEVER consults ARCHS4. Gating labels on
# counts availability would silently drop most of GEO: only ~74k series are in
# ARCHS4 at all, so ~74%% of the corpus would go unlabelled, and the rest would be
# described by their analysable subset rather than as published. Curation covers
# every series regardless of organism, platform, or whether we can reanalyse it.
brief_for <- function(con, gse, mode = c("reanalyse", "label"),
                      max_sample_rows = NULL) {
  mode <- match.arg(mode)
  study <- get_study(con, gse)
  samples <- get_samples(con, gse)
  if (nrow(samples) == 0 && !identical(mode, "label"))
    stop("No samples for ", gse, call. = FALSE)

  # Only samples with ARCHS4 counts can ever reach DESeq2, so every replication
  # judgement — above all rule 7's "abstain if a group has <2 samples" — has to be
  # made over THOSE. A series bundling a non-RNA assay (RNA + genomic DNA is the
  # common case: GSE213402 40 GSMs -> 20, GSE222932 51 -> 22) otherwise looks up to
  # twice as replicated as it is, and the model green-lights contrasts whose arms
  # collapse to n=1 once the counts are joined.
  #
  # Drop the unusable samples rather than annotate them, so the sample table, the
  # varying/constant triage and the blocking heuristic all describe the analysable
  # series. The count that was dropped still reaches the brief: it is the signal
  # that the series is a multi-assay bundle.
  a4 <- NULL
  if (!identical(mode, "label")) {
    a4 <- archs4_split(samples$gsm)
    if (!is.null(a4$keep) && any(a4$keep) && !all(a4$keep)) {
      samples <- samples[a4$keep, , drop = FALSE]
    }
  }

  attrs <- sample_attrs(samples)
  tri <- triage_attrs(attrs, nrow(samples))
  blocking <- tryCatch(infer_blocking(samples$title, attrs, tri$varying),
                       error = function(e) NULL)
  list(brief = build_brief(gse, study, samples, attrs, tri, blocking, a4, mode,
                           max_sample_rows = max_sample_rows),
       study = study, samples = samples, attrs = attrs, tri = tri,
       blocking = blocking, archs4 = a4)
}

# --------------------------------------------------------- ARCHS4 counts ----

# series_id is a comma-joined list, so match on word boundaries: a bare grepl for
# GSE9838 would also hit GSE98386.
# The set of GSMs that have ARCHS4 counts, unioned across the organism files so a
# mixed-organism series needs no organism guess. NULL when no h5 is present, which
# callers read as "availability unknown" and must not treat as "nothing available".
#
# Memoised per process AND persisted, because pulling the accession vector out of
# the HDF5 file takes seconds: the annotation batch would otherwise repeat it once
# per study, across every forked worker.
.archs4_cache <- new.env(parent = emptyenv())

archs4_gsm_set <- function(files = ARCHS4_H5, cache_path = ARCHS4_GSM_CACHE) {
  if (!is.null(.archs4_cache$gsms)) return(.archs4_cache$gsms)
  files <- files[file.exists(files)]
  if (length(files) == 0) return(NULL)
  fresh <- !is.null(cache_path) && file.exists(cache_path) &&
           file.mtime(cache_path) > max(file.mtime(files))
  if (fresh) {
    set <- tryCatch(readRDS(cache_path), error = function(e) NULL)
  } else set <- NULL
  if (is.null(set)) {
    set <- unique(unlist(lapply(files, function(f)
      as.character(rhdf5::h5read(f, "meta/samples/geo_accession"))), use.names = FALSE))
    rhdf5::H5close()
    if (!is.null(cache_path)) {
      dir.create(dirname(cache_path), recursive = TRUE, showWarnings = FALSE)
      tryCatch(saveRDS(set, cache_path), error = function(e) NULL)
    }
  }
  .archs4_cache$gsms <- set
  set
}

# Split a series' samples into the ones DESeq2 could actually use and the rest.
# Returns NULL for `keep` when availability is unknown (no h5 present).
archs4_split <- function(gsms) {
  set <- archs4_gsm_set()
  if (is.null(set)) return(list(keep = NULL, n_total = length(gsms), n_avail = NA_integer_))
  keep <- gsms %in% set
  list(keep = keep, n_total = length(gsms), n_avail = sum(keep))
}

archs4_index <- function(h5file, gse) {
  series <- as.character(rhdf5::h5read(h5file, "meta/samples/series_id"))
  idx <- grep(paste0("\\b", gse, "\\b"), series, ignore.case = TRUE)
  idx
}

# Counts (genes x samples) for one series from an ARCHS4 h5. Returns NULL rather
# than stopping when the series is absent, so a batch can skip it.
archs4_counts <- function(h5file, gse) {
  idx <- archs4_index(h5file, gse)
  if (length(idx) == 0) return(NULL)
  gsms  <- as.character(rhdf5::h5read(h5file, "meta/samples/geo_accession"))[idx]
  genes <- as.character(rhdf5::h5read(h5file, "meta/genes/ensembl_gene"))
  expr <- rhdf5::h5read(h5file, "data/expression", index = list(idx, NULL))
  expr <- t(expr)
  rownames(expr) <- genes
  colnames(expr) <- gsms
  if (anyDuplicated(rownames(expr)))
    expr <- rowsum(expr, group = rownames(expr), reorder = FALSE)
  rhdf5::H5close()
  storage.mode(expr) <- "integer"
  list(counts = expr, gsms = gsms)
}

# Counts for one series without knowing which organism matrix holds it: try the
# organism's h5 first, then the other. organism_ch1 is free text and a series can
# be mixed or mislabelled, so the fallback is what actually finds the counts —
# never assume the human matrix. Returns NULL when neither has the series.
archs4_counts_auto <- function(gse, organism = NULL) {
  is_mouse <- !is.null(organism) &&
    grepl("mus|mouse", paste(organism, collapse = " "), ignore.case = TRUE)
  order_h5 <- if (is_mouse) ARCHS4_H5[c("mouse", "human")] else ARCHS4_H5[c("human", "mouse")]
  for (h5 in order_h5) if (file.exists(h5)) {
    a4 <- tryCatch(archs4_counts(h5, gse), error = function(e) NULL)
    if (!is.null(a4)) return(a4)
  }
  NULL
}

# All series present in one ARCHS4 matrix (unique GSE accessions across samples).
archs4_series <- function(h5file) {
  series <- as.character(rhdf5::h5read(h5file, "meta/samples/series_id"))
  toks <- unlist(strsplit(series, "[^A-Za-z0-9]+"))
  sizes <- table(toupper(toks[grepl("^GSE[0-9]+$", toks, ignore.case = TRUE)]))
  data.frame(gse = names(sizes), n_archs4 = as.integer(sizes),
             stringsAsFactors = FALSE)
}

# Which series the reanalysis stage is ALLOWED to attempt — decided mechanically,
# with no LLM output involved.
#
# This is the whole eligibility rule: a series is a candidate iff ARCHS4 holds
# enough uniformly-processed samples for it to be fitted. Membership in ARCHS4
# already implies RNA-seq of a supported organism, so no assay or organism
# judgement is needed on top. Curation (`annotation`) is a SEARCH INDEX and is
# never consulted here — the two stages share only the brief.
#
# MIN_N is the harness's own floor: build_dds() refuses fewer than 4 joinable
# samples, and a contrast needs >=2 per arm, so anything under 4 cannot produce a
# result regardless of design. Series absent from GEOmetadb are dropped because
# brief_for() could not build a brief for them anyway.
#
# NOTE the counts here are ARCHS4-side and can EXCEED the joinable total: a
# mixed-organism series is counted in both matrices. Over-inclusion is safe (the
# study is skipped later at the <4 join check); under-inclusion would silently
# lose studies, which is why this sums rather than intersects.
ARCHS4_MIN_N <- 4L

archs4_eligible <- function(geo_con = NULL, min_n = ARCHS4_MIN_N,
                            files = ARCHS4_H5) {
  files <- files[file.exists(files)]
  if (length(files) == 0)
    stop("no ARCHS4 h5 present — cannot resolve eligibility (looked for: ",
         paste(ARCHS4_H5, collapse = ", "), ")", call. = FALSE)
  per <- lapply(files, archs4_series)
  all <- do.call(rbind, per)
  n   <- tapply(all$n_archs4, all$gse, sum)
  out <- data.frame(gse = names(n), n_archs4 = as.integer(n),
                    stringsAsFactors = FALSE)
  out <- out[out$n_archs4 >= min_n, , drop = FALSE]
  if (!is.null(geo_con)) {
    in_geo <- dbGetQuery(geo_con, "SELECT gse FROM gse")$gse
    out <- out[out$gse %in% in_geo, , drop = FALSE]
  }
  out[order(out$gse), , drop = FALSE]
}

# ------------------------------------------------- colData materialisation --

# What a pattern_map sample means when it matches NO pattern.
#
# A rule-5c split maps only the token that is PRESENT ("DHA"), so the vehicle
# samples match nothing — yet they are the baseline arm, not missing annotations.
# The level naming that arm ("none") therefore never appears in `map`, and before
# this it fell through to ABSENT, making the reference / every denominator / every
# stratum level unresolvable: the control arm of a compound-split factorial design
# could not be referenced at all.
#
# `source$absent_level` names that arm explicitly. Older annotations that predate
# the field are recovered by inference: a reference_level the map never PRODUCES
# can only describe the unmatched samples. When the reference IS among the mapped
# values (a fully enumerated factor like 6hrs/24hrs) every sample should carry a
# token, so a non-match is a genuinely missing value and stays ABSENT — keeping
# rule 3b's distinction between "baseline arm" and "no annotation" intact.
absent_level <- function(factor) {
  # JSON null reaches us as NULL or as an empty list depending on the parser, so
  # flatten to a plain scalar before testing rather than indexing a list.
  scalar <- function(x) {
    x <- unlist(x, use.names = FALSE)
    if (length(x) == 0) return(NA_character_)
    x <- as.character(x[1])
    if (is.na(x) || !nzchar(x)) NA_character_ else x
  }
  src <- factor$source
  explicit <- scalar(src$absent_level)
  if (!is.na(explicit)) return(explicit)
  ref <- scalar(factor$reference_level)
  if (is.na(ref)) return(ABSENT)
  mapped <- unique(as.character(unlist(src$map, use.names = FALSE)))
  if (ref %in% mapped) ABSENT else ref
}

# Turn one LLM-defined design_factor into a per-GSM vector, keyed on gsm. Two
# source shapes: pull a parsed characteristic by key, or map distinct sample
# patterns (title/source_name) to levels. Never emits per-sample cells from the
# LLM — the values come from the metadata, deterministically.
factor_values <- function(factor, samples, attrs) {
  src <- factor$source
  gsms <- samples$gsm
  if (identical(src$type, "characteristic")) {
    key <- norm_tag(src$key)
    v <- attr_column(attrs, key)
    if (all(v == ABSENT)) return(NULL)     # key not actually present
    return(setNames(v, gsms))
  }
  if (identical(src$type, "pattern_map")) {
    # from="characteristic" (rule 5c's compound split) reads the NAMED characteristic,
    # not the title. This used to fall through to samples$title, so the split read the
    # wrong field entirely: over the v6 run, 20 of 34 such factors resolved differently
    # than the characteristic they name. The Stage-2 codegen always read it correctly,
    # so this closes the last gap between the two executors.
    field <- if (identical(src$from, "source_name")) samples$source_name_ch1
             else if (identical(src$from, "characteristic")) attr_column(attrs, norm_tag(src$key))
             else samples$title
    nm  <- factor$name %||% "?"
    lc  <- tolower(as.character(field))   # raw: punctuation preserved
    hay <- squash(field)                  # fallback: punctuation stripped
    out <- rep(NA_character_, length(gsms))
    # Longest patterns first so "control_2" wins over "control".
    pats <- names(src$map)
    pats <- pats[order(nchar(pats), decreasing = TRUE)]

    # Two patterns that normalise to the SAME token but name DIFFERENT levels are
    # indistinguishable: whichever is tried first silently claims every sample of
    # both. resolve_level refuses ambiguity for exactly this reason — a dropped
    # factor is safe, a mis-assigned one is silent garbage — so refuse here too.
    # (Patterns colliding onto the SAME level stay harmless: several spellings of
    # one arm.)
    toks <- squash(pats)
    for (d in unique(toks[duplicated(toks)])) {
      same <- pats[toks == d]
      lv <- unique(as.character(unlist(src$map[same], use.names = FALSE)))
      if (length(lv) > 1) {
        msg("  !! factor '%s': patterns %s all normalise to '%s' but name different levels (%s) - factor dropped",
            nm, paste(sQuote(same), collapse = ", "), d, paste(lv, collapse = " / "))
        return(NULL)
      }
    }

    # Squashed matching stays PRIMARY: absorbing spacing and punctuation drift is
    # the whole point, and submitters produce plenty (GSE214654's cell_type holds
    # both "Day 90 Tomato+" and "Day90 Tomato+", which only a space-insensitive
    # match unites).
    #
    # But squashing can also over-match: GSE226982 maps dose as "L,"/"M,"/"H,",
    # and dropping the comma leaves "l", which matched the l inside "CTRL" —
    # swallowing the entire control arm. The two cases are told apart by the
    # factor's OWN declaration. An explicit `absent_level` means "some samples
    # deliberately match nothing", so that arm must not be eroded by fuzzy
    # matching: a sample carrying no RAW evidence of any pattern stays unmatched.
    # With `absent_level` null the map claims to enumerate every level, so the
    # tolerant match applies unrestricted.
    # (tolower + fixed=TRUE, never fixed=TRUE with ignore.case=TRUE — R silently
    # ignores ignore.case then, making the match case-sensitive.)
    explicit_absent <- length(unlist(src$absent_level, use.names = FALSE)) > 0
    eligible <- rep(TRUE, length(hay))
    if (explicit_absent) {
      eligible <- rep(FALSE, length(lc))
      for (p in pats) {
        lp <- tolower(p)
        if (nzchar(lp)) eligible <- eligible | grepl(lp, lc, fixed = TRUE)
      }
    }

    for (p in pats) {
      tok <- squash(p)
      if (!nzchar(tok)) next
      out[is.na(out) & eligible & grepl(tok, hay, fixed = TRUE)] <- src$map[[p]]
    }

    # Belt and braces: if an absent_level was declared and NOTHING ended up
    # unmatched, that arm has no samples at all and the patterns are over-matching
    # in some way the raw-evidence rule above did not catch. Refuse rather than
    # emit a factor whose control arm silently vanished.
    if (explicit_absent && !any(is.na(out))) {
      msg("  !! factor '%s': absent_level '%s' declared but every sample matched a pattern - factor dropped",
          nm, unlist(src$absent_level, use.names = FALSE)[1])
      return(NULL)
    }
    out[is.na(out)] <- absent_level(factor)

    # A declared level that no sample carries is usually one the model invented,
    # but it can also mean another pattern stole its samples. The contrast against
    # it drops either way, so say so rather than refuse.
    declared <- as.character(unlist(factor$levels, use.names = FALSE))
    empty <- declared[!(squash(declared) %in% squash(unique(out)))]
    if (length(empty))
      msg("  !  factor '%s': declared level(s) %s match no sample (data levels: %s)",
          nm, paste(sQuote(empty), collapse = ", "),
          paste(unique(out), collapse = " | "))

    return(setNames(out, gsms))
  }
  NULL
}
