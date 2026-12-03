#!/usr/bin/env Rscript

# test_case_common.R -- hermetic tests for the GSE100088 case-study helpers.
#
# What is pinned here are failures the FIRST tested unit could not have revealed,
# because GSE100088 is uniform: every sample carries the same characteristic keys,
# the study has DEGs, it has one factor, and its positive control resolves to
# exactly one ARCHS4 row.  Each of those is the easy case, and each has a sibling
# that broke the harness on the very next unit.
#
#   Rscript deg/case_studies/GSE100088__archs4_rnaseq__mouse/test_case_common.R

source("deg/case_studies/GSE100088__archs4_rnaseq__mouse/case_common.R")

fails <- 0L
ok <- function(label, cond) {
  if (!isTRUE(cond)) fails <<- fails + 1L
  cat(sprintf("[%s] %s\n", if (isTRUE(cond)) "ok" else "FAIL", label))
}
errs <- function(expr) inherits(tryCatch(expr, error = function(e) e), "error")

# --------------------------------------------------- characteristics parsing --

CHAR <- c("strain: C57/Bl6N; age: P1; genotype: Control (CreNEG)",
          "strain: C57/Bl6N; age: P1; genotype: Med12cKO (CrePOS)",
          "strain: C57/Bl6N; age: P1")            # <- ragged: no genotype at all
pairs <- deg_characteristic_pairs(CHAR)

ok("pairs: keys lowercased and split",
   identical(sort(deg_characteristic_keys(pairs)), c("age", "genotype", "strain")))
ok("value_of: present keys resolve",
   identical(deg_characteristic_value(pairs, "strain"), rep("C57/Bl6N", 3)))

# The regression this file exists for.  p[["genotype"]] on an atomic named vector
# throws for the sample that lacks it, which aborted 03 before any fit on any
# series with ragged characteristics -- routine in GEO, absent from GSE100088.
ok("value_of: a key one sample lacks yields NA, not an error",
   identical(deg_characteristic_value(pairs, "genotype"),
             c("Control (CreNEG)", "Med12cKO (CrePOS)", NA_character_)))
ok("value_of: a key NO sample has yields all NA",
   identical(deg_characteristic_value(pairs, "treatment"), rep(NA_character_, 3)))
ok("value_of: case-insensitive on the key",
   identical(deg_characteristic_value(pairs, "GENOTYPE"),
             deg_characteristic_value(pairs, "genotype")))
ok("pairs: empty characteristics do not error",
   identical(deg_characteristic_value(deg_characteristic_pairs(c("", NA)), "x"),
             rep(NA_character_, 2)))

# --------------------------------------------------------------- jaccard ----

ok("jaccard: identical sets", identical(deg_jaccard(c("a", "b"), c("b", "a")), 1))
ok("jaccard: disjoint sets", identical(deg_jaccard("a", "b"), 0))
ok("jaccard: partial overlap", abs(deg_jaccard(c("a", "b"), "b") - 0.5) < 1e-12)
# Two empty DEG sets are perfect agreement.  Comparing NA to 1 made a correct null
# study report FAIL, and 04 exits nonzero on FAIL.
ok("jaccard: both empty is NA, not 0", is.na(deg_jaccard(character(), character())))
ok("jaccard: NA must be handled explicitly, not compared",
   isFALSE(isTRUE(deg_jaccard(character(), character()) == 1)) &&
     isTRUE(is.na(deg_jaccard(character(), character())) ||
              deg_jaccard(character(), character()) == 1))

# ---------------------------------------------------------- gene resolution --

SYM <- c("MED12", "NNT", "NNT", "ACTB")
BM  <- c(1063, 4500, 120, 90000)
ok("gene: unique symbol resolves cleanly",
   { h <- deg_resolve_gene(SYM, BM, "Med12"); h$index == 1L && h$n == 1L && !nzchar(h$note) })
ok("gene: absent symbol is reported, not silently row one",
   { h <- deg_resolve_gene(SYM, BM, "GAPDH"); is.na(h$index) && h$n == 0L })
# NNT really did resolve to two ARCHS4 rows with OPPOSITE fold changes in the first
# unit tested.  Taking row one would have made the sweep-wide positive-control
# screen report whichever the sort order happened to put first.
ok("gene: ambiguous symbol picks max baseMean and says so",
   { h <- deg_resolve_gene(SYM, BM, "nnt"); h$index == 2L && h$n == 2L && nzchar(h$note) })

ok("design cols exclude the metadata columns",
   identical(deg_design_cols(data.frame(gsm = 1, title = 1, source_name = 1,
                                        characteristics = 1, genotype = 1, dose = 1)),
             c("genotype", "dose")))
cat(sprintf("\n%s\n", if (fails) sprintf("FAILED: %d check(s)", fails) else "all checks passed"))
if (fails) quit(status = 1L)
