#!/usr/bin/env Rscript

# deg/R/test_deg_common.R -- hermetic tests for the general harness plumbing.
#
# Arguments, analysis-id parsing, params lookup, output paths, ARCHS4 locations.
# Reads no database, no h5, and no network.  The analysis helpers 03/04/05 were
# built on are tested next to them, in
# deg/case_studies/GSE100088__archs4_rnaseq__mouse/test_case_common.R.
#
#   Rscript deg/R/test_deg_common.R

source("deg/R/deg_common.R")

fails <- 0L
ok <- function(label, cond) {
  if (!isTRUE(cond)) fails <<- fails + 1L
  cat(sprintf("[%s] %s\n", if (isTRUE(cond)) "ok" else "FAIL", label))
}
errs <- function(expr) inherits(tryCatch(expr, error = function(e) e), "error")

# ------------------------------------------------------------- argument parse --

ok("analysis_id: bare word", identical(deg_analysis_id(c("GSE1__p__mouse")), "GSE1__p__mouse"))
ok("analysis_id: not confused by a flag value",
   identical(deg_analysis_id(c("--expect-down", "MED12", "GSE1__p__mouse")), "GSE1__p__mouse"))
ok("analysis_id: id before flags", identical(
  deg_analysis_id(c("GSE1__p__mouse", "--genes", "MED12")), "GSE1__p__mouse"))
ok("analysis_id: empty argv errors", errs(deg_analysis_id(character())))
ok("analysis_id: flags only errors", errs(deg_analysis_id(c("--force"))))

ok("id parts", identical(deg_id_parts("GSE100088__archs4_rnaseq__mouse"),
                         list(gse = "GSE100088", platform = "archs4_rnaseq", organism = "mouse")))
ok("id parts: malformed errors", errs(deg_id_parts("GSE100088")))

ok("chr: comma string", identical(deg_chr("a, b ,c"), c("a", "b", "c")))
ok("chr: json array", identical(deg_chr(list("a", "b")), c("a", "b")))
ok("chr: NULL and empty", identical(deg_chr(NULL), character()) &&
     identical(deg_chr(list()), character()) && identical(deg_chr(""), character()))

# ------------------------------------------------------------------ params --

P <- list(crosscheck = list(pos_pattern = "CrePOS", min_margin = 0.1),
          compare = list(expect_down = list("MED12")))
ok("param: dotted path", identical(deg_param(P, "crosscheck.pos_pattern"), "CrePOS"))
ok("param: missing leaf is default", identical(deg_param(P, "crosscheck.nope", "d"), "d"))
ok("param: missing branch is default", identical(deg_param(P, "nope.nope", "d"), "d"))
ok("param: empty params", identical(deg_param(list(), "a.b", "d"), "d"))

ok("setting: flag beats params",
   identical(deg_setting(c("--pos-pattern", "X"), "--pos-pattern", P,
                         "crosscheck.pos_pattern"), "X"))
ok("setting: params beat default",
   identical(deg_setting(character(), "--pos-pattern", P, "crosscheck.pos_pattern", "D"),
             "CrePOS"))
ok("setting: default when neither",
   identical(deg_setting(character(), "--nope", P, "a.b", "D"), "D"))
ok("setting: absent everywhere is NULL",
   is.null(deg_setting(character(), "--nope", P, "a.b")))

# -------------------------------------------------------------------- paths --

ok("store is per unit, inside the unit directory",
   identical(deg_store("GSE1__p__mouse"), "deg/GSE1__p__mouse/stage2_test.sqlite"))
ok("params path", identical(deg_params_path("GSE1__p__mouse"), "deg/units/GSE1__p__mouse.json"))

ok("h5: unknown organism errors rather than subscript-out-of-bounds",
   errs(deg_h5("rat")))

cat(sprintf("\n%s\n", if (fails) sprintf("FAILED: %d check(s)", fails) else "all checks passed"))
if (fails) quit(status = 1L)
