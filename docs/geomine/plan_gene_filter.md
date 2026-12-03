# Plan — replace `rowSums(counts) >= 10` with `edgeR::filterByExpr`

Self-contained execution plan. Everything needed to carry this out in a fresh
session is here: the evidence, the exact change sites, the parameters, and the
acceptance criteria with measured targets.

Status: **implemented 2026-08-09**, Steps 1–7 done and verified; Step 8 decided
below; Step 9 (corpus re-execution) not started. Written 2026-08-09; revised the
same day after a code review against the tree (interaction group rule, four
missing change sites, baseline-overwrite hazard, corrected sizing figure), then
again after implementation — see §8 for what the verification changed.

**Read §8 before trusting §4's calibration numbers.** The gene-count targets held
exactly; the DEG/baseMean/tail targets were measured at `sfType="ratio"` and
production now runs `"poscounts"`.

---

## 1. Why

`R/execute_deseq2.R:57` pre-filters with

```r
m <- counts[rowSums(counts)>=10L,,drop=FALSE]
```

an absolute threshold referencing neither library size nor sample count. Ten
counts spread one-per-sample across 44 samples passes; the same gene at 9 samples
does not. So the corpus's gene sets are not comparable across units, and the
threshold silently gets more permissive as a unit gets bigger — at 9 samples it
demands ~1.1 counts/sample, at 44 samples 0.23.

This is not cosmetic. The pre-filter feeds size-factor estimation, the dispersion
trend fit, and the number of tests entering BH.

Measured on `deg/GSE101132__archs4_rnaseq__human` (44 samples, median library
28.8M): 57,069 genes pass, **19.6% of them with baseMean < 1**, and 8 of 11
contrasts trip `stat_sanity`'s right-tail rule. That unit's stored verdict is
`FAIL` — and it is a **false FAIL**: restricting to baseMean > 5 flattens the tail
from 2.88 to 0.96, so it is a filtering artifact, not a misspecified model.

DESeq2's own independent filtering does not rescue this. On
`deg/GSE100009__archs4_rnaseq__human` it was discarding **more than half the gene
set** (18,334 and 19,040 of 36,372) on the low-signal contrasts to compensate.

---

## 2. What replaces it

`edgeR::filterByExpr(counts, group = <the contrast's factor>)`, which asks two
adaptive questions plus a floor:

```r
MinSampleSize <- min(tabulate(group))                     # smallest arm's n
if (MinSampleSize > large.n) MinSampleSize <- large.n + (MinSampleSize - large.n)*min.prop
CPM.Cutoff    <- min.count / median(lib.size) * 1e6       # "min.count reads in a median library"
keep.CPM        <- rowSums(cpm(y) >= CPM.Cutoff) >= MinSampleSize
keep.TotalCount <- rowSums(y) >= min.total.count
keep            <- keep.CPM & keep.TotalCount
```

The essential difference: `rowSums >= 10` is satisfied by counts *spread* across
samples; `filterByExpr` requires them *concentrated* — enough reads in at least a
full arm's worth of samples.

### Parameters (decided — use these, not edgeR's defaults)

| param | edgeR default | **use** |
|---|---|---|
| `min.count` | 10 | **5** |
| `min.total.count` | 15 | **10** |
| `min.prop` | 0.7 | **0.5** |
| `large.n` | 10 | 10 (default) |
| `lib.size` | `colSums(y)` | default — do **not** feed TMM factors; DESeq2 normalizes downstream and mixing two schemes buys nothing |

This is deliberately more permissive than edgeR's defaults. `min.total.count = 10`
also makes the new filter never stricter than the old one on the total-count
criterion, which keeps continuity with existing results.

### Use `group=`, never `design=`

`filterByExpr(design=mm)` computes `MinSampleSize <- 1/max(hat(design))`, which
**collapses to 1 whenever any nuisance level is a singleton**, silently disabling
the scaling. GSE101132's ragged `biological_replicate` (8 levels, several
appearing once) does exactly this: design → 1.00, group → 3.00. Measured
consequence: 46,064 genes and a right tail of 1.82, versus 38,461 and 1.21.

---

## 3. The group is already in the design — no codegen change needed

Verified across all 22 stored units / 104 contrasts / 56 distinct fits:

- Every contrast carries `factor`; **all 104 have `role == "primary"`**.
- **0 of 22 units** have one `(sample set, adjusters)` fit serving more than one
  contrast factor, so one fit ⇒ one unambiguous group.
- `MinSampleSize` ranges **2 to 836 and is never 1**, so the group-based filter
  never degenerates. (Measured with `group = <primary factor>`; the interaction
  rule below changes the group for 3 contrasts and Step 7 re-verifies those.)
- Computing it over *all* factor levels versus only the *contrasted arms* gives
  **identical values on all 56 fits**. Use the simple all-levels rule; it is
  cache-friendly and provably equivalent here.
- Only **8 of 104** contrasts exceed `large.n = 10` (values 11, 195×3, 198×3,
  836), so `min.prop` affects only those 8. For the other 96 it is inert.

At the call site (`R/execute_deseq2.R:218`) the contrast `c` is in scope and
`subcd` (line 214) is already `droplevels`'d to that fit's samples, so the group
comes straight off `subcd`. No prompt change, no re-codegen, no new stored field.

### Interactions need the CELL, not the marginal arm

`role == "primary"` is a statement about the *factor*, not the *contrast type*,
and it does not license `subcd[[c$factor]]` for every contrast. **3 of the 104**
deg contrasts are `contrast_type == "interaction"` — `GSE100082` ×2 and
`GSE100217` ×1, where it is that unit's ONLY contrast (4 of 205 in the production
store). For those the relevant replication is the 2×2 **cell**, not the primary
factor's marginal arm.

Concretely, in a 2×2 with n=3 per cell, `group = tnf_treatment` gives arms of 6
and 6, so `MinSampleSize = 6`; the cell group gives 3. The marginal rule then
demands a gene be expressed in ≥6 samples — and a gene expressed only in the
drug×mutant cell is *precisely the interaction signal being tested*. The
marginal group therefore preferentially filters away what the contrast exists to
find. Use

```r
interaction(subcd[[c$factor]], subcd[[c$modifier_factor]], drop = TRUE)
```

for interaction contrasts and the plain factor otherwise. Both branches live in
one helper (`stage2_filter_group`, Step 1) so the executor and
`deg_validate/R/compare_filters.R` cannot drift apart, and the dds cache key
(Step 3) must include `modifier_factor` as well as `factor` or two contrasts
with different cell groups can share a fit built under one of them.

---

## 4. Measured targets (acceptance criteria)

Gene counts, one fit per distinct sample set:

| unit | n | `rowSums>=10` | fbe default | **fbe chosen** |
|---|---|---|---|---|
| GSE100007 | 34 | 50,477 | 37,560 | **41,885** |
| GSE100009 | 8 | 32,682 | 22,098 | **24,975** |
| GSE100009 | 16 | 36,372 | 24,244 | **27,806** |
| GSE101132 | 44 | 57,069 | 38,461 | **46,574** |
| GSE214654 | 9 | 32,515 | 20,809 | **25,058** |

Calibration and power. **Measured at `sfType="ratio"`** — `compare_filters.R`'s
default, and the normalization the stored corpus was mostly built under. Step 2
migrates production to `"poscounts"`, which changes every number in this table
except the gene count. See §8.

| unit / contrast | filter | genes | baseMean<1 | padj=NA | DEG | right tail |
|---|---|---|---|---|---|---|
| GSE101132 `7917de88` | `rowSums>=10` | 57,069 | 19.6% | 3,320 | 3,481 | 2.88 |
| | fbe default | 38,461 | 0.1% | 0 | 3,052 | 1.21 |
| | **fbe chosen** | 46,574 | 4.2% | 0 | **3,488** | 1.68 |
| GSE214654 `1e5a5325` | `rowSums>=10` | 32,515 | 0.0% | 5,068 | 8,576 | 1.09 |
| | fbe default | 20,809 | 0.0% | 14 | 8,862 | 0.93 |
| | **fbe chosen** | 25,058 | 0.0% | 19 | **8,780** | 0.96 |

**The two "right tail" columns below are DIFFERENT statistics — do not compare
them to each other.** The one above is `compare_filters.R`'s
`hist[10] / mean(hist[5:7])`; the one below is `stat_sanity`'s
`hist[10] / mean(hist[3:9])`. Only the second is the rule with a 1.5 cutoff.

**`stat_sanity` under the exact stored rule** (`hist[10] > 1.5 * mean(hist[3:9])`),
all 11 GSE101132 contrasts:

| filter | genes | ushape stat (min–max) | contrasts failing |
|---|---|---|---|
| `rowSums>=10` | 57,069 | 1.24 – 2.76 | **8/11** (reproduces the stored FAIL) |
| fbe default | 38,461 | 0.70 – 1.24 | 0/11 |
| **fbe chosen** | 46,574 | 0.70 – 1.69 | **2/11** |

### Read this honestly before starting

The chosen parameters **fully recover power** (3,488 DEG vs 3,481 today, against
the default's 3,052) and eliminate `padj=NA`, but leave **2 of 11 contrasts just
over the `stat_sanity` threshold** (max 1.69 vs the 1.50 cutoff). The defaults
clear the rule entirely at a cost of ~12% of DEGs on low-signal contrasts.

That residual tail is low-count conservatism, not a broken model — the same thing
`deg/CLAUDE.md` already flags as an open item ("drop or recalibrate the
`stat_sanity` right-tail rule"). Step 8 resolves it deliberately rather than by
accident. Do not silently change the parameters to make the rule pass.

---

## 5. Change sites

| # | file:line | change |
|---|---|---|
| 1 | `R/stage2_common.R` (near 16–29) | add `STAGE2_GENE_FILTER` env constant + `stage2_gene_filter()` + `stage2_filter_group()` |
| 2 | `R/stage2_common.R:19–21` | bump `EXECUTION_SRC` **and rewrite the comment above it** — it currently explains `v2` as the poscounts bump |
| 3 | `R/execute_deseq2.R:49` | `stage2_build_dds(counts, cd, formula_text, group)` |
| 4 | `R/execute_deseq2.R:57` | call the selector |
| 5 | `R/execute_deseq2.R:215` | add `c$factor` **and `c$modifier_factor`** to the dds cache key |
| 6 | `R/execute_deseq2.R:218` | pass `stage2_filter_group(subcd, c)` |
| 7 | `R/test_stage2_split.R:304` | **breaks otherwise** — `stage2_build_dds(im,cd,"~treatment*genotype")` is a 3-arg call on an interaction fixture |
| 8 | `deg/R/00_check_env.R:47` | add `"edgeR"` to `REQUIRED_PKGS` |
| 9 | `deg/R/02_run_pipeline.R:48–50, 71–76` | forward `--filter=`; log it |
| 10 | `deg/run_unit.sh:44` | **forward `"${@:2}"` to `02`** — it passes only `$1` today, so `--force`/`--filter=` never arrive |
| 11 | `deg_validate/R/compare_filters.R:44–49` | add an `fbe_chosen` candidate; its `fbe_group` runs edgeR DEFAULTS |
| 12 | `deg/case_studies/GSE100088__archs4_rnaseq__mouse/03_independent_deseq2.R:116` | mirror the filter |
| 13 | `deg/CLAUDE.md:39`, `deg/REPORT.md:81` | update the documented constants |
| 14 | `CLAUDE.md` "Environment" + "Stage 2 decisions" | add `edgeR` — this makes it a **production** `R/` dependency, not a `deg/`-only one — and document the filter |
| 15 | `deg_validate/R/unit_common.R:31` | **found during Step 7** — `norm_key` collapsed all punctuation to `_`; production's `norm_tag` deletes it. `genotype/variation` → `genotype_variation` vs `genotypevariation`, so the factor derived all-NA |
| 16 | `deg_validate/R/unit_common.R:88` | **found during Step 7** — `NA != "WT"` is NA and `which()` drops it, so an all-NA derivation reported "0 mismatch" |
| 17 | `deg_validate/R/unit_common.R:71` | **found during Step 7** — `derive()` handled only `source_kind == "characteristic"`; 7 of 61 stored factors use `title`/`source_name`/`sample_column` and all derived all-NA |
| 18 | `deg_validate/R/unit_common.R:117` | **found during Step 7** — `fit_inputs` omitted `modifier_factor`, so interaction contrasts were audited against a main-effects-only fit |
| 19 | `R/test_stage2_split.R` (end) | hermetic coverage for the selector, the refusals, the interaction group and the cache key |

**Do not touch** `R/execute_limma.R` / `R/stage2b_common.R`. Stage 2b filters on
`all(is.finite(x))` over array intensities, where `filterByExpr` does not apply,
and it carries its own `EXECUTION_SRC = "limma_ashr_v4_units"`
(`R/stage2b_common.R:20`). Bumping the DESeq2 one leaves 2b untouched — that
separation is correct and should stay.

---

## 6. Steps

### Step 1 — `R/stage2_common.R`: the selector

Add beside the existing env constants (they follow the `Sys.getenv` convention at
lines 16–17, 28–29, 45):

```r
STAGE2_GENE_FILTER <- Sys.getenv("GEOMINE_GENE_FILTER", "filterbyexpr")

# Low-count gene filter. "rowsums10" is the pre-2026-08 behaviour, kept so a
# stored result can be reproduced and so deg/ can A/B the change; see
# docs/plan_gene_filter.md for the measurements behind the parameters.
STAGE2_FBE_MIN_COUNT       <- 5L
STAGE2_FBE_MIN_TOTAL_COUNT <- 10L
STAGE2_FBE_MIN_PROP        <- 0.5

stage2_gene_filter <- function(counts, group=NULL, method=STAGE2_GENE_FILTER) {
  if (identical(method,"rowsums10")) return(rowSums(counts)>=10L)
  if (!identical(method,"filterbyexpr")) stop("unknown gene filter: ",method,call.=FALSE)
  # filterByExpr keys on the smallest group; a NULL or single-level group would
  # make MinSampleSize meaningless, so refuse rather than filter to nothing.
  if (is.null(group)) stop("filterbyexpr needs a group",call.=FALSE)
  g <- droplevels(as.factor(group))
  if (nlevels(g)<2L) stop("filterbyexpr needs a group with >=2 levels",call.=FALSE)
  if (!requireNamespace("edgeR",quietly=TRUE)) stop("edgeR is required",call.=FALSE)
  edgeR::filterByExpr(counts, group=g,
    min.count=STAGE2_FBE_MIN_COUNT, min.total.count=STAGE2_FBE_MIN_TOTAL_COUNT,
    min.prop=STAGE2_FBE_MIN_PROP)
}

# The group filterByExpr keys on. For an interaction the replication that matters
# is the 2x2 CELL, not the primary factor's marginal arm: at n=3 per cell the
# marginal group reports MinSampleSize 6, so a gene expressed only in the
# interaction cell -- the signal the contrast exists to find -- fails the filter.
# See docs/plan_gene_filter.md section 3.
stage2_filter_group <- function(cd, c) {
  if (identical(c$type,"interaction") || !is.null(c$modifier_factor))
    droplevels(interaction(cd[[c$factor]], cd[[c$modifier_factor]], drop=TRUE))
  else droplevels(as.factor(cd[[c$factor]]))
}
```

Refusing on a degenerate group is deliberate: a silent fallback would make two
different filters look like one `EXECUTION_SRC`. Verified safe for the marginal
rule — `MinSampleSize` is never below 2 across all 56 fits. The 3 interaction
contrasts move to the cell group and are NOT covered by that measurement; Step 7
checks them explicitly.

Note the contrast field name differs by layer: the canonical design object uses
`c$type` (see `R/execute_deseq2.R:135`, which writes it to `de_contrast.contrast_type`).
Confirm which is in scope at the call site before relying on either.

### Step 2 — `R/stage2_common.R:19–21`: bump `EXECUTION_SRC`

`"deseq2_ashr_v2"` → something that names both the filter and the size-factor
type, e.g. `"deseq2_ashr_v3_fbe_poscounts"`. Rewrite the comment on line 19 in the
same edit — it currently reads *"v2: size factors use `sfType="poscounts"`"*, and
a bumped constant under a comment that explains the previous bump is how the next
reader learns the wrong reason for the version. This is the lever that matters: the
reuse guards at `R/execute_deseq2.R:199–201` and `209–211` compare
`execution_src`, so bumping it is exactly what makes every stored row
non-terminal and forces re-execution.

**Bundle with the size-factor migration.** The corpus already needs re-executing:
`deg/` currently holds a *mix* of normalizations — GSE100007, GSE100009, GSE101132
reproduce only under `sfType="ratio"`, GSE214654 only under `"poscounts"`, each to
5e-15 — because `sfType="poscounts"` landed in `32dbb4d` partway through the runs.
One `EXECUTION_SRC` bump, one re-run.

### Step 3 — `R/execute_deseq2.R`

```r
# line 49
stage2_build_dds <- function(counts,cd,formula_text,group) {
# line 57
  m <- counts[stage2_gene_filter(counts,group),,drop=FALSE]
# line 215 — factor AND modifier_factor, so a fit can never be reused across
# different groups; the modifier is what distinguishes two interaction cell groups
  key<-stage2_hash(paste(c$raw_execution$formula,c$factor,c$modifier_factor,
                         paste(ids,collapse=",")))
# line 218
  assign(key,stage2_build_dds(subcounts,subcd,c$raw_execution$formula,
                              stage2_filter_group(subcd,c)),envir=cache)
```

`c$modifier_factor` is `NULL` on main contrasts; `paste()` renders that as
`character(0)` and silently DROPS the element rather than emitting `"NULL"`,
which would collapse the key back to three fields. Use
`paste(..., c$modifier_factor %||% "", ...)` or `format()` so the key has a fixed
arity — otherwise a main and an interaction contrast on the same samples and
formula can collide.

Keep the existing `nrow(m)` guard at line 58 — with a stricter filter, "no genes
pass" becomes a more likely real outcome, and it must stay a caught per-contrast
failure rather than a crash.

Also update the 3-arg call at `R/test_stage2_split.R:304`. It builds an
interaction fixture (`~treatment*genotype`, 8 samples), so it exercises exactly
the cell-group path — pass the matching group rather than deleting the assertion.

### Step 4 — declare the edgeR dependency

Add `"edgeR"` to `REQUIRED_PKGS` in `deg/R/00_check_env.R:47`, and to the package
list in the root `CLAUDE.md` "Environment" section. The second half is not
bookkeeping: the filter lives in `R/stage2_common.R`, so edgeR becomes a hard
dependency of the **production** executor and of every `execute_parallel.R`
worker, not of `deg/` alone. Patching only `00_check_env.R` documents it as a
validation-harness requirement, and a bulk node without edgeR would then fail
per-contrast inside `stage2_build_dds` instead of at preflight.

Already present on this machine at edgeR 4.10.1, so no install is needed here.

### Step 5 — `deg/R/02_run_pipeline.R`

Add a `--filter=` flag, forward it in the `env` vector (lines 48–50), and record
it in the `pipeline.log` header (lines 71–76) next to `run_id` / `elapsed_s` /
`peak_rss_gb`:

```r
gene_filter <- sub("^--filter=","",grep("^--filter=",args,value=TRUE))
...
env <- c(..., if (length(gene_filter)) sprintf("GEOMINE_GENE_FILTER=%s", gene_filter))
```

This is the only change in `02`. Its contract — *"Nothing under `R/` is touched or
reimplemented here"* — must hold: `02` still only sets environment variables and
shells out to the unmodified executor. **Do not implement the filter in `02`.**

`deg/run_unit.sh` must forward the flag or it never arrives: it reads `ID="$1"`
and calls `Rscript deg/R/02_run_pipeline.R "$ID"` with nothing else, so today
even `--force` is silently dropped.

```sh
run Rscript deg/R/02_run_pipeline.R "$ID" "${@:2}"
```

### Step 5b — `deg_validate/R/compare_filters.R`: an `fbe_chosen` candidate

The tool already has the right `group=` reasoning, but its `fbe_group` candidate
calls `filterByExpr(m, group = g)` at **edgeR's defaults** — that is §4's "fbe
default" column, not "fbe chosen". Without a chosen-parameter candidate the
oracle cannot check acceptance criterion 2 and will confirm the wrong column.

```r
fbe_chosen = function(m, mm, n, g) edgeR::filterByExpr(m, group = g,
  min.count = 5, min.total.count = 10, min.prop = 0.5),
```

Source the three constants from `R/stage2_common.R` rather than retyping them, so
the oracle cannot drift from the executor. Its `grp` (line ~66) is
`droplevels(fi$colData[[ct$factor]])` — the marginal rule — so switch it to
`stage2_filter_group()` too, or it will disagree with production on the 3
interaction contrasts.

### Step 6 — `deg/case_studies/.../03_independent_deseq2.R:116`

Mirror the filter, per `deg/CLAUDE.md` invariant 3. If `03` and the executor
disagree, `04` reports a difference that is not there.

### Step 7 — verify

**Snapshot the baseline FIRST.** `02` sets `GEOMINE_DE_RESULTS=deg`, so the
executor writes `deg/<id>/<contrast_id>.csv` — the very files criterion 1 compares
against. A `--force` run OVERWRITES them, destroying the baseline before it can be
diffed. Either work from a git-clean copy or:

```sh
cp -R deg/<id> /tmp/deg-baseline-<id>
```

```sh
Rscript deg/R/00_check_env.R                       # edgeR now required
Rscript R/test_stage2_split.R                      # hermetic; covers the interaction path
Rscript deg/R/test_deg_common.R
./deg/run_unit.sh <id> --force --filter=rowsums10  # must reproduce stored CSVs
./deg/run_unit.sh <id> --force --filter=filterbyexpr
```

Acceptance, against §4:

1. `--filter=rowsums10` reproduces the SNAPSHOTTED results bit-for-bit **when the
   unit's `sfType` matches** (see §2 caveat in the memory note: try `ratio` first,
   `poscounts` second). This proves the refactor is behaviour-preserving.
2. `--filter=filterbyexpr` hits the gene counts in §4 exactly — 46,574 for
   GSE101132, 25,058 for GSE214654 `1e5a5325`, etc.
3. `padj=NA` drops to ~0 on GSE101132 and GSE100009.
4. No unit regresses to 0 genes or 0 contrasts.
5. **The 3 interaction contrasts are checked separately** — `GSE100082`
   (`ctr_eb2985bd`, `ctr_ba4eed67`) and `GSE100217` (`ctr_7d7d84b1`, that unit's
   only contrast). Record the cell-group `MinSampleSize` for each and confirm it
   is ≥2; §3's "never below 2" was measured on the marginal group and does not
   cover them. Include the marginal-vs-cell gene counts so the choice is on the
   record.

`deg_validate/R/compare_filters.R <analysis_id>` computes the same quantities
without touching production and is the oracle for 2–3 and 5 — but only after
Step 5b adds `fbe_chosen` and switches its group to `stage2_filter_group()`.
Its `right_tail` is `hist[10]/mean(hist[5:7])`, NOT the `stat_sanity`
`hist[10]/mean(hist[3:9])` that Step 8 tunes; do not read one against the other.
It also needs `GEOMINE_ROOT` set when invoked by absolute path.

#### Outcome (2026-08-09)

1. **PASS.** `--filter=rowsums10` reproduced the stored CSVs **byte-for-byte**
   (`cmp`) on `GSE100060` and `GSE100088` — the only two units executed after
   `32dbb4d`, so the only two whose stored `sfType` is `poscounts`. Every other
   unit's CSV predates that commit and cannot be reproduced by the current
   executor at any filter setting; that is the size-factor mix, not this change.
   The refactor is behaviour-preserving.
2. **PASS, exactly.** `GSE101132` = 46,574 on all 11 contrasts; `GSE214654`
   `1e5a5325` = 25,058. Executor and oracle agree to the gene on both filters
   (`GSE100060`: `current` 27,945, `fbe_chosen` 22,351, matched independently).
3. **PASS.** `GSE101132` `7917de88` padj=NA 3,320 → **0**.
4. See the sweep result in §8.
5. **PASS.** All four interaction/main contrasts on the two interaction units
   match the executor to the gene, and the cell group's `MinSampleSize` is 3 on
   all three interactions — never below 2. The marginal rule would have been
   materially stricter, as §3 predicted:

   | unit | contrast | cell (production) | marginal | genes lost to the marginal rule |
   |---|---|---|---|---|
   | GSE100217 | `7d7d84b1` | 4 levels, minN 3, 19,936 | 2 levels, minN 6, 17,824 | 2,112 (10.6%) |
   | GSE100082 | `eb2985bd` | 4 levels, minN 3, 20,246 | 2 levels, minN 6, 18,327 | 1,919 ( 9.5%) |
   | GSE100082 | `ba4eed67` | 4 levels, minN 3, 20,709 | 2 levels, minN 6, 18,623 | 2,086 (10.1%) |
   | GSE100082 | `96cd5926` (main) | 2 levels, minN 3, 17,798 | identical | — |

### Step 8 — decide the `stat_sanity` threshold

**Decision (2026-08-09): option 1, but the number to calibrate against is not the
one in §4.** Measured under the shipped configuration (`fbe_chosen` + `poscounts`),
GSE101132 `7917de88` sits at **1.51**, not 1.69 — the difference is the size-factor
migration, not the filter. See §8 for the corpus-wide distribution and the reason
this decision should be deferred until Step 9 has produced one.

Deferred deliberately. With the chosen parameters, 2 of 11 GSE101132 contrasts sit
at 1.69 against the 1.50 cutoff in
`deg/case_studies/.../04_compare.R` (~line 295):

```r
flat <- mean(hist_counts[3:9]); ushape <- hist_counts[[10]] > 1.5 * flat
```

Options, in preference order:

1. Raise the cutoff to ~2.0 and document it as calibrated against the
   post-filter corpus. The evidence in §4 supports this: under the new filter the
   observed range is 0.70–1.69, and the pathological case was 2.76.
2. Compute the statistic only over genes above a baseMean floor.
3. Tighten `min.count` back toward 10 — **but this costs ~12% of DEGs on
   low-signal contrasts, which is why it was not chosen.**

Do not do this before Step 7; the threshold should be set from the post-change
distribution, not guessed. Step 7 is now done, and the distribution it produced
moves with the size-factor estimator — so this stays open until §8's `poscounts`
question is settled, not because the filter is unresolved.

### Step 9 — re-execute

Only after Steps 7–8, and **after deciding the `sfType` question in §8** — a
corpus sweep is the expensive place to discover a normalization is wrong. Every
stored Stage-3 result is invalidated by the `EXECUTION_SRC` bump. Expect **~17–24% fewer genes per unit** — that is §4's
*chosen*-parameter column (−17.0%, −18.4%, −22.9%, −23.6%, −23.6%). An earlier
draft said 20–33%, which was the *default*-parameter column (−26% to −36%); since
this figure sizes the sweep against the current ~352 core-hours / 776 GB estimate,
use the chosen one. Re-measure both on the 20-unit set before sizing.

---

## 7. Related findings this depends on

- `deg/` holds a **mix of size-factor types**; the `design.R` header date does not
  tell you which (all say 2026-07-22, the codegen date) — the `ctr_*.csv` mtime
  relative to `32dbb4d` does.
- Reproducing any stored result also needs `results()` at DESeq2's default
  `alpha = 0.1`; the executor never passes `alpha`, so independent filtering runs
  at 0.1 while DEGs are counted at 0.05.
- A `base_mean` mismatch means **normalization, not design** — it depends only on
  size factors. That is the fastest way to localize a failed reproduction.
- Audit tooling: `deg_validate/R/audit_unit.R <analysis_id> [ratio|poscounts]`
  and `deg_validate/R/compare_filters.R <analysis_id>...`.

---

## 8. What implementation found (2026-08-09)

### The filter itself landed exactly as specified

Every gene-count target in §4 was hit **to the gene**, and the executor and the
oracle agree independently. `--filter=rowsums10` reproduces stored CSVs
byte-for-byte. Nothing about the filter needs revisiting.

### §4's calibration table was measured at `sfType="ratio"`; production runs `"poscounts"`

The gene set is chosen from RAW counts, so it does not depend on the size-factor
estimator — which is why the gene counts transferred. Everything downstream does.
On GSE101132 `7917de88`, holding the gene set fixed at 46,574:

| sfType | baseMean<1 | padj=NA | DEG | `stat_sanity` |
|---|---|---|---|---|
| `ratio` (what §4 measured) | 4.2% | 0 | **3,488** | 1.63 |
| `poscounts` (what ships) | 7.3% | 0 | **1,505** | 1.51 |

§4's "fully recover power (3,488 vs 3,481 today)" is therefore a statement about
`ratio`. Under the shipped configuration this contrast loses **57% of its DEGs**,
and the cause is entirely the size factors: same filter, same formula, same seed.

### That loss is NOT generic — it is a diagnosable `poscounts` failure mode

Surveyed across five units, `poscounts` and `ratio` are interchangeable wherever
the per-sample zero fraction is uniform:

| unit | n | zeros | size-factor corr | max `posc/ratio` | ΔDEG |
|---|---|---|---|---|---|
| GSE100060 | 7 | 1.4% | 1.000 | 1.02 | −1% |
| GSE214654 | 9 | 1.5% | 1.000 | 0.99 | +0% |
| GSE100009 | 8 | 0.8% | 0.999 | 0.99 | +0% |
| GSE100007 | 34 | 17.7% | 0.809 | 2.07 | −2% |
| **GSE101132** | **44** | **15.4%** | **0.315** | **2.23** | **−57%** |

GSE101132 is not simply zero-rich — GSE100007 has more zeros and is fine. What
distinguishes it is that the zero fraction VARIES ACROSS SAMPLES, from 3.7% to
24.5%, and `poscounts` keys on exactly that. `cor(sample zero fraction,
poscounts/ratio) = −0.696`, and the direction is wrong:

| GSM | library | zeros | ratio | poscounts | posc/ratio |
|---|---|---|---|---|---|
| GSM2699677 | 11.5M | 3.9% | 0.531 | 1.186 | **2.23** |
| GSM2699680 | 15.1M | 3.7% | 0.722 | 1.355 | **1.88** |
| GSM2699643 | 30.9M | 23.8% | 0.936 | 0.812 | 0.87 |

`poscounts` divides the sum of logs of the POSITIVE counts by the FULL sample
count, so a sample with few zeros gets a systematically larger size factor. Here
the low-zero samples are also the SHALLOW ones, so it assigns an 11.5M-read library
a size factor of 1.19 while a 30.9M-read library gets 0.81 — anti-correlated with
depth, which is what a size factor is supposed to measure. The resulting
mis-normalization inflates within-group variance and the DEGs collapse.

**This is a pre-existing decision (`32dbb4d`), not something this change
introduced** — but Step 9 would bake it into 48,149 units, so it is a decision to
re-open before the sweep, not after. The rationale in `stage2_build_dds` is that
median-of-ratios needs a gene with no zero in ANY sample and at 1,676 samples none
exists. That is true at 1,676 samples; at 44 samples GSE101132 has **24,131 of
46,574** complete genes, so `ratio` is not merely defined there, it is well
determined. The comment rejects a fallback because it "would normalise large
studies one way and small ones another" — the measurement above says uniform
`poscounts` already normalises heterogeneous-depth studies wrongly, which is the
worse failure. **Not changed here: this is your call, and it is independent of the
filter.** The new filter is correct under either estimator.

### `stat_sanity` (Step 8)

Under the shipped configuration GSE101132 `7917de88` reads **1.51** against the
1.50 cutoff, versus 1.63 at `ratio` and 2.68 stored. Raising the cutoff to ~2.0
(option 1) is still the right call, but do not calibrate it against §4's
`ratio` numbers, and do not set it until the size-factor question above is
settled — the distribution moves with the estimator.

### Four latent bugs in `deg_validate/` that this change exposed

All four were silent, and all four were masked by each other. Change sites 15–18.

1. `norm_key` collapsed every non-alphanumeric to `_` where production's
   `norm_tag` DELETES it, so a design field `genotypevariation` never matched the
   parsed key `genotype_variation`.
2. `derive()` handled only `source_kind == "characteristic"`. **7 of the 61
   factors** across the stored units are `title`/`source_name`/`sample_column`.
3. Both of the above produce an all-NA factor, and the integrity check could not
   see it: `NA != "WT"` is `NA`, and `which()` drops `NA`, so a factor that was
   never derived at all reported **"0 mismatch vs coldata.tsv"**.
4. `fit_inputs()` omitted `modifier_factor` from the formula, so every interaction
   contrast was audited against a main-effects-only fit.

The audit tool therefore reported agreement on units whose factors it had entirely
failed to derive. `derive()` now refuses an all-NA factor, which is what makes any
future drift loud instead of silent.

---
