# Stage-3 execution quality test — first unit

Run 2026-08-08 on `GSE100088__archs4_rnaseq__mouse`, against `R/execute_deseq2.R`.
The pipeline was unmodified when this test was written; the numbers below were
refreshed after `EXECUTION_SRC` moved to `deseq2_ashr_v2` (size factors by
`poscounts`). Every conclusion is unchanged — only *Med12*'s padj (0.876 → 0.908),
the padj=NA count and the p-histogram moved.

**Two verdicts, and they point in different directions:**

- **The pipeline is correct.** `04_compare.R` passes 5/5 hard checks, and the
  output matches a hand-written DESeq2 fit to `0.00e+00` across 22,102 genes and
  all eight shared statistic columns.
- **The result is wrong anyway.** Comparison against the source paper
  ([PMC5518564](https://pmc.ncbi.nlm.nih.gov/articles/PMC5518564/)) and the
  submitters' own deposited count table shows that **4 of the 6 GEO sample labels
  for GSE100088 do not match the data behind them**. The pipeline faithfully
  executed a correct design over mislabelled samples and produced a confidently
  inverted answer with no error and no warning.

That second finding is the real result of this exercise, and it is a property of
GEO, not of the code. See "The labels are wrong" below.

## Why this test exists

48,149 analysis units carry LLM-generated declarative designs that have been
*validated* — the DSL parses, maps every sample, and is full rank. Only 71 had
ever been *executed*. Validation cannot show that the model chose the right
factor, the right arms, or the right direction, and none of those failures raise
an error: they produce a plausible-looking fold change. Before an HPC sweep the
question is whether the generated design and the harness around it produce the
same numbers a careful analyst would get by hand.

## The unit

`GSE100088` — "MED12cKO heart ventricles from male mice [RNA-seq]". 6 GSMs,
one factor (`genotype` from `characteristic:genotype`), two levels, one main
contrast `Med12cKO vs control`, 3 v 3. Chosen because the raw characteristic
values map exactly (no squashing, no ambiguity) and because a *Med12* knockout
carries its own positive control.

Design fidelity, by eye, from `coldata.tsv`:

| GSM | GEO title | assigned level |
|---|---|---|
| GSM2671073-75 | CTL ventricle 1-3 | `control` |
| GSM2671076-78 | Med12cKO ventricle 1-3 | `Med12cKO` |

The AI-generated design is `~genotype`, numerator `Med12cKO`, denominator
`control`. That is the correct and only sensible reading of this series.

## Results

```
[PASS] sample_identity        6/6 GSMs found in ARCHS4; titles identical, characteristics identical
[PASS] design_fidelity        1 contrast(s): genotype Med12cKO vs control (3 v 3)
[PASS] agreement              22102 shared genes; pearson 1.000000 spearman 1.000000;
                              max |dLFC| 0.00e+00; worst of 8 columns: base_mean 0.00e+00 rel;
                              DEG Jaccard 1.000 (15 vs 15)
[INFO] positive_control_MED12 expected down (annotation:knockout); observed log2FC +0.847
                              (baseMean 1063), padj 0.908 -> not confirmed
[PASS] stat_sanity            22102 genes tested, 15 padj<0.05 (8 up, 7 down), 3111 padj=NA;
                              p-hist 2133/1955/1913/2030/2050/2193/2316/2392/2489/2520
[PASS] bookkeeping            de_study ok, 1/1 contrasts ok, 1 de_result row(s), 1/1 result CSV present
[INFO] reference_fit          inferred unaided from characteristics_ch1:
                              genotype 'Med12cKO (CrePOS)' vs 'Control (CreNEG)' (3 v 3)
```

**Agreement is exact.** `03_independent_deseq2.R` (under `case_studies/`)
re-derives the comparison from GEOmetadb's `characteristics_ch1`, pulls counts
straight from the ARCHS4 h5,
and runs plain DESeq2 — it sources nothing from `R/`, so it cannot inherit a
harness bug. Every column both tables carry agrees to a relative difference of
**0.00e+00**: `base_mean`, `log2_fold_change`, `standard_error`,
`shrunken_log2_fold_change`, `shrunken_lfc_posterior_sd`, `statistic`, `p_value`,
`adjusted_p_value`. The two DEG sets are identical. The pipeline is doing exactly
what a hand-written analysis of the same data does.

Two caveats bound that claim. First, `03` is independent in *code path* but not in
*analytic choices*: to reach zero difference it must replicate the executor's
low-count filter (`filterByExpr(group=, 5/10/0.5)` since `EXECUTION_SRC`
`deseq2_ashr_v3_fbe_poscounts`; `rowSums >= 10` before it), its `poscounts` size
factors, its `ashr` shrinkage and its seed, so it validates the plumbing rather
than those choices. That coupling is
load-bearing and easy to break — when the executor switched size-factor estimator
and `03` did not, this check failed at `max |dLFC| 1.19e-02` on a pipeline that was
working correctly. A change to any of those four has to be made in both
files. Second, `03` accepts
`--key`/`--numerator`/`--denominator`, and an operator who supplies them can steer
the reference into agreeing — which would turn check 3 into a tautology. That is
why `reference_fit` is now a reported check: it says whether the comparison was
inferred unaided or supplied. Here it was inferred.

**Sample identity is confirmed independently.** ARCHS4 stores its own per-row
`title` and `characteristics_ch1`; both match GEOmetadb for all six GSMs. This is
the check worth keeping at scale — a counts-to-GSM mis-join is the one failure
mode where every downstream number stays plausible.

## The labels are wrong: 4 of 6 samples

The positive control failed — *Med12* came out **up** 1.8× in the arm GEO calls
`Med12cKO`. Chasing that led to the actual defect.

### Step 1 — the paper disagrees on almost every gene

Baskin et al., *MED12 regulates a transcriptional network of calcium-handling
genes in the heart* (JCI Insight 2017; PMC5518564) is the source publication.
Same tissue (whole P1 ventricle), same n=3, same gene-level counting, mm10. It
names eleven calcium-handling genes. Under GEO's labels our result agrees with
**1 of 11**, and the single agreement (`Cacna1d`) is not significant. A random
result would agree on ~5.5. A systematic inversion is not a reproducibility gap.

### Step 2 — the submitters deposited their own counts, with genotype in the column names

`GSE100088_RNAseq_count.txt.gz` has columns `J-8ventCreNEG`, `I-16ventCreNEG`,
`I-17ventCreNEG`, `I-9ventCrePOS`, `J-12ventCrePOS`, `I-14ventCrePOS`. Running
DESeq2 on that table reproduces the paper: 220 genes at the paper's threshold
(paper: 200), all eleven named genes in the published direction, and **Med12 down
0.48×, p = 1e-4**.

### Step 3 — matching samples by expression profile, with no labels involved

`05_submitter_crosscheck.R` CPM-logs both matrices, centres each gene *within
its own dataset* (removing the kallisto-vs-featureCounts offset, leaving only
per-sample deviation), and correlates on the 2,000 most variable genes. The result
is a clean 1-to-1 bijection in both directions, r = 0.93–0.99, with the runner-up
at least 0.216 behind:

| GSM | GEO title | GEO level | matched column | true genotype | correct? |
|---|---|---|---|---|---|
| GSM2671073 | CTL ventricle 1 | control | I-14vent**CrePOS** | Med12cKO | ✗ |
| GSM2671074 | CTL ventricle 2 | control | I-9vent**CrePOS** | Med12cKO | ✗ |
| GSM2671075 | CTL ventricle 3 | control | J-8vent**CreNEG** | control | ✓ |
| GSM2671076 | Med12cKO ventricle 1 | Med12cKO | I-16vent**CreNEG** | control | ✗ |
| GSM2671077 | Med12cKO ventricle 2 | Med12cKO | I-17vent**CreNEG** | control | ✗ |
| GSM2671078 | Med12cKO ventricle 3 | Med12cKO | J-12vent**CrePOS** | Med12cKO | ✓ |

Not a clean group swap — a scramble. Each GEO arm is 2/3 contaminated with the
other genotype, which is exactly why the study looked null rather than reversed.

**The margin is the evidence here, not the correlation.** Two samples of the same
genotype correlate highly for reasons that have nothing to do with being the same
library, so a bijection alone proves little; what rules that out is the runner-up
being far behind. `05` now refuses to call a match either way when the bijection
fails or the minimum margin falls under `crosscheck.min_margin` (default 0.10),
reporting `INCONCLUSIVE` instead. This study clears it at 0.216. A second,
independent reason to believe the match is individual-level rather than
genotype-driven: the recovered assignment is a *scramble*. Clustering by genotype
could only ever return a 3-3 split agreeing with GEO's labels.

### Step 4 — relabelling the same ARCHS4 counts reproduces the paper

| gene | paper | GEO labels | **matched labels** | submitter counts |
|---|---|---|---|---|
| Atp2a2 | down | 1.26 ↑ | **0.59 ↓** (2e-09) | 0.59 ↓ |
| Gja1 | down | 1.10 ↑ | **0.63 ↓** (6e-13) | 0.64 ↓ |
| Gja5 | down | 1.36 ↑ | **0.50 ↓** (2e-11) | 0.50 ↓ |
| Kcnn1 | down | 1.04 ↑ | **0.50 ↓** (2e-04) | 0.53 ↓ |
| Pln | down | 1.09 ↑ | **0.59 ↓** (1e-09) | 0.59 ↓ |
| Ryr2 | down | 1.39 ↑ | **0.58 ↓** (1e-07) | 0.58 ↓ |
| Tnnt1 | down | 1.12 ↑ | **0.57 ↓** (1e-08) | 0.56 ↓ |
| Cacna1d | up | 1.17 ↑ | **1.52 ↑** (5e-03) | 1.52 ↑ |
| Casq1 | up | 0.65 ↓ | **4.70 ↑** (3e-21) | 4.77 ↑ |
| Gja3 | up | 0.89 ↓ | **1.08 ↑** (ns) | 1.07 ↑ |
| Slc8a2 | up | 0.88 ↓ | **1.90 ↑** (4e-05) | 1.88 ↑ |
| **Med12** | KO | **1.80 ↑** | **0.48 ↓** (9e-05) | 0.48 ↓ |

Direction agreement with the paper: **GEO labels 1/12 → matched labels 12/12**,
and the matched fold changes track the submitters' own numbers to within ~0.01.
DEGs at padj<0.05 go from 14 to 79.

**The ARCHS4 expression data is correct. The GSM→genotype association in GEO is
not.** GEO's own SRX links are clean and monotonic
(`GSM2671073→SRX2922950` … `GSM2671078→SRX2922955`) and ARCHS4 quantified by
those accessions, so the mismatch is upstream of ARCHS4 — the raw files appear to
have been attached to the wrong sample records at deposit. Distinguishing a
deposit-time error from an SRA-side mapping error would need the FASTQs.

(Gene counts differ slightly between scripts — `04_compare.R` works on Ensembl IDs,
`05_submitter_crosscheck.R` collapses to gene symbols to join with the submitter
table. 22,102 vs 22,085 tested genes; conclusions are unaffected.)

### Why this matters more than any other finding here

This is the failure mode the whole sweep is exposed to and cannot see. Every
signal available to Stage 2 and Stage 3 — the brief, the characteristics, the
titles, the ARCHS4 metadata — is *self-consistent and wrong together*. The design
was right, the code was right, all six provenance hashes matched, and the output
was a confidently inverted fold change. No check inside the pipeline can catch
this, because the pipeline's only evidence is the label.

At 48,149 units, if even 1% of series carry a comparable defect that is ~480
studies contributing sign-flipped effects to the meta-analysis. Their fold changes
are not noise that averages out; they are anti-correlated with truth.

## Cost, for HPC sizing

| | |
|---|---|
| wall clock | **8.3–9.9 s** per unit across runs (includes the ARCHS4 h5 read) |
| peak RSS | **1.05–1.07 GB** |
| output | 4.6 MB per contrast CSV |

Extrapolating naively: 48,149 units × 8.3 s ≈ **111 core-hours** serial, so a
64-way node finishes in under two hours. Memory is the binding constraint, not
CPU — at ~1 GB per worker plus the h5 page cache, concurrency should be sized by
RAM. Storage is the number to plan for: 114,165 contrasts × ~4.6 MB ≈ **520 GB**
of per-gene CSVs. Both numbers come from one small, one-contrast unit; large
multi-contrast studies will be slower per unit but amortize the h5 read across
contrasts (the executor caches the fitted `dds` per formula+sample set).

## What this does and does not establish

Established: the executor, the stored DSL, the canonical-hash provenance chain,
the sample join, and the DESeq2/ashr call are all correct; the LLM-generated
design for this study is the right one; and the ARCHS4 counts are the right
counts. **Nothing in the pipeline under `R/` needs fixing** — every defect found
since has been in the harness under `deg/`, and the pipeline's numbers are
unchanged by all of it.

The harness itself did need fixing, and the pattern in what was wrong is worth
stating: every one of these bugs was invisible on GSE100088 precisely because it is
the easy case. A sample lacking a characteristic another sample has aborted `03`
outright; a study with no DEGs at all was reported `FAIL` for agreeing perfectly; a
second design factor silently stopped being checked; a gene symbol resolving to two
ARCHS4 rows took whichever came first (`NNT` has two here, with opposite signs); and
exporting a second unit deleted the first unit's store. A harness validated on one
uniform, single-factor, DEG-bearing study has not been validated for the batch.

Not established: whether the model picks the right design on *hard* studies —
multi-factor, stratified, interaction, or ambiguous-characteristic series. This
unit was chosen to be easy on purpose, so it tests the machinery, not the
judgement.

Newly established, and unwelcome: correct code over correct designs still yields
wrong biology when GEO's labels are wrong, and the pipeline cannot tell.

## Recommended next steps

1. **Quantify the mislabelling rate before the sweep, not after.** `05` needs only
   a submitter-deposited count table with condition-bearing column names.
   `gse.supplementary_file` in GEOmetadb says which series have one — that is a
   ready-made audit population. Run it over a few dozen and measure how often the
   labels hold. The answer determines whether the meta-analysis needs a
   trust-weighting step at all. One qualifier for the resulting number: submitters
   who deposit well-named count tables are plausibly more careful than average, so
   the rate measured this way is a **lower bound**, not an estimate.
2. ~~**Adopt the KO-gene positive control as a cheap sweep-wide screen.**~~
   **Done.** `04_compare.R` now derives the expectation from the contrast's own
   stored annotation — `entity_class="gene"` plus `action` in
   {`knockout`, `knockdown`, `deletion`} → expect down, `overexpression` → expect
   up — so it runs on every unit whose design names a perturbed gene, with no
   per-study curation. There are 21 `knockout`, 10 `knockdown` and 11
   `overexpression` contrasts in the production store today. The check reports
   three outcomes, not two: a null stays INFO (a floxed-exon conditional knockout
   often keeps its gene-level counts), but a **significant move in the wrong
   direction is `CONTRADICTED` and fails** — that is the shape a scrambled
   GSM→condition mapping makes. Note honestly that on *this* study it would have
   reported "not confirmed" rather than "contradicted": *Med12* went up 1.8× but at
   padj 0.908. It still surfaced the problem, which is what mattered.
3. **Add the p-value histogram to the same screen.** It is already computed, and
   here it was as informative as the KO gene: `2133/1955/…/2520`, no spike in the
   first bin and mildly *rising* toward 1, for a conditional knockout with a
   published phenotype. "Designed perturbation + flat-or-rising p-histogram" needs
   no `focal_entity`, so it covers the units the KO screen cannot.
4. **Then** the hard-design batch — multi-factor, stratified, interaction units
   reviewed by eye against `coldata.tsv` — to test the model's judgement rather
   than the machinery. `design_fidelity` was rewritten for this: it now checks each
   contrast against its own factor, strata and included sample set, rather than the
   first design column only.

## The harness

Audit **inputs** are tracked, audit **outputs** are not:

```
deg/
  R/                    GENERAL: 00 node preflight, 01 export, 02 execute,
                        deg_common.R (args, ids, paths, params, ARCHS4 locations)
  units/                deg/<analysis_id>.json — every per-dataset fact, tracked
  run_unit.sh           01 + 02 over one unit; nothing study-specific
  case_studies/
    GSE100088__archs4_rnaseq__mouse/
      03_independent_deseq2.R    reference fit
      04_compare.R               the verdict
      05_submitter_crosscheck.R  the label cross-check
      case_common.R              characteristics, jaccard, ARCHS4 readers,
                                 coldata, gene resolution
      run_case.sh                the full sequence for this study
  <analysis_id>/        gitignored: export, isolated store, result CSVs, verdicts
```

**Why 03/04/05 are under `case_studies/` and not `R/`.** They were written around
one dataset, and GSE100088 is the easy case in every dimension: six samples, one
factor, one contrast, two levels, no adjuster, no stratum, no interaction, no
unmapped sample, all-ASCII metadata, real DEGs, and a submitter count table whose
column names carry the condition. Each of those became a silent assumption — that
the comparison is inferrable as one two-group split, that the model is `~group`,
that `arm_counts_json` is `{numerator, denominator}`, that metadata is ASCII, that
the p-histogram is flat, that every sample maps to a level. Run over 20 units,
`agreement` applied to **0** of them and the positive control was conclusive on
**2**; the failures were mostly the harness, not the pipeline. `deg/R/` (00, 01,
02) is the part that generalised: 20/20 export and execute cleanly.

The per-dataset facts still live in `deg/units/<analysis_id>.json` rather than in
command lines — which gene is the positive control, which submitter table to fetch,
which column-name regex encodes the condition. Each unit gets its own
`stage2_test.sqlite` inside its output directory, so exporting a second unit cannot
invalidate the first.

Two hermetic test files, split the same way:

```sh
Rscript deg/R/test_deg_common.R                                       # plumbing
Rscript deg/case_studies/GSE100088__archs4_rnaseq__mouse/test_case_common.R
```

The case-study tests pin the behaviours GSE100088 is too uniform to exercise:
samples with ragged characteristic keys, a study with no DEGs at all, and a gene
symbol resolving to several ARCHS4 rows — `NNT` does exactly that here, with
opposite signs on the two rows. That last one is an argument for keying on
`ensembl_gene` rather than symbol: ARCHS4's 53,511 mouse rows have 53,511 distinct
Ensembl ids but only 53,454 distinct symbols, so an id join needs no arbitration at
all and a symbol join needs a guess.

## Reproducing

From the repository root, once per machine, naming every unit you intend to run:

```sh
Rscript deg/R/00_check_env.R GSE100088__archs4_rnaseq__mouse [...]
```

Then per unit:

```sh
./deg/case_studies/GSE100088__archs4_rnaseq__mouse/run_case.sh --fetch
```

`--fetch` downloads the submitter count table named by `crosscheck.counts_url` in
the unit's params file; without it nothing touches the network and step 05 is
skipped. The individual steps, if you want them separately:

```sh
ID=GSE100088__archs4_rnaseq__mouse
CASE=deg/case_studies/$ID

Rscript deg/R/01_export_unit.R          $ID   # general
Rscript deg/R/02_run_pipeline.R         $ID   # general
Rscript $CASE/03_independent_deseq2.R   $ID   # this study
Rscript $CASE/04_compare.R              $ID   # this study
Rscript $CASE/05_submitter_crosscheck.R $ID --fetch
```

No `--genes`, `--expect-down`, `--down/--up/--ko` or `--pos-pattern` arguments are
needed any more; they come from `deg/units/GSE100088__archs4_rnaseq__mouse.json`.
Flags still override it when investigating.

All scripts are parameterized by `analysis_id`; 00, 01 and 02 take several at once.

`00_check_env.R` is the HPC **node** preflight, not a per-unit step, and
`run_unit.sh` deliberately does not call it. It exits nonzero on a missing package,
a missing matrix for an organism a named unit needs, or stale codegen provenance.
Its cost is ~2.3 s of fixed startup whether you name one unit or twenty, so calling
it per unit would spend ~31 core-hours across 48,149 units to re-answer the same
machine-level question. Every per-unit check it makes is also a strict subset of
what `execute_one()` enforces — which, since the executor started reporting failure
in its exit code, surfaces staleness at the shell on its own.

The production store `data/geomine_stage2.sqlite` was **not** written: size, mtime
and all five table row counts are unchanged across every run here —
`de_script|de_study|de_contrast|de_result|de_execution_attempt` =
`74219|71|205|200|114`, mtime 2026-08-05. Execution bookkeeping went to
`deg/GSE100088__archs4_rnaseq__mouse/stage2_test.sqlite`, a ~92 KB store holding
only this unit's `de_script` and `de_codegen_run` rows.
