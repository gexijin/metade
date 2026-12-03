# deg/ — prove Stage 3 before spending it at scale

Three phases, in order. **Do not skip to 2.**

1. **Test** the LLM-generated designs and GEO's labels on a small, diverse unit set.
2. **Sweep** in parallel once the failure modes are known.
3. **Collect** per-contrast statistics for the meta-analysis.

## Layout

```
R/                 GENERAL — 00 node preflight, 01 export, 02 execute, deg_common.R
run_unit.sh        01 + 02 over any unit
units/<id>.json    per-dataset facts, tracked
case_studies/<id>/ 03 reference fit, 04 verdict, 05 label cross-check — see below
<id>/              gitignored output: export, per-unit store, result CSVs
```

A dataset-specific constant in `R/` is a bug in this design.

## What 20 units established

01 and 02 are sound: 20/20 clean, 101/102 contrasts, and 02 reproduces production
exactly on 3/3 comparable units.

Nothing tests **judgment or labels**. `agreement` applied to 0 of 20; the
positive-control screen was conclusive on 2. On GSE100088, 4 of 6 GSM labels are
wrong and correct code over a correct design gave a confidently inverted answer —
only an external witness (submitter table, published directions) catches that.

## Invariants, each from a silent failure

1. **Exit 0 is not success.** Read `de_study.status` / `n_contrasts_ok ==
   n_contrasts_planned`.
2. **`case_studies/` scripts are shaped by GSE100088** — one factor, one contrast,
   no adjuster/stratum/interaction, ASCII, real DEGs. `04` false-FAILs on
   interactions (1,571 units), mojibake and healthy p-histograms, and crashes on the
   `"NA"` sentinel (1,112 units). Do not promote them to `R/` unfixed.
3. **`03` must track the executor's analytic choices** — `filterByExpr(group=,
   min.count=5, min.total.count=10, min.prop=0.5)`, `poscounts`, `ashr`,
   `set.seed(1)`. Change one, change both files, or a working pipeline reports a
   difference. The filter replaced `rowSums >= 10` in `EXECUTION_SRC`
   `deseq2_ashr_v3_fbe_poscounts`; `GEOMINE_GENE_FILTER=rowsums10` (via
   `run_unit.sh --filter=`) restores the old one to reproduce a pre-v3 result.
4. **`00` is a node preflight, not a per-unit step** (~2.3 s fixed startup; its
   per-unit checks are a subset of `execute_one`'s).
5. **A regenerated design mints new `contrast_id`s.** `de_study` is overwritten,
   `de_result` is not — purged in `materialize_execution_plan`; CSVs stay on disk.
6. **A multi-unit loop must not stop on failure**, and every unit needs a
   machine-readable outcome even when a step dies.

## Sizing (measured over 20; the old one-unit figures understate everything)

Median **26.3 s**/unit, **8.2 s**/contrast, **1.67 GB** peak RSS — but **11.07 GB**
max, and CSVs are **6.8 MB**. Corpus ≈ 352 core-hours, ≈ 776 GB.

**Memory sizes concurrency, not CPU**: the executor's `dds` cache holds one model
per (formula, sample set) per unit with no eviction, and 26,374 units have >1
contrast. Already parallel-safe — per-unit stores, read-only production store,
concurrent HDF5 verified. Set `OMP_NUM_THREADS=1` on an OpenBLAS/MKL node.

## Running

```sh
Rscript deg/R/00_check_env.R $(cat units.txt)   # once per machine
./deg/run_unit.sh <analysis_id>                 # 01 + 02
./deg/case_studies/GSE100088__archs4_rnaseq__mouse/run_case.sh --fetch
Rscript deg/R/test_deg_common.R                 # hermetic; case tests sit beside 03/04/05
```

## Open

- Fix `design_fidelity` for interactions, fold non-ASCII in `sample_identity`, drop
  or recalibrate the `stat_sanity` right-tail rule.
- Make the reference fit use the stored formula and sample set, not `~group`: lifts
  `agreement` coverage from 0% to ~100%. Still plumbing, not judgment.
- Join results on `ensembl_gene`, not symbols — ARCHS4 mouse has 53,511 distinct ids
  but 53,454 distinct symbols, so a symbol join needs a guess. Submitter tables are
  the exception; depositors key them however they like.
- Measure the label-error rate before the sweep (`gse.supplementary_file` names the
  candidates); it will be a lower bound.
