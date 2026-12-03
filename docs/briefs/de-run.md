# DE run and accuracy check

This brief is self-contained. All paths are relative to the root of this repository (`metade`). Read [CLAUDE.md](../../CLAUDE.md) for the layout, then this brief.

## Goal

Execute GEOmine's validated RNA-seq designs on an HPC cluster to produce per-gene differential expression statistics for about 114,000 contrasts, and measure how often the designs are right. The output feeds the DE results server described in [release-4-de-results-server.md](release-4-de-results-server.md).

## Why it matters

No one has DE results from validated designs at this scale. But a design that passes validation can still compare the wrong groups or point the wrong way, and GEO's own sample labels are sometimes wrong. Results published without a measured error rate would not be trusted, so the accuracy check is part of this work, not an extra.

## What you start with

| Item | Location | Size |
|---|---|---|
| Executor | `R/execute_deseq2.R`, with `R/stage2_common.R` and `R/geomine_common.R`. `R/execute_parallel.R` is a multi-core driver for one machine | |
| One-unit harness | `deg/run_unit.sh` exports one unit into its own isolated store and executes it. `deg/R/00_check_env.R` is the node preflight | |
| Audit scripts | `deg_validate/R/audit_unit.R` independently reproduces a stored unit and diffs it | |
| Design store | `data/geomine_stage2.sqlite`, table `de_script`. A copy; never the original | 457 MB |
| Counts | `data/external/ARCHS4/human_gene_v2.latest.h5` and `mouse_gene_v2.latest.h5` | 58.7 GB, 49.1 GB |
| Metadata | `data/GEOmetadb/GEOmetadb.sqlite`, the July 2026 snapshot | 24.4 GB |
| Runtime | R 4.6 with DBI, RSQLite, rhdf5, DESeq2, edgeR, ashr, digest, filelock, jsonlite | |

`data/` is not in git. Ask the user where the four files are if they are not there.

**Read these before anything else:** `deg/CLAUDE.md`, `deg/REPORT.md`, and the sections "Stage 2 decisions" and "Design invariants" in `docs/geomine/GEOmine-CLAUDE.md`. They record what a 20-unit test established and the failure modes already found.

**The design store.** `de_script` has one row per analysis unit (`GSE123__archs4_rnaseq__human`), with `status`, the stored design in `script`, and the frozen sample list in `gsms_json`. 22,000 human and 26,149 mouse units are `validated`. Each contrast in a design carries an annotation: `focal_entity`, `entity_class`, `action` (knockout, treatment, disease, and so on), a description of each arm, a context (tissue, cell, model, treatment, dose, time), and evidence quoted from the GEO record. Contrast IDs are `ctr_` plus 24 hex characters, minted by the executor.

**Measured sizing, from the 20-unit test:**

- Median 26 seconds per unit and 8 seconds per contrast.
- Median peak memory 1.7 GB, but up to 11 GB. Memory, not CPU, limits how many units run at once.
- About 6.8 MB of CSV per contrast. The whole corpus is roughly 350 core-hours and 780 GB as CSV.
- The harness is already safe to run in parallel: per-unit stores, a read-only design store, and concurrent HDF5 reads. Set `OMP_NUM_THREADS=1`.

Each contrast's CSV has the columns `ensembl_gene`, `archs4_gene_symbol`, `base_mean`, `fold_change`, `log2_fold_change`, `standard_error`, `shrunken_fold_change`, `shrunken_log2_fold_change`, `shrunken_lfc_posterior_sd`, `statistic`, `p_value`, and `adjusted_p_value`.

## Before you start, ask the user

- Which cluster, which scheduler, and what storage quota.
- Whether R and the packages are available there, or a container is needed.
- How this repository and the 133 GB of data will get there.

## What to do

**Phase 0: make the harness cluster-ready.** Small changes, each with a test, and the 20-unit results must still reproduce afterwards.

- Make the output location configurable. `DEG_ROOT` in `deg/R/deg_common.R` is fixed to `deg`, so every unit's store and CSVs land inside the repository.
- Make the ARCHS4 paths configurable. They are fixed in `R/geomine_common.R`.
- Write a batch driver in `hpc/` that runs one unit per job, never stops on a failure, and writes one machine-readable outcome per unit. `deg/R/02_run_pipeline.R` stops at the first failed unit.
- Do not change the analytic choices in `R/execute_deseq2.R` (gene filter, size factors, shrinkage, seed). They are recorded as the executor version, `EXECUTION_SRC`.

**Phase 1: pilot (1,000 to 2,000 units).**

- Pick units to span both organisms, small and large sample counts, one and many contrasts, strata, adjusters, and interactions. Keep the list in `hpc/`.
- Run the node preflight, then one job per unit.
- Report runtime, memory, failures by cause, and storage. Compare with the sizing above.
- Convert each unit's CSVs to the output format below as the job finishes, and report the size. 780 GB of CSV is too large to keep.

**Phase 2: accuracy check, on the pilot.** Code goes in `accuracy/`.

Score each contrast from three independent sources and keep the scores as per-contrast flags.

1. **Public sample labels (human only).** Download the Wren lab labels (`github.com/SciSpectator/LLM-GEO-Label-Extractor`, file `published_data/data/06_final_labels_repaired/LLM_labels_all_samples_FINAL.csv.gz`, MIT license) and the perturbation sets (`huggingface.co/datasets/jsoul/geo-perturbation-grouping-test` and `-production`) into `accuracy/labels/`. First report how many of the 22,000 human designs each one covers. Then, for each covered contrast, check whether the two arms separate along the outside labels, and for perturbation studies whether case and control point the same way.
2. **Expression checks.** For knockout and knockdown contrasts, the annotation names the target (`focal_entity`, `action`): check that the target gene goes down. Where a factor is sex, check it against XIST and Y-linked genes.
3. **Hand review.** Draw a random sample of 200 contrasts, plus every contrast the first two sources disagree with. For each, read the GEO record and judge three things: right factor, right arms, right direction. Present these to the user for review; do not judge them alone.

Report an error rate with its uncertainty, split by organism and design type, and describe the common failure patterns. Reports go in `reports/`.

**Phase 3: full run.** Only after the user has seen the pilot and accuracy reports.

- Run all validated units (22,000 human, 26,149 mouse).
- Apply the expression checks and the label checks to every contrast they cover.
- Build the output below with the code in `collect/`.

## Output: what the results server reads

Everything goes in one results directory outside git. Settle the details in the pilot, but keep this shape, because the server brief is written against it.

| File | Content |
|---|---|
| `manifest.json` | Executor version (`EXECUTION_SRC`), this repository's commit, design version, GEOmetadb snapshot, ARCHS4 file versions, run dates, and counts of units and contrasts by outcome |
| `units.parquet` | One row per validated unit, including failures: `analysis_id`, `gse`, `organism`, `n_samples`, `status`, `n_contrasts_planned`, `n_contrasts_ok`, failure cause, runtime, peak memory |
| `contrasts.parquet` | One row per executed contrast. Columns below |
| `stats/` | Per-gene statistics as Parquet, partitioned by organism, with `contrast_id` plus all twelve CSV columns, unchanged in name and value |

Columns of `contrasts.parquet`:

- **Identity:** `contrast_id`, `analysis_id`, `gse`, `organism`.
- **Definition:** `type` (main or interaction), `factor`, `numerator`, `denominator`, `n_numerator`, `n_denominator`, `strata`, `adjusters`, and the GSMs in each arm.
- **Annotation:** `focal_entity`, `entity_class`, `action`, `numerator_description`, `denominator_description`, and the context fields, copied from the design without rewording.
- **Results summary:** `n_genes_tested`, and the number of genes up and down at adjusted p below 0.05.
- **Accuracy flags:** one column per check (`label_check`, `target_gene_check`, `sex_check`, `hand_review`), each `pass`, `fail`, or `not_applicable`, with the source of each label check named.
- **Versions:** executor version and design version.

Writing Parquet needs the `arrow` or `duckdb` R package, which is not in the runtime list. Ask the user before installing it.

## Rules

- Never write to the design store or to GEOmetadb. Open them read-only or work on copies.
- Nothing in this work needs a model call. Make none.
- Ask the user before starting cluster jobs larger than the pilot, and before pushing to a remote.
- Outside labels score designs. They never change or filter them.
- GEOMeta and the perturbation sets are for internal use until their authors confirm redistribution terms. Do not commit them or copy their content into anything public.
- Report what you verified and what you did not. If a step was skipped or a check failed, say so.

## Done when

- Every validated unit has an outcome in `units.parquet`, and failures are listed by cause.
- For the units GEOmine already executed (tables `de_study` and `de_result` in the design store, and the 20 units in `deg/REPORT.md`), the new results match the stored ones.
- Values in `stats/` equal the CSV values for 20 randomly chosen contrasts.
- The error rate is reported with the method used to measure it.
- The results directory is complete, with its total size reported.
- A short report covers what ran, what failed, what the accuracy check found, and what was not checked.

## Watch for

- **Exit code 0 is not success.** Read `de_study.status` and compare `n_contrasts_ok` with `n_contrasts_planned`.
- **The GEOmetadb file must be the exact July 2026 one.** A newer file makes every design look stale.
- **About 636 ARCHS4-backed series are missing** from the designs because of a gap in that snapshot. Leave them for a later top-up.
- **`deg/case_studies/` scripts are specific to one study.** Do not run them over other units.
- **Join on `ensembl_gene`, not symbols.** ARCHS4 mouse has more gene IDs than distinct symbols.
- **Agreement between two label sets is not proof.** Both read the same GEO text and inherit its errors. The expression checks are the independent evidence.
- **Mouse has no outside labels.** Its accuracy rests on the expression checks and hand review.

## Out of scope

Array designs, regenerating designs, moving to a newer GEOmetadb snapshot, and building the results server.
