Massively mine NCBI Gene Expression Omnibus (GEO) datasets using AI.

## Goal and scale

Two jobs at very different scales, kept separate — the split drives the architecture.

1. **Label all of GEO** — 289,746 series. Curation only: summary, theme, disease, tissue,
   perturbation, assay. Every series, regardless of organism, platform, or whether we can
   reanalyse it. Feeds the meta-analysis and the vocabulary harmonisation in `note.md`.
   "Regardless of organism" is load-bearing and survives the 1a/1b prompt split: the
   62,741 non-h/m/r series get a DIFFERENT condition vocabulary, not a skip.
2. **Reanalyse what has a usable expression matrix** — split into three independent Stage-2
   populations that share the same modality-independent design representation:
   - **2a: human + mouse RNA-seq** in the ARCHS4 gene-count matrices. This is the currently
     implemented population: 74,539 organism-specific analysis units (34,889 human + 39,650
     mouse), representing 73,236 unique GSEs after accounting for 1,303 mixed-organism series.
   - **2b: human + mouse microarray** in the supported local `GPL*_expression.h5` matrices
     under `data/external/`. These use limma, never DESeq2.
   - **2c: all remaining GSEs**, optional. This is the complement of 2a and 2b, attempted only
     when a usable expression matrix and a statistically correct modality backend are available.

   Every population produces the fold change and FDR the meta-analysis pools. An earlier
   "~20k" RNA-seq estimate in this file was wrong by about 3.7x — 2a alone is a much bigger
   job than it was scoped as, and 2b/2c need their own measured population and cost models.

For 2a alone the label-to-reanalysis ratio is therefore ~4:1, not the ~14:1 assumed before;
2b makes it smaller. The independence argument does not rest on the ratio alone and still
holds: labelling runs a cheap model over the larger population, reanalysis runs expensive
reasoning over the high-value one, and anchoring reanalysis on a cheap model's judgement
would invert that. But 74k is not "a small set you can afford to be sloppy about" — treat
every Stage-2 population's volume as a real constraint.

**Stage 1 output is a SEARCH INDEX, not a pipeline input.** Nothing downstream consumes it.
Stage 2 reads the brief and decides everything itself, including which series to attempt.
This is a hard rule, not a preference: the moment a curation field gates the reanalysis,
a cheap model is silently deciding what gets a fold change.

## Architecture

> **Stages 1, 2a/2b/2c, and 3 are split as described.** `run_llm_deseq2.R` remains only
> as a codegen compatibility wrapper; execution is `execute_deseq2.R` and makes
> no LLM calls.

| | population | model | reads | emits |
|---|---|---|---|---|
| **1a. Label** | 227,005, any human/mouse/rat sample | cheap | brief (label mode) | curation fields |
| **1b. Label** | 62,741, no h/m/r sample at all | cheap | brief (label mode) | curation fields |
| **2a. RNA-seq codegen** | 74,539 human/mouse ARCHS4 units | expensive | unit brief + platform | validated declarative R + contrasts |
| **2b. Microarray codegen** | supported human/mouse local arrays | expensive | unit brief + platform | validated declarative R + contrasts |
| **2c. Other codegen (optional)** | remaining GSEs with a usable matrix/backend | expensive | unit brief + platform | validated declarative R + contrasts |
| **3. Execute** | validated 2a/2b/2c units | none | stored validated design | per-contrast stats |

1a and 1b are ONE stage — same model, same brief mode, same table, same code path. They
differ only in the PROMPT VARIANT, because the condition vocabulary is organism-shaped:
`disease`/`injury`/`physiological_state` describe animals, `abiotic_stress`/`biotic_stress`/
`trait` describe plants and microbes. Letters, not numbers, so the table does not imply a
fourth labelling step. Under the implemented 2a/2b paths, 1b terminates at labelling because
those paths cover only human and mouse. Optional 2c may independently reanalyse a non-h/m/r
series when it has a usable matrix and backend; it must never obtain that work list from the
1b labels. The Stage-1 counts are measured over the snapshot, not estimated, and partition
GEO exactly (227,005 + 62,741 = 289,746).

**Stage 2 does not consume Stage 1 — at all.** No design, gate, or work list comes from
curation. Each Stage-2 population is enumerated independently from its expression source:

- 2a enumerates the human and mouse ARCHS4 count matrices; each candidate is
  `GSE__archs4_rnaseq__organism` with at least four GEO-joinable GSMs.
- 2b enumerates supported human and mouse microarray matrices under `data/external/`, using
  an explicit GPL-to-platform map rather than Stage-1 modality labels.
- 2c, when enabled, discovers the remaining matrix-backed GSEs independently and is the
  set complement of 2a and 2b. “The rest” does not authorize guessing a modality or fitting
  a series without a usable matrix and appropriate statistical backend.

The letters define work populations, not dependencies: 2a, 2b, and 2c may run in any order
or concurrently. A multi-modal GSE may produce distinct platform-specific analysis units in
both 2a and 2b; 2c is the GSE-level complement covered by neither 2a nor 2b.

The two stages are therefore INDEPENDENT and order-free — either can run first, both can run
concurrently, and re-running one never invalidates the other. `run_all.sh` runs label and
codegen concurrently in separate SQLite stores. The optional arrow runs backwards: a resolved
factor/level pair is a better harmonisation input than cheap-model free text.

Grep test for the invariant: no file outside Stage 1 (`annotate_gse.R`,
`annotate_parallel.R`, `annotate_batch.R`, the `*stage1_update*` selector/preflight, and
`eval_label_model.R`) and `make_report.R` (reporting) may query the `annotation` table.
Stage 2 (`stage2*`, `codegen_*`, `execute_*`) must never.

**The schemas version independently.** `LABEL_SCHEMA_VER` (stage 1) and `DESIGN_SRC`
(stage 2) move separately. Under the old shared version a design-rule change bumped the
schema and forced re-labelling — at 280k series, the most expensive mistake available.

**That argument applies AGAIN inside stage 1.** It is implemented with two axes:
`LABEL_SCHEMA_VER` versions the shared field shape, while `VARIANT_VOCAB_VER` versions
the 1a and 1b vocabularies independently. Tightening a plant enum bumps only 1b's
vocabulary version; the completed 227,005 h/m/r rows stay terminal. Both axes are stored
per row and participate in resumability.

### Stage 2 decisions

- Codegen reads unit metadata only—never expression values—and emits one constructor-only
  declarative R expression. Arbitrary R, regex assignment, DESeq2 calls, and file writes are
  rejected by an AST whitelist.
- Factor maps are exhaustive exact raw-value mappings. Validation refuses unmapped samples,
  unreachable levels, aliasing, rank deficiency, `"NA"` contrast arms, or <2 replicates.
- Regular contrasts are the default. Interactions require a clean replicated 2×2 plus `high`
  confidence and verbatim evidence for both setup and an effect-modification question;
  otherwise use within-stratum main contrasts.
- Codegen stores only the validated script, frozen GSM membership, hashes, terminal verdict,
  run provenance, and durable attempts in `data/geomine_stage2.sqlite`. Successful attempt
  payloads are deduplicated after promotion; failed responses remain for diagnosis. One repair
  call follows validation failure. Human-readable `.R` files are exported only on demand.
- Execution is a separate no-LLM pass. It regenerates the canonical design from the stored DSL,
  checks code/brief/design/matrix provenance, materializes contrast rows, records an outcome for
  every planned contrast, and reports `ok` only when all emit.
- The low-count pre-filter is `edgeR::filterByExpr` keyed on the CONTRAST'S OWN group
  (`min.count=5`, `min.total.count=10`, `min.prop=0.5`), not an absolute `rowSums>=10`.
  It feeds size-factor estimation, the dispersion trend and the test count entering BH,
  so it is versioned by `EXECUTION_SRC`, and `GEOMINE_GENE_FILTER=rowsums10` exists only
  to reproduce a pre-`v3` result. On an interaction the group is the 2x2 CELL, not the
  primary factor's marginal arm. Measurements: `docs/plan_gene_filter.md`.

### Current implementation

Stage 2a is implemented. Stage 2b has its local matrices and platform contract but still
needs its limma execution path; Stage 2c is optional and not implemented.

    Rscript R/select_gses.R        # pick test set -> data/selected_gses.txt
    Rscript R/select_nonhmr_gses.R # exact 62,741-series Stage-1b production list
    ./run_stage1b.sh --check       # Stage-1b production preflight; no paid calls
    ./run_stage1b.sh               # exact resumable Stage-1b production sweep
    GEOMINE_GEOMETADB=<newer.sqlite> ./run_stage1_update.sh --check  # incremental relabel preflight
    GEOMINE_GEOMETADB=<newer.sqlite> ./run_stage1_update.sh          # label only what a newer snapshot added
    ./run_all.sh                   # parallel curate -> codegen -> execute -> report
    Rscript R/test_annotation_schema.R # Stage-1 schema/storage checks (hermetic)
    Rscript R/test_label_routing.R # exact, exhaustive Stage-1a/1b partition
    Rscript R/test_label_variants.R # unified non-h/m/r prompt/enum checks
    Rscript R/test_factor_values.R # unit tests for level assignment (hermetic)
    Rscript R/test_superseries_routing.R # Stage-1 label / Stage-2 skip boundary (hermetic)
    Rscript R/test_stage1_update.R # incremental-update carry-forward rule (hermetic)
    Rscript R/test_llm_provider.R  # provider routing, usage-log migration, pricing (hermetic)
    Rscript R/test_annotate_batch.R # Batch runner lifecycle against a fake API (hermetic)
    Rscript R/test_stage2_split.R    # Stage-2 DSL/schema/codegen/execution checks (hermetic)

Metadata (GEOmetadb) → brief → two independent LLM stages. `annotate_gse.R` labels;
`codegen_deseq2.R` derives and validates a declarative design from the same brief.
`execute_deseq2.R` independently runs only stored validated designs. All passes are
resumable. Stage 2 treats `validated`, `superseries_skipped`, and `abstained` as terminal
for matching provenance, so a re-run does not re-pay for them.

### Stage 1 model policy (2026-11-25)

The Stage-1 index is deliberately **multi-model**. Models change over time; a model
change alone never triggers relabelling. Every row through the 2026-09-14 snapshot is
`gpt-5.6-sol` (Azure, `low`); new update work is labelled by `STAGE1_LABEL_MODEL`
(`gpt-6.2-sol`, OpenAI direct, `low`), and rows from any model in
`ACCEPTED_LABEL_MODELS` (`R/stage1_update_common.R`) carry forward. A model enters that
list only deliberately, with an eval-set comparison against production labels
(`R/eval_label_model.R`; `docs/eval_gpt-6.2-sol.md`). Schema and vocabulary versions
still must match exactly — they define what a field means; a model only changes how
well it is filled. Each row's `model` column records which model wrote it.

`chat_azure.R` routes by model name: models in `OPENAI_DIRECT_MODELS` go to
`api.openai.com/v1/responses` with `OPENAI_API_KEY` (and `store=false`); all others go to
the Azure resource with `AZURE_API_KEY`. The request body is identical across providers.
The OpenAI key measured 40M tokens/minute and 15k requests/minute on 2026-11-25.

**Batch transport.** `run_stage1_update.sh` sends OpenAI-direct models through the
Batch API (`R/annotate_batch.R`; `ANNOT_TRANSPORT=sync` forces the PSOCK pool). Request
bodies come from the same `label_messages()`/`llm_request_body()` as the synchronous
path and replies go through the same `parse_label_reply()`/`store_row()`, so only the
ledger's `transport` column and the usage log's `tier` differ. All batch state is
durable in the store (`annotation_batch`, `annotation_batch_item`): prepare writes
size-split JSONL under `data/stage1_batch/` (≤150 MB per file; every line repeats the
~20 KB system prompt), submit adopts an already-created remote batch rather than paying
for a second, ingest settles each item exactly once, and a validation failure gets one
repair batch (round 2) carrying the synchronous path's corrective message. Request
failures and expiries close as `request_failed` and are resent by the next invocation,
never by the same one. The launcher submits 1a and 1b before waiting on either; Ctrl-C
and re-run with the same `GEOMINE_RUN_ID` resumes polling. Inspect with
`ANNOT_VARIANT=1a Rscript R/annotate_batch.R status`.

The 1a/1b production launchers (`run_all.sh`, `run_stage1b.sh`) remain pinned to
`gpt-5.6-sol`: they run FULL lists, and the runner's terminal check keys on the exact
model, so pointing them at another model would relabel the whole population.

### Stage 1 bulk-run contract (the July 2026 gpt-5.6-sol sweeps)

The production 1a configuration is `gpt-5.6-sol` at `low` reasoning effort with 180
persistent PSOCK workers (`run_all.sh` supplies `--max-connections=512`). Do not substitute
`gpt-5.6-luna`; Sol was the selected tier. The Azure deployment limits WERE 10M tokens/minute
and 10k requests/minute for the July 2026 sweeps; the measured 500-GSE Sol/low run then
sustained roughly 454 completed datasets/minute after startup, projecting the 227,005-series
1a pass at about 8.3 hours. On 2026-09-19 the same deployment reported 1,197,000
tokens/minute and 1,197 requests/minute (`results/llm_rate.tsv`, `limit_tokens`), and it
now rejects with HTTP 429 instead of hanging. 180 workers then fail ~20% of calls; read
the `limit_tokens` header from a recent run and size the pool to it (about 24 workers at
1.2M TPM) via `ALLOW_NONPROD_STAGE1=1 ANNOT_WORKERS=<n>` before assuming the 180-worker
contract still holds.

The annotation request has a 30-second per-attempt timeout, at most three HTTP attempts,
an 8-second maximum retry backoff, and a 3,000-token output cap. These are deliberate bounds
on long tails. Keep dynamic one-GSE scheduling: a slow request occupies one worker rather
than pinning a static chunk. The system prompt is the shared cache prefix; cache keys are a
small stable shard pool, auto-sized to `max(12, ceiling(workers * 0.4))` (72 keys at 180
workers). One request per shard warms the prefix before bulk dispatch, with a full first
request as a fail-fast deployment/parameter check.

`data/geomine.sqlite` has two Stage-1 tables with different jobs:

- `annotation` is the latest materialized annotation per GSE. A row is resumably terminal
  only when status is `ok` and model, label schema, prompt variant, and GEOmetadb snapshot
  all match the current run. SuperSeries are normal curated rows with
  `series_type='superseries'`, not a Stage-1 skip status.
- `annotation_attempt` is the durable lifecycle ledger. It records run id, model, reasoning
  effort, schema, prompt variant, snapshot, worker PID, timestamps, elapsed time, status,
  and error. A normal failure closes its attempt; an unexpectedly unwound call becomes
  `worker_error`; a worker killed before cleanup remains `in_progress`; the next attempt
  for that same provenance marks the predecessor `stale`.

Only one annotation runner may target a store at once; both sequential and parallel paths
hold `<store>.annotate.lock`. On completion or an interrupt that lets R unwind, the parallel
runner atomically refreshes `results/annotation_retry.tsv` (diagnostics) and
`results/annotation_retry.txt` (newline GSEs, directly runnable as the input list). A hard
master-process kill cannot execute exit hooks, but the ledger survives; rerunning the full
original list automatically skips terminal rows and retries failures/missing work. Sourcing
`annotate_parallel.R` is inert by design and must never launch paid work.

#### Starting the Stage-1b production sweep

Use `run_stage1b.sh`, not `run_all.sh`: Stage 1b is an independent leaf and must not
restart Stage 2 or the completed 1a population. The launcher fixes the variant, Sol/low
model configuration, 180-worker pool, store, retry paths, and 512-connection R limit. It
regenerates and proves the exact 62,741-GSE complement, runs the Stage-1 routing/prompt/
storage tests, verifies snapshot and prompt provenance, and refuses to spend if anything
does not match.

From the repository root, first choose ONE run id and retain it for every resume:

    export GEOMINE_RUN_ID=prod-stage1b-20260721
    ./run_stage1b.sh --check

`--check` makes no LLM calls. Once it reports `Stage 1b preflight OK`, start the sweep on
macOS under `caffeinate`; `pipefail` ensures the shell reports a failed/incomplete pass
rather than `tee`'s success:

    set -o pipefail
    caffeinate -dimsu ./run_stage1b.sh 2>&1 | \
      tee -a "results/stage1b-${GEOMINE_RUN_ID}.log"

Monitor without touching the writer:

    tail -f "results/stage1b-${GEOMINE_RUN_ID}.log"
    sqlite3 data/geomine.sqlite \
      "SELECT status,count(*) FROM annotation WHERE prompt_variant='1b' AND vocab_ver='v2' GROUP BY status;"
    wc -l results/stage1b_retry.txt

Stop with Ctrl-C and let R unwind; the retry reports will refresh atomically. Resume by
exporting the SAME `GEOMINE_RUN_ID` in a new shell and running the same `caffeinate`
command. The full original list is intentional: matching terminal rows are skipped and
only failures/missing work are paid again. Do not hand-edit the work list or launch a
second annotation writer. A hard kill leaves durable `in_progress` attempts, which the
next run marks stale when it retries them.

The launcher exits nonzero while `results/stage1b_retry.txt` is non-empty. Completion is
the explicit message `STAGE 1b COMPLETE: all 62,741 GSEs terminal`; verify the retry file
has zero lines and the SQL query reports 62,741 `ok` rows.

#### Updating Stage 1 to a newer GEOmetadb snapshot

GEOmetadb updates are MOSTLY additive: a newer snapshot is a superset of the labelled
series, and gse rows are never rewritten. Existing series' sample sets CAN change,
though (the 2026-11-25 repair added samples to ~4,100 series and dropped stale links
from 12), which is exactly what the per-row `n_samples` guard below catches. Use `run_stage1_update.sh`, never a full-list
rerun. The runner keys a terminal row on an EXACT `snapshot` match, so under a new
snapshot every finished row looks non-terminal and nothing warns; a full 290k-list run
would silently re-pay ~$16k to add ~6k series. The launcher instead feeds the runner an
explicit list from `R/select_stage1_update.R`, whose carry-forward rule lives in
`R/stage1_update_common.R`: an `ok` row is reused only if the GSE still routes to the same
variant, its model is in `ACCEPTED_LABEL_MODELS`, schema/vocabulary match exactly, and its
stored `n_samples` equals the live joinable
sample count in the new snapshot (`gse_gsm JOIN gsm`, as the brief reads it; the per-row
additive guard). Everything else is work, tagged
`new`, `not_ok`, `routing_changed`, `provenance`, or `sample_count_changed`. The selector
refuses to write a list that would relabel more than `STAGE1_UPDATE_MAX_RELABEL` (default
2,000) already-labelled GSEs — a large non-`new` count means the store was not recognised
and the run would be a silent full relabel.

Two rules, both load-bearing:

- **Do not replace `data/GEOmetadb/GEOmetadb.sqlite`.** Every Stage-2 provenance check
  (`codegen_is_current`, the execute work lists, `deg/` staleness) keys on that file's
  snapshot; swapping it makes all stored codegen look stale and empties the execute work
  list. Only the update launcher reads the newer file, via `GEOMINE_GEOMETADB`, and it
  refuses the default path. The `annotation` table then legitimately carries rows from
  more than one snapshot.
- **Register the new snapshot's partition first.** `KNOWN_LABEL_PARTITIONS` in
  `label_routing.R` maps each metaInfo timestamp to its measured total/1a/1b triple, and
  every selector and preflight calls `assert_label_partition`. An unregistered snapshot
  is refused, and the error prints the measured triple as a paste-ready registry entry;
  check the counts, then add it deliberately. A changed triple under an already
  registered timestamp (an in-place repair) is refused the same way.

`config/stage1_known_unlabelable.txt` lists GSEs whose label brief cannot fit the model
context (four series with ~56k characters of characteristics per sample); the selector
excludes them so a permanent failure does not keep the launcher red.

    export GEOMINE_GEOMETADB="$HOME/Documents/GitHub/GEOmetadb/data/GEOmetadb_update.sqlite"
    export GEOMINE_RUN_ID=stage1-update-$(date +%Y%m%d)  # keep the SAME id for every resume
    ./run_stage1_update.sh --check                    # no paid calls
    set -o pipefail
    caffeinate -dimsu ./run_stage1_update.sh 2>&1 | tee -a "results/${GEOMINE_RUN_ID}.log"

On completion the launcher itself rewrites `results/annotations.csv` (`make_report.R`)
and prints the run's cost (`llm_cost.R`); neither is a manual step any more. If the
selector refuses on the relabel bound, read its per-reason breakdown before raising
`STAGE1_UPDATE_MAX_RELABEL` — `sample_count_changed`/`routing_changed` are legitimate
(an upstream repair), `provenance` means the store was not recognised.

The variants run sequentially (they share the store lock) with retry files
`results/stage1_update_<variant>_retry.{tsv,txt}`; the launcher exits nonzero while
either is non-empty. A second `--check` after completion must report 0 to run. The
2026-09-14 snapshot added 6,179 series (5,469 → 1a, 710 → 1b). The 2026-11-25 snapshot
(301,634 = 237,400 + 64,234) adds 5,709 more (4,926 → 1a, 783 → 1b), selected with 0
relabels; they are the first rows labelled by `gpt-6.2-sol`.

That file was later REPAIRED IN PLACE under the SAME metaInfo timestamp: the upstream
2024-03-06 snapshot had no gsm rows for series made public Feb–Mar 2024 (gsm 8,814,077 →
8,852,718). The registered triple is now the repaired 301,634 = 238,790 + 62,844, so the
pre-repair copy is refused. 4,126 July-labelled rows had stale `n_samples` (4,092 labelled
from sample-less briefs; 1,390 routed 1b → 1a) and were relabelled under run
`stage1-repair-20261125` with `STAGE1_UPDATE_MAX_RELABEL=4200`. The pinned July DB has the
same gap, so ~636 ARCHS4-backed GSEs are absent from Stage 2a (not yet addressed).

RETIRED, recoverable from git: `run_deseq2.R` (deterministic executor) and `audit_design.R`
(audited a Stage-1 design that no longer exists). Both read design columns the label schema
dropped. `geomine_common.R` still defines `factor_values()`/`absent_level()`, which they were
the only callers of — now reachable only from `test_factor_values.R`.

## Platforms

Two modalities with **different statistics**. Stage 2 must resolve the platform from the
series' GPL and decide explicitly, not infer.

- **Stage 2a RNA-seq** (ARCHS4 gene counts) → DESeq2 on raw integer counts.
- **Stage 2b Affymetrix** → RMA-normalised log2 intensities → limma. DESeq2 is *wrong* here: it
  models counts with a negative binomial; intensities are continuous and already log-scale.
- **Stage 2c other modalities** → only a backend justified for that matrix representation;
  unsupported modalities are skipped rather than coerced into DESeq2 or limma.

| GPL | organism | array | GEO series |
|---|---|---|---|
| GPL570 | human | HG-U133 Plus 2.0 | 5641 |
| GPL96 | human | HG-U133A | 1125 |
| GPL571 | human | HG-U133A 2.0 | 636 |
| GPL6244 | human | HuGene 1.0 ST | 1872 |
| GPL1261 | mouse | Mouse430 2.0 | 4536 |
| GPL6246 | mouse | MoGene 1.0 ST | 2496 |

Verified against the snapshot; counts are GEO-wide, not ARCHS4-restricted. Two gotchas:

- **GPL570 is human**, with no mouse counterpart. The mouse analogue of GPL6244 (HuGene
  1.0 ST) is GPL6246 (MoGene 1.0 ST).
- **GPL570 has NO row in GEOmetadb's `gpl` table** despite 5641 series using it, so a
  lookup joining `gpl` silently returns nothing for the most common array. Resolve
  supported platforms from an explicit GPL→platform map; use `gpl` only as a fallback.

The design (factor, levels, contrasts, sample assignment) is IDENTICAL across modalities —
only the fit differs. Keep the design representation modality-independent so the array
backend is a new execution path, not a second copy of the design reasoning.

## Key files (R/)

- `geomine_common.R`  shared: GEOmetadb reads, characteristic parsing, design triage,
  brief builder, ARCHS4 counts reader, colData materialization
- `label_routing.R`  the frozen exact 1a/1b boundary, the exhaustive GSE index cached
  per database file, and `KNOWN_LABEL_PARTITIONS`, the registered total/1a/1b triple of
  every snapshot Stage 1 has run against; sample-less GSEs belong to 1b rather than
  disappearing from the corpus
- `select_hmr_gses.R` / `select_nonhmr_gses.R`  production work lists drawn from that
  one shared partition (227,005 + 62,741 = 289,746 on the 2026-07-19 snapshot)
- `stage1_update_common.R` / `select_stage1_update.R` / `preflight_stage1_update.R`
  incremental relabel for a newer snapshot: the cross-snapshot carry-forward rule, the
  per-variant work-list writer, and its read-only preflight (`run_stage1_update.sh`)
- `label_variants.R`  the unified 1b prompt; animal, plant, microbe, and catch-all
  vocabularies are branches inside one prompt variant, not separate work queues
- `annotate_gse.R` / `annotate_parallel.R`  brief → LLM → annotation table. LABEL-ONLY
  schema `LABEL_SCHEMA_VER` v7 records deterministic `series_type`,
  `one_sentence_summary`, `biological_topics`, typed
  `conditions`, typed `biological_materials`, `focal_entities`, `perturbations`,
  `comparison_dimensions`, `data_modalities`, `design_features`, and `curation_status`.
  No sample-level design, contrast, or analyzability fields — Stage 2 derives those
  independently. The summary is exactly one sentence and, when supported, states purpose,
  modality, directly assayed biological material plus organism/model/clinical context,
  principal groups and comparator explicitly as "by comparing X against Y", and other
  major design dimensions. Prompt examples enforce this form. `ANNOT_VARIANT` selects 1a
  or 1b; each row stores both the prompt variant and its `vocab_ver`, or the row is not
  interpretable against a vocabulary that differs between variants.
- `stage2_common.R`  organism-specific analysis units, Stage-2 schema, declarative-R
  constructors/AST whitelist, canonical validation, exact sample materialisation
- `codegen_deseq2.R`  brief → LLM declarative design → validate/store; never reads
  expression values or runs DESeq2. `run_llm_deseq2.R` is its compatibility wrapper.
- `execute_deseq2.R`  revalidates stored code/provenance → DESeq2; no LLM dependency.
  `codegen_parallel.R` and `execute_parallel.R` are the corresponding bulk runners.
- `test_annotation_schema.R`  hermetic tests for the label schema, prompt enums,
  and array serialization
- `test_factor_values.R`  unit tests for `squash()` / `factor_values()` / `absent_level()`
- `select_gses.R`, `make_report.R`, `run_all.sh`
- `chat_azure.R`  Responses API wrapper for Azure (`AZURE_API_KEY`) and OpenAI direct
  (`OPENAI_API_KEY`), routed by model via `llm_provider()`; logs one token-usage row per
  API call, since every stage's LLM traffic funnels through it
- `llm_cost.R`  totals usage per run and per stage/provider/model/tier, priced by
  `config/llm_rates.csv` (cache writes billed separately for OpenAI)
- `annotate_batch.R`  Stage-1 labelling through the OpenAI Batch API (prepare →
  submit → poll → ingest → repair round); resumable, one variant per process
- `eval_label_model.R`  compares a candidate label model's eval-set store against
  production labels for the same GSEs; the evidence for `ACCEPTED_LABEL_MODELS`
- `fetch_gse.R`  standalone: one GSE → ARCHS4 counts + markdown brief (uses GEOquery).
  Keeps its OWN copy of `squash()` — change both together.

## Data & outputs

- `data/GEOmetadb/GEOmetadb.sqlite`  source metadata (read-only, ~23 GB); provenance
  is read from `metaInfo` (`2026-07-19 18:53:21` for the snapshot Stage 2 is pinned to),
  never copied into a source constant. Stage-1 rows may also carry a newer registered
  snapshot (`2026-09-14 14:14:50`, `2026-11-25 11:32:45`), read via `GEOMINE_GEOMETADB`
  by the update launcher. `~/Documents/GitHub/GEOmetadb/data/GEOmetadb_update.sqlite` is
  updated IN PLACE and now holds the 2026-11-25 snapshot; the September one survives only
  as `GEOmetadb_update_2026-09.sqlite.gz`
- `data/external/ARCHS4/*_gene_v2.latest.h5`  Stage-2a uniformly-processed counts (human/mouse)
- `data/external/ARCHS4/GPL*_expression.h5`  Stage-2b human/mouse Affymetrix matrices
- `data/cache/archs4_gsms.rds`  cached ARCHS4 accession set (rebuilt when an h5 is newer)
- `data/geomine.sqlite`  Stage-1 store: `annotation`, `annotation_attempt`, and the Batch
  state tables `annotation_batch` / `annotation_batch_item`
- `data/stage1_batch/`  Batch input/output/error JSONL, kept for audit
- `data/geomine_stage2.sqlite`  independent Stage-2/3 store: `de_codegen_run`, `de_script`,
  `de_codegen_attempt`, then execution-materialized `de_contrast`, `de_execution_attempt`,
  `de_study`, and `de_result`; no `de_design` or per-unit codegen files
- `results/`  `SUMMARY.md`, `annotations.csv`, `de_summary.csv`, `report.html`,
  `deseq2/<analysis_id>/<contrast_id>.csv` (per-gene stats), `llm_usage.tsv`,
  `annotation_retry.tsv` (unresolved diagnostics), `annotation_retry.txt` (runnable list)
- `config/llm_rates.csv`  USD per 1M tokens per provider/model/tier (standard, batch);
  blank rates report tokens only

Design and limitations: `docs/PIPELINE.md`, `docs/extraction_spec.md`. Audit results, cost
model, and the ranked follow-up backlog: `note.md`.

## Design invariants

Load-bearing rules, each learned from a SILENT failure — wrong numbers, no error. Treat
them as constraints, not preferences. `R/test_factor_values.R` pins the matching ones;
reasoning lives in comments at each definition.

1. **Ambiguity is refused, never guessed.** A dropped contrast is safe; a mis-assigned one
   is silent garbage. `resolve_level` returns NA on ambiguity, and `factor_values` drops a
   factor whose patterns collide onto one token but name different levels.
2. **Stratify and adjust are exclusive.** An adjuster enters the FORMULA (all samples
   kept); a `stratum` SUBSETS. A factor named in a stratum must have role `primary`; a
   pooled-over factor must have an adjuster role. The choice is bounded by REPLICATION, not
   by the kind of factor: stratify only if every cell keeps ≥2 samples in both arms,
   otherwise pool. Stratifying an unreplicated design (10 cell lines × 4 doses, one sample
   per cell) yields contrasts that are all n=1 vs n=1.
3. **`absent_level` names the baseline arm.** A rule-5c split maps only the token that is
   PRESENT, so vehicle samples match nothing — they are an ARM, not missing data.
   Unmatched-without-a-declaration stays the `"NA"` sentinel and is never a contrast side.
4. **`squash()` keeps a `+`/`-` at a token boundary** (it names the level: `Wnt+` vs
   `Wnt-`, `CD4+/CD4-`, `+dox/-dox`) and drops one BETWEEN alphanumerics as a separator
   (`LCL-161` == `lcl 161`, `5-FU`, `LH+2` → `lh2`). Diacritics fold to ASCII. Squashed
   matching is tolerant by design; an explicit `absent_level` protects that arm from it.
5. **The brief has two modes, and each stage must use its own.** `brief_for(con, gse, mode)`:
   - `"reanalyse"` — lists ONLY samples with a usable expression matrix. Everything the
     model reads (sample table, triage, blocking) describes the series that can actually be
     fitted, or replication and abstention are judged against samples the fit never sees.
     On the 100-GSE set that is 27 studies, 1003 → 561 GSMs.
   - `"label"` — the series as GEO published it. NO ARCHS4 involvement, no design analysis,
     sample table capped at `MAX_LABEL_SAMPLE_ROWS` (500; override per call with
     `max_sample_rows=`). A GSE with no joinable GSM rows gets a study-metadata-only brief
     and remains in 1b. Gating labels on ARCHS4 membership would drop ~74% of the corpus
     (only ~74k of ~280k series are in ARCHS4) and describe the rest by their analysable
     subset.

   Over the cap the rows are a RANDOM sample seeded by accession, never the first N: GEO
   orders samples by group, so a head slice can show one arm and hide the contrast. Seeded
   because the brief must stay a pure function of (snapshot, generator, gse) — that is what
   lets it go unstored while `brief_hash` drives change detection.

   The two modes yield DIFFERENT briefs for one GSE, so their `brief_hash` values differ.
   That is correct — different inputs, per-stage change detection. Do not unify them.
6. **Parallel paths that materialise a design must agree.** Codegen validation and execution
   both parse the stored DSL through `stage2_common.R`; execution rejects any canonical-hash
   disagreement. Keep that representation modality-independent when adding arrays.
7. **Statistics follow the modality, not the pipeline.** Counts → DESeq2; array intensities
   → limma. RNA-seq execution now enforces `platform='archs4_rnaseq'`; no array path exists yet.
8. **SuperSeries routing is stage-specific.** Stage 1a/1b label the umbrella record and
   store `series_type='superseries'`; Stage 2 independently records the terminal
   `superseries_skipped` verdict before counts or an LLM call. Never gate Stage 2 on the
   Stage-1 field. Evidence in `note.md`.
9. **Single-run deltas on JUDGEMENT checks are noise.** `varying_factor_ignored` and
   `disease_in_theme` swing between runs with no related change; they have been over-read
   before. MECHANISM checks are deterministic and can be read from one run.
10. **Interactions are evidence-gated, not geometry-gated.** A clean replicated 2x2 is
    necessary but not sufficient. Extract an interaction only when the LLM is highly
    confident that the study's stated biological question is effect modification and cites
    verbatim evidence for both setup and question. Otherwise use ordinary within-stratum
    contrasts.

## Environment

R 4.6; packages: DBI, RSQLite, rhdf5, DESeq2, edgeR, httr2, jsonlite, digest, filelock (+ GEOquery/Biobase
for fetch_gse.R; an Affymetrix path adds affy/oligo + limma). macOS parallel annotation
needs `OBJC_DISABLE_INITIALIZE_FORK_SAFETY=YES`.


**Token cost** We have lots of tokens to use so it is not a primary concern.
