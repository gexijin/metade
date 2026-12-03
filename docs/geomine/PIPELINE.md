# GEOmine annotation and reanalysis pipeline

GEOmine has independent curation, RNA-seq design, and microarray design jobs,
followed by modality-specific deterministic execution:

```text
GEOmetadb ──> annotate_gse.R ─────────────────────────> annotation        [LLM]
     │
     └──────> codegen_deseq2.R ──> validated DSL ─┐                     [LLM]
ARCHS4 metadata ──────────────────────────────────┘
ARCHS4 counts + stored DSL ──> execute_deseq2.R ──> DE CSVs/results     [no LLM]

GEOmetadb ──> codegen_microarray.R ──> validated DSL ─┐                 [LLM]
GPL*_expression.h5 metadata ─────────────────────────┘
array expression + stored DSL ──> scale check/normalize ──> limma DE   [no LLM]
```

Stage 1 is a search index. Stage 2 never queries it. Human and mouse ARCHS4
membership is enumerated independently, so a mixed-organism GSE becomes two
analysis units such as `GSE123__archs4_rnaseq__human` and
`GSE123__archs4_rnaseq__mouse`.

Stage 2b is an isolated copy rather than a dependency of the running Stage 2a
sweep. See [STAGE2B.md](STAGE2B.md) for its measured population, normalization
audit, smoke set, and sweep safety gate.

## Programs

| program | role | LLM? |
|---|---|---|
| `annotate_gse.R` | label a published GEO record | yes |
| `stage2_common.R` | analysis-unit routing, schema, DSL parser, canonical validator | no |
| `codegen_deseq2.R` | brief to validated declarative R | yes |
| `codegen_parallel.R` | persistent PSOCK, dynamic one-unit codegen; default 180 workers | yes |
| `run_llm_deseq2.R` | compatibility wrapper for codegen only | yes |
| `execute_deseq2.R` | validated stored design to DESeq2 results | no |
| `execute_parallel.R` | parallel stored-design execution | no |
| `stage2b_common.R` | explicit GPL routing and copied DSL validator | no |
| `codegen_microarray.R` / `codegen_microarray_parallel.R` | microarray brief to validated declarative R | yes |
| `execute_limma.R` / `execute_limma_parallel.R` | RMA/log2 matrix plus stored design to limma results | no |
| `make_report.R` | SQLite to reports/CSV exports | no |

## Declarative boundary

The model can emit only one `geomine_design(...)` expression made from
whitelisted constructors. It cannot assign variables, call DESeq2, use regex,
write files, define guards, or run arbitrary R. Every factor map enumerates exact
raw metadata values. The parser walks the AST before evaluating constructors in
an empty environment.

Validation derives a canonical document and checks:

- exhaustive, unique raw-value mappings with no fall-through;
- references, factor roles, strata/adjuster exclusivity, formula rank, and aliasing;
- two samples per main arm or per cell of a 2x2 interaction;
- interactions only when both setup and interaction-focused biological-question
  confidence are `high`, with separate verbatim evidence; otherwise regular
  within-stratum main contrasts;
- one stable `contrast_id` per executable specification;
- exact included GSMs, arm counts, raw sources, and mapped levels;
- semantic annotations against executable factor/level names;
- verbatim evidence through stable study/sample/characteristic source IDs;
- a mechanically derived estimand, held-fixed/adjuster lists, and interaction ordering.

One repair request is allowed only after declarative validation fails. Abstentions
and SuperSeries skips are terminal codegen verdicts.

## Storage

Stage 1 and Stage 2 use independent databases so their bulk LLM passes can run
concurrently. `data/geomine.sqlite` contains only curation. Codegen writes the
minimum durable state to `data/geomine_stage2.sqlite`:

- `de_codegen_run`: model, prompt, schema, snapshot, and code revision once per run;
- `de_script`: frozen GSM membership, latest verdict, validated declarative R, and hashes.
  A failed regeneration marks a retained prior script non-current instead of deleting it;
- `de_codegen_attempt`: every request/repair lifecycle; failed responses are retained,
while a successful response is cleared after its identical DSL is promoted to `de_script`.

Stage 2b uses the same lifecycle shape in `data/geomine_stage2b.sqlite`; it never
opens the Stage 2a store. Its outputs are under `results/limma/`.

Codegen writes no per-analysis `.R` or JSON files and does not persist canonical JSON.
Use `Rscript R/export_design.R <analysis_id>` to print a validated design, or add
`--out path.R` for an explicit human-review export.

Stage 3 reparses the DSL, regenerates and hash-checks the canonical design, then creates:

- `de_contrast`: exact execution and biological contract by immutable `contrast_id`;
- `de_execution_attempt`: executor provenance and complete captured diagnostics;
- `de_study`: latest unit execution outcome;
- `de_result`: one latest outcome per planned contrast.

Reporting joins execution rows back to the current `de_script` hashes, so an older
execution plan is ignored immediately if a later codegen verdict or design supersedes it.

Generated gene statistics live at
`results/deseq2/<analysis_id>/<contrast_id>.csv`. They include Ensembl ID, ARCHS4
symbol, base mean, raw fold change and log2 fold change, raw standard error,
`ashr`-shrunken fold change and log2 fold change, posterior SD, statistic, p-value,
and adjusted p-value. Raw Wald statistics and FDR remain unchanged; shrinkage is an
additional effect-size estimate rather than a replacement significance test.

Stage-3b statistics live at `results/limma/<analysis_id>/<contrast_id>.csv`.
They retain limma's raw log2 fold change, moderated standard error/t, p-value,
BH FDR, and log odds, and add `ashr`-shrunken log2 fold change plus posterior SD.
The study/result rows also expose the detected array scale and normalization
method; unsupported scales receive an explicit outcome and no gene CSV.

## Run

```bash
# Full sequence
./run_all.sh

# Codegen only (no expression reads or DE results)
GEOMINE_STAGE=de_codegen Rscript R/codegen_deseq2.R GSE100183
GEOMINE_STAGE=de_codegen Rscript R/codegen_parallel.R 5 --limit 50

# Human-review export only when requested
Rscript R/export_design.R GSE100183__archs4_rnaseq__human --out /tmp/GSE100183.R

# Execute only stored validated designs (no LLM traffic)
Rscript R/execute_deseq2.R --analysis-id GSE100183__archs4_rnaseq__human
Rscript R/execute_parallel.R 2 --limit 50

# Hermetic Stage-2 contract tests
Rscript R/test_stage2_split.R
Rscript R/test_stage2b.R
```

Both passes recalculate provenance. Codegen reuses terminal rows only when model,
effort, design source, prompt, brief, snapshot, and matrix fingerprint match.
Execution reparses the DSL, compares code/canonical/brief/matrix hashes, and then
reuses successful contrast rows or retries only missing/failed contrasts. The
independent `EXECUTION_SRC` also invalidates results when fit, shrinkage, or output
semantics change without invalidating paid codegen. A study is `ok` only when every
planned contrast is `ok`.

The parallel codegen runner has the same bulk-request envelope as Stage 1:

- persistent PSOCK workers, each with long-lived GEOmetadb/SQLite connections and
  worker-local quota state;
- load-balanced one-unit scheduling, a full real-request preflight, then stable
  prompt-cache shard warm-up;
- one exclusive `<stage2 store>.codegen.lock`, WAL, and a 180-second SQLite busy
  timeout;
- atomic `results/codegen_retry.tsv` diagnostics plus the directly runnable
  `results/codegen_retry.txt` GSE list on normal or unwindable interrupted exits;
- a nonzero exit when any analysis unit remains nonterminal.

Operational parameters are environment-overridable: `STAGE2_REQUEST_TIMEOUT`
(default 120 seconds), `STAGE2_MAX_OUTPUT_TOKENS` (8,000),
`STAGE2_CACHE_SHARDS` (otherwise `max(12, ceiling(workers*0.4))`),
`STAGE2_CACHE_WARM`, `CODEGEN_RETRY_REPORT`, and `CODEGEN_RETRY_LIST`. HTTP retries,
backoff, and quota admission use the shared `AZURE_MAX_TRIES`,
`AZURE_MAX_BACKOFF`, `AZURE_RATE_TARGET`, and `AZURE_RATE_MAX_WAIT` settings.

For deadline-driven coverage, `STAGE2_FIRST_SWEEP=true` makes exactly one model
request per request-making unit and defers declarative validation failures to the
normal retry list. A later run over that list without `STAGE2_FIRST_SWEEP` restores
the one inline repair call. Transport failures are likewise retried by the later
pass rather than inside the first-sweep request.

## Rollout

The measured deadline configuration is Sol/low, 180 workers, and
`STAGE2_FIRST_SWEEP=true`. On the frozen 500-unit batch it completed in 5.0
minutes including 180-process startup, cache warming, and the final timeout wave;
350 units were terminal and 150 were durably queued. Successful calls had p99
2,985 output tokens and a maximum of 3,849, so the 8,000-token production cap
keeps more than 2x observed headroom. Use `run_stage2_sweeps.sh` to make repeated
one-attempt coverage sweeps, then bounded inline-repair passes over only the
residual list. These measurements and `run_stage2_sweeps.sh` apply only to
Stage 2a. Stage 2b has its own safety-gated launcher and has not started a sweep.
