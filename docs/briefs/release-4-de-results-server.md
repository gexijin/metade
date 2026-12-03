# Release 4: DE results server

This brief is self-contained. All paths are relative to the root of this repository (`metade`). Read [CLAUDE.md](../../CLAUDE.md) for the layout, then this brief.

**Prerequisite:** the DE run in [de-run.md](de-run.md) is complete, and the user has accepted its accuracy report.

## Goal

Build an MCP server over the executed DE results. An AI agent helping a biologist should be able to find contrasts about a topic, see how one gene behaves across all of them, and get the full statistics for any contrast.

## Why it matters

This is the release that turns files into answers. "What happens to gene X in condition Y across published studies?" becomes one query. It is also the part no other resource offers.

## What you start with

The DE run leaves one results directory, outside git. Ask the user where it is.

| File | Content |
|---|---|
| `manifest.json` | Executor version, design version, GEOmetadb snapshot, ARCHS4 versions, run dates, and counts by outcome |
| `units.parquet` | One row per analysis unit with its outcome |
| `contrasts.parquet` | One row per executed contrast, about 114,000 rows |
| `stats/` | Per-gene statistics as Parquet, partitioned by organism (human, mouse) |

`contrasts.parquet` has, per contrast:

- **Identity:** `contrast_id` (`ctr_` plus 24 hex characters), `analysis_id` (such as `GSE123__archs4_rnaseq__human`), `gse`, `organism`.
- **Definition:** `type`, `factor`, `numerator`, `denominator`, `n_numerator`, `n_denominator`, `strata`, `adjusters`, and the GSMs in each arm.
- **Annotation:** `focal_entity`, `entity_class`, `action` (knockout, treatment, disease, and so on), a description of each arm, and context fields (tissue, cell, model, treatment, dose, time). These were written by the model that generated the design.
- **Results summary:** genes tested, and genes up and down at adjusted p below 0.05.
- **Accuracy flags:** `label_check`, `target_gene_check`, `sex_check`, `hand_review`, each `pass`, `fail`, or `not_applicable`.
- **Versions:** executor and design.

`stats/` has, per contrast and gene: `ensembl_gene`, `archs4_gene_symbol`, `base_mean`, `fold_change`, `log2_fold_change`, `standard_error`, `shrunken_fold_change`, `shrunken_log2_fold_change`, `shrunken_lfc_posterior_sd`, `statistic`, `p_value`, and `adjusted_p_value`.

Check the directory against this description first. Where the run settled on something different, follow the files and `manifest.json`, and say so in your report.

Other inputs:

| Item | Location |
|---|---|
| Error rate and failure patterns | The accuracy report in `reports/` |
| Reference server | `github.com/gexijin/geofind`, the group's geodb service. Clone it and read its `CLAUDE.md`, `server.py`, and `docs/DEPLOY.md` before designing anything |
| Study labels | geodb's curated labels per GSE (conditions, materials, organism), in geofind's `data/annotations.csv`. Ask the user for the file if it is not in the clone |
| Design tool | geodb's `get_design(gse)` returns the same contrast IDs, factors, and arms. Keep field names the same as its response where they overlap |

## What to build

Put the server in `server/` in this repository, unless the user asks for a separate one. Tools, each with a matching HTTP route:

| Tool | Returns |
|---|---|
| `search_contrasts(query, filters)` | Contrasts matching a topic, with ID, GSE, organism, the two arms in words, arm sizes, number of significant genes, and accuracy flags. Filters: organism, tissue, action, focal entity, minimum arm size |
| `get_contrast(contrast_id, top)` | The contrast's definition, flags, top up and down genes, and a link to the full table |
| `gene_across_contrasts(gene, filters)` | The gene's effect size, standard error, and adjusted p-value in every matching contrast, most significant first, with a summary of how often it goes up and down |
| `signature_search(up_genes, down_genes, filters)` | Contrasts whose results best match a given signature, with the score used |

- Search contrasts over the annotation text and the study labels. Start with full-text search and structured filters, as geofind's local index does. Do not add a model call per query.
- Results link to geodb by GSE, so an agent can move between the two servers.
- `stats/` is laid out by contrast. One gene across all contrasts is about 114,000 rows spread over every contrast, so build a second copy or index ordered by gene for that read. Derive it from `stats/`; never change `stats/` itself.

## Conventions

- **Layout:** follow geofind. Python, FastAPI, the `mcp` package (`mcp>=2,<3`) with a stateless streamable-HTTP endpoint at `/mcp`, an HTTP route for every tool, per-address limits, Docker Compose with Caddy, and one `tests.py`.
- **Identifiers:** Ensembl gene IDs in and out, with the symbol alongside; accept a symbol as input and say which gene it resolved to. GEO accessions as `GSE…` and `GSM…`. Contrast IDs exactly as stored.
- **Responses:** compact JSON. Return small answers inline and anything large as a link to a gzip CSV. Every response names its source and carries the executor version, the design version, and the measured error rate.
- **Tool descriptions:** write them for an agent that has never seen the server. Say what the tool returns, the units, the limits, and what to call next.
- **Errors:** a clear message that says what was wrong and what would work. Never return an empty result for an unknown ID.
- **Logging:** record every tool call with its arguments, duration, and outcome, without storing caller identity beyond what the limits need.
- **Tests:** must run without network access or model calls.

## Rules

- Treat the results directory as read-only.
- Make no paid model calls.
- Do not deploy to the live server or push to a remote without the user's go-ahead.
- Flags derived from the perturbation label sets may be shown as pass or fail, but never expose those sets' labels. They are for internal use until their authors confirm terms.
- Report what you verified and what you did not.

## Steps

1. Load `contrasts.parquet` and inspect the annotation fields: how complete they are and how consistent the vocabulary is. Report this, because it bounds how well search can work.
2. Choose the storage layout and measure the two main reads: one gene across all contrasts, and all genes for one contrast.
3. Build `get_contrast` and `gene_across_contrasts`, then `search_contrasts`, then `signature_search`.
4. Write tests against a fixture of about 50 contrasts.
5. Try the server through an MCP client on real questions from the group's meta-analysis work.

## Done when

- One gene across all contrasts returns in about a second, and a single contrast's summary faster.
- Numbers returned match `stats/` exactly for 20 randomly chosen gene and contrast pairs.
- Known results come back: for a knockout contrast, the target gene is among the top down genes; a hypoxia query finds hypoxia contrasts in which known hypoxia-response genes go up.
- Every response states the measured error rate and the flags for each contrast returned.
- Tests pass without network access.

## Watch for

- **Direction.** Always state which arm is the numerator, in words: "knockout relative to wild type". A sign without that is how errors spread.
- **Do not present results as verified.** Designs were generated by a model. Show the accuracy flags, and let callers filter on them.
- **Low-quality contrasts.** Let callers filter by arm size and flags. Default to hiding contrasts that failed an expression check, and say that you did.
- **Counting studies.** One study can contribute many contrasts. When summarizing how often a gene changes, report both the number of contrasts and the number of studies.
- **Shrunken and unshrunken effects** answer different questions. Return both, and label them.
- **Coverage.** RNA-seq only, human and mouse, for series in the July 2026 GEOmetadb snapshot. Say so in the tool descriptions.
- **This is not yet a meta-analysis.** Do not pool effects across contrasts in this release.

## Out of scope

Pooled effect sizes, grouping contrasts by question, array results, running DE on demand, and deployment.
