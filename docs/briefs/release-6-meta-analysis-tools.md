# Release 6: meta-analysis tools

All paths are relative to the root of this repository (`metade`). Read [CLAUDE.md](../../CLAUDE.md) for the layout, then this brief.

**Prerequisite:** the DE results server from [release 4](release-4-de-results-server.md) is running, and the user has named the first meta-analysis topic.

## Goal

Add tools to the DE results server that group contrasts asking the same biological question and pool their effects per gene. An agent should be able to ask "which genes change consistently in condition Y?" and get a pooled estimate with its uncertainty and the studies behind it.

## Why it matters

This is the goal the whole plan serves. Release 4 gives results one contrast at a time. A meta-analysis needs to know that a set of contrasts from different studies are comparable: the same condition against the same kind of control, in a comparable tissue, pointing the same way. Deciding that is the hard part, and it is why this release comes last.

## What you start with

| Item | Location |
|---|---|
| Executed contrasts and the contrast table | The DE run's results directory (`contrasts.parquet` and `stats/`), as served by the release 4 server in `server/` |
| Contrast annotations | In every design: focal entity, entity class, action, descriptions of both arms, and context (tissue, cell, model, treatment, dose, time), each with evidence quoted from the GEO record |
| Prior thinking | `docs/geomine/note.md`, section "Harmonizing CONTRASTS" |
| Harmonization pilot | Not in this repository. GEOmine has pilot code that maps disease terms to MONDO and normalizes materials, with two stores (`geomine_harmonization.sqlite`, `geomine_material_harmonization.sqlite`, about 0.7 GB each). If step 2 shows it is needed, ask the user for the `harmonization/` folder and put the stores in `data/` |
| Outside vocabulary | The Wren lab labels map human samples to MeSH and Cellosaurus IDs (MIT licensed) |
| The first topic | From the user. All work starts there |

## What to build

**1. A hand-checked test set for the first topic.**

- Find every contrast on the topic with `search_contrasts`.
- With the user, sort them: comparable and same direction, comparable but reversed, or not comparable, with the reason.
- This set is the test for everything else. Do not build the general method before it exists.

**2. Normalized contrast descriptions.**

- For each contrast, map both arms and the context to standard terms: a condition or perturbation, a tissue or cell type, and a control type.
- Start from the existing annotations and the harmonization pilots. Use ontology terms where the pilots already have them.
- Keep the original text beside every mapped term.
- If this needs model calls at scale, estimate the cost and get the user's go-ahead first.

**3. The tools.**

| Tool | Returns |
|---|---|
| `find_comparable_contrasts(question, filters)` | Contrasts judged to ask the question, grouped by study, each with its direction relative to the question and the reason it was included |
| `pooled_effect(genes, contrast_ids or question)` | Per gene: the pooled log2 fold change with confidence interval, a heterogeneity measure, the number of studies and contrasts, and the per-study effects |
| `consistent_genes(question, filters)` | Genes ranked by pooled effect and consistency across studies |

**Pooling method.** Use a random-effects model on the unshrunken log2 fold changes and their standard errors. Count one effect per study: when a study has several comparable contrasts, combine them within the study first. Report heterogeneity, and report how many studies agree in direction.

## Steps

1. Build the test set with the user.
2. Measure how well the existing annotations alone separate comparable from not comparable on the test set. Report this before adding anything.
3. Add normalization only where step 2 shows it is needed.
4. Build `pooled_effect` first, taking explicit contrast IDs, and check it against a standard meta-analysis package on the test set.
5. Build `find_comparable_contrasts`, score it against the test set, then build `consistent_genes` on top.
6. Run the group's first meta-analysis through the tools and compare with doing it by hand.

## Done when

- On the test set, `find_comparable_contrasts` is scored for precision and recall, and the numbers are reported.
- `pooled_effect` matches a standard meta-analysis package (such as `metafor`) on the same inputs.
- Reversed contrasts are flipped correctly. Check this on known cases.
- Every pooled result lists the studies and contrasts behind it, so it can be traced and recomputed.
- The group's first meta-analysis has been run through the tools, and the user has compared it with a manual one.

## Watch for

- **Direction errors compound.** One reversed contrast can cancel a real effect. Carry the accuracy flags from the DE run into the pooling, and by default leave out contrasts that failed an expression check.
- **Studies are the unit, not contrasts.** Several contrasts from one study share controls and are not independent.
- **Comparable is a judgment.** Show why each contrast was included, and let the caller remove any.
- **Batch and platform.** Pooling effect sizes within studies avoids the worst batch problems. Do not pool raw expression across studies.
- **Heterogeneity is a finding.** A gene with a strong pooled effect and high heterogeneity needs the per-study view. Always return it.
- **Arrays** are not in the results yet. Say that coverage is RNA-seq only.
- **Do not over-generalize from the first topic.** Report what was specific to it.

## Out of scope

Pathway-level meta-analysis, pooling across species, array results, and deployment.
