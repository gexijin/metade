# Notes

Cost model, audit results, and the ranked follow-up backlog, plus scratch on future
directions. Load-bearing rules are NOT here — see "Design invariants" in `CLAUDE.md`.

## Harmonization of annotation values to controlled vocabulary (future)

Stage 1 *extracts* typed free text (`conditions[].term`,
`biological_materials[].term`, `focal_entities[].term`, and
`perturbations[].term`); it does not *normalize* it. Thus `TNF-alpha`, `TNF-α`,
and `tumor necrosis factor alpha` remain distinct raw strings. Harmonization maps
them onto stable ontology IDs for hierarchical search and grouping without
discarding what GEO actually said.

**Remaining field targets, in order:**

1. `biological_materials[].term` — route anatomy, cell types, cell lines, and other
   material classes to their appropriate ontologies.
2. `focal_entities[].term` and `perturbations[].term` — keep field semantics separate
   while sharing gene, pathogen, chemical, and other entity resolvers.
3. Non-disease `conditions[].term` — route independently by condition type, organism,
   and the 1a/1b vocabulary.
4. `biological_topics[]` and `data_modalities[].method` — lower-priority discovery or
   alias normalization. Do not independently harmonize `comparison_dimensions[].levels`;
   reuse mapped entities or the Stage-3 contrast manifest instead.

Detailed biological-material execution plan: `docs/MATERIAL_HARMONIZATION_PLAN.md`.

**A separate second pass, not inside Stage 1.** Extraction is per-study and
context-dependent; ontology mapping operates on the distinct TYPED vocabulary.
The mapping key is at least `(field, subtype, raw_term)` and adds organism when
gene/protein identity requires it — the same string in a condition and a
perturbation is not globally interchangeable. Coupling extraction and mapping
means every vocabulary fix costs a full re-annotation instead of one mapping row.

**Harmonize the distinct typed vocabulary, not the records.** Cost scales with
distinct `(field, subtype, raw_term[, organism])` values, not annotation rows.
Keep `exact`, `broad`, `composite`, `ambiguous`, and `none` as explicit outcomes;
strict joins use exact mappings, while broad mappings are discovery-only. The
"spend on the head, skip the tail" assumption does NOT hold everywhere — measure
before assuming a head exists.

**Vocabulary:** use EFO as the retrieval/integration layer, but retain native
domain identifiers: MONDO for disease, UBERON for anatomy, CL for cell type,
Cellosaurus for cell lines, ChEBI for compounds, HGNC/MGI/RGD or NCBI Gene for
genes, Protein Ontology/UniProt for proteins, and NCBI Taxonomy for pathogens.
MeSH is secondary where a cross-reference exists; it is coarse for samples but
joins to PubMed.

**Method — retrieve then choose, never recall.** Do NOT paste the dictionary into the
prompt: asked to recall from tens of thousands of terms, the model emits plausible,
well-formed, NONEXISTENT IDs (`UBERON:0002107` vs `UBERON:0002170` both look fine).

1. Embed ontology labels + synonyms once (local).
2. Retrieve ~20 nearest candidates per distinct string.
3. LLM picks one, or returns `none` — abstention is first-class, per invariant 1.
4. **Validate every returned ID against the ontology file; reject non-existent IDs.**

**Storage:** keep the raw string beside every mapping, validate IDs against a
frozen ontology release, and version the mapping table independently of
`LABEL_SCHEMA_VER` so the vocabulary can improve without re-labelling records.

**Measured on the live human v6 partial sweep (20,876 rows, 2026-07-20):** disease
conditions had 17,366 mentions and 3,516 distinct terms; the top 100 terms covered
51.4% of mentions. Disease conditions are therefore the first mapping pilot.

## Harmonizing CONTRASTS (structured input implemented — ontology pass future)

The pooling unit is a fold change from a (study, contrast) pair, so the thing that must be
harmonized is the contrast, not the sample. Per-sample ontology tags would serve cohort
assembly (ARCHS4/recount3's job); they do not help our Stage-1 grouping, which is
within-study and already internally consistent. Profiled below on the 400-GSE run
(895 contrasts, 289 studies) — numbers are measured, 2026-07-20.

**The old instruction to harmonize `annotation.contrasts_json` is retired:** Stage
1 no longer stores a design. `de_result` alone is insufficient because it has no
full biological contract. Stage 2 keeps the validated declarative DSL as the compact
authority; Stage 3 deterministically materializes `de_contrast` from it before execution:
factor, exact raw maps, numerator/denominator, strata, adjusters, included GSMs, context,
normalized entity/action, estimand, and verbatim evidence. Harmonize that execution
manifest; do not parse display labels.

**The two sides of a contrast need different machinery.**
- *Denominator = vocabulary problem, mostly deterministic.* 218 distinct over 895 rows, and
  the variance is casing/hyphens: `wildtype` 6 surface variants / 93 rows, `control` 3 / 70,
  `wt` 53, `dmso` 16. `squash()` already collapses most of this — no LLM needed.
- *Numerator = entity extraction, NOT lookup.* **502 distinct over 895 rows (56% unique)** —
  `Lyz2cre:HIF1aFl/Fl`, `Gadd45 TKO`, `K36M`, `x15695`. There is no head to harvest. Extract
  the entity (gene symbol, compound) and direction (KO/KI/OE/mutant), then normalize *that*.

**Two schema irregularities to handle.**
- When rule 5c splits a fused treatment string, the perturbation identity moves into the
  `factor` column: `factor=lapatinib`, `numerator=lapatinib`, `denominator=none`. The 128
  `denominator='none'` rows are invariant 3 working correctly (`none` names the vehicle arm),
  not missing data — but the entity is not always in the numerator.
- Level strings fuse agent with duration (`"LPS for 2hrs"`). Decomposition is part of the
  job, not a downstream cleanup.

**Route by factor type** — the factor determines the normalizer, and several need no LLM:

| factor | n | normalizer | LLM? |
|---|---|---|---|
| genotype | 150 | gene symbol → HGNC/MGI + direction (KO/KI/OE/mutant) | partly |
| treatment | 94 | compound → ChEBI + dose | yes |
| time | 49 | parse to hours (`24 hours` == `day 1`); ZT is circadian, keep separate | no |
| cell_type / tissue | 27 | CL / UBERON | yes |
| disease_state | 10 | MONDO | yes |

**Output:** one `contrast_key` per contrast — `(perturbation_entity, perturbation_direction,
organism, context_tissue, context_disease, stratum_entities[], time_hours, dose)` — with
every raw string retained beside it.

**This is empirically testable, which is why it beats sample harmonization.** Contrasts
grouped as "the same" should show CORRELATED fold changes; random pairs should not. Run the
correlation against the per-gene stats in `results/llm_deseq2/`; a grouping that does not
lift correlation over a random-pair baseline is wrong. Given how much of this project's
history is silent wrongness no output would reveal, a curation step that self-validates is
worth a lot. Caveat: at 895 contrasts most groups will be too small to power this — a
defensible validation needs a much larger run first.

**Polarity is NOT a problem — checked, do not re-litigate.** The worry was that inverted
contrasts would cancel when pooled. Only 3/895 rows have a control-looking numerator, and 2
are legitimate (`wild type` vs `empty vector` is a rescue construct, where WT protein IS the
treatment). The numerator-over-denominator convention is holding; the GSE161514 re-fit under
"Verification status" confirms the sign independently.

## Other corpora worth the same treatment (brainstorm)

- **SRA BioSample attributes** — ~35M samples, free-text attributes, no pipeline consuming
  them. Bulk XML on NCBI FTP; also in BigQuery. MetaSRA attempted this rule-based years ago.
- **PMC OA methods provenance** — extract aligner/version, genome build, DE tool and
  thresholds from Methods sections only. Nobody has this DB, and it tells us what the
  field's de facto pipeline is. Benign failure mode (missing field, not wrong number).
- **PMC supplementary tables** — DEG lists and screen results no database indexes. High
  value, heterogeneous parsing, week-scale not day-scale.
- **Annotation reproducibility** — annotate a held-out set 5x at temperature > 0 and publish
  the disagreement. Quantifies the MECHANISM vs JUDGEMENT split under "Reading the numbers"
  below, and defends the resource against the obvious reviewer question.

## Models & cost

Stage-1 and Stage-2 run on `gpt-5.6-sol` (`ANNOT_MODEL`, `LLM_MODEL`); `chat_azure()`
defaults to `gpt-5.6-luna`. Both are Azure DEPLOYMENT names — hyphens, not dots.

Measured on the 400-GSE run, per study: **annotate 7.7k in / 1.0k out; deseq2 3.4k in /
0.8k out**. Annotation is 68% of token spend (3.0M vs 1.4M) and runs on ~400 studies to
serve 292 — a quarter of the expensive stage is discarded.

Projecting the 280k label sweep at that shape: **~$19,300** on `gpt-5.6-sol`, **~$10,600**
with 90% prompt cached, **~$3,900** on `gpt-5.6-luna`. That 5x spread is why labelling must
not carry design reasoning — shrinking the prompt and dropping to the cheap tier is worth
roughly $15k, and is only possible if nothing downstream depends on labelling output.

`run_all.sh` exports `GEOMINE_RUN_ID` and per-stage `GEOMINE_STAGE`, so `R/llm_cost.R` can
total one invocation (`--run <id>`, `--last`) or everything. Re-export the same
`GEOMINE_RUN_ID` when resuming a partial run to keep its accounting on one line. Logging is
append-only because annotation forks under `mclapply` — a forked worker cannot return an
in-memory counter to the parent.

## Verification status (audit 2026-07-20, 400-GSE run)

All 291 stored scripts were replayed against real metadata with the harness stubbed, so
sample assignment and contrast emission were checked without refitting.

**The statistics are sound.** GSE161514 re-fit independently from raw metadata reproduces
the stored result exactly — 25726 genes, 135 DEGs, 85 up / 50 down, top gene
`ENSMUSG00000055409` padj 1.29e-07 — with the correct sign (log2FC +3.89, knockout 327 vs
control 22 normalised counts, i.e. numerator over denominator). Every defect found is
upstream, in sample assignment or contrast emission.

## Stage 2b microarray codegen sweep (production, 2026-07-22)

Run `prod-stage2b-20260722` over all **14,630** organism-specific microarray analysis
units (14,396 GSEs, six supported Affymetrix arrays). Store `data/geomine_stage2b.sqlite`,
isolated from the Stage-2a store. Reached **99.86% terminal coverage** (14,606 units);
20 residual (15 `validation_failed`, 5 transient `request_failed`) left after diminishing
returns. Residual convergence across 5 launcher passes + 2 residual passes:
1,479 → 722 → 441 → 154 → 85 → 37 → 20. Bumping `AZURE_MAX_TRIES` 1→3 on the residual
collapsed transient HTTP failures ~51→5, so the hard tail is genuinely ~15 units.

Per-unit final disposition (`de_script`, latest verdict):

| verdict | 2b units | share |
|---|---|---|
| validated | 5,710 | 39.0% |
| abstained | 7,381 | 50.4% |
| superseries_skipped | 1,519 | 10.4% |
| validation_failed | 15 | — |
| request_failed | 5 | — |

**The 50% abstention is expected and correct, not a codegen weakness.** Excluding
SuperSeries (not analysis candidates), the abstain rate over analyzable units is **56.3%
in 2b vs 25.0% in 2a** (RNA-seq: 47,035 validated / 15,854 abstained) — ~2.25x higher. It
is not sample size: validated units average ~18 samples in both populations. Abstention is
invariant #1 in action (ambiguity refused, never guessed).

The gap localizes to ONE reason category. Reason-text classification of the abstain
`error` field:

| reason | 2b share | 2a share |
|---|---|---|
| no biological replication (n=1/group) | 31% | 28% |
| **experimental unit unmappable** (paired / repeated-measures) | **29%** | **2%** |
| numeric/dose regression unsupported | 6% | 3% |
| ambiguous/conflicting metadata | 3% | 7.5% |
| other | 23% | 55% |

**`unit_identity_unmappable` is the driver: 29% of 2b abstains vs 2% of 2a.** Microarray is
the older, more clinical corpus (GPL570/GPL96 era ~2006–2015), dominated by paired human
cohort designs — pre/post-treatment, tumor/adjacent-normal, longitudinal same-subject. A
correct limma fit for those needs the subject identifier (`duplicateCorrelation` or
within-subject contrasts), and the 2b path gates on it ("partial pairing is rejected instead
of guessed"; test `test_stage2b.R`). When the GSM metadata does not expose a subject ID,
treating the correlated arrays as independent would inflate significance — the silent-garbage
outcome the invariants forbid — so it abstains. Representative reasons: "repeated measurements
from the same eight patients, but patient identity cannot be mapped confidently"; "pooled
sample group rather than an independently obtained biological unit." RNA-seq (ARCHS4) skews
newer and toward cell-line / animal-model perturbation designs with cleanly independent
samples, so that gate rarely fires. Numeric/dose-response abstention is also ~5x more common
relative to population in 2b (dose and time-course arrays are common; the array path is
categorical-only).

**Potential lever (unverified):** some paired-but-unmappable units may be recoverable if the
subject ID lives in a `characteristics` field the brief is not surfacing. Pulling the
`unit_identity_unmappable` GSEs and checking whether a subject token exists in raw metadata
would quantify how much of the 2,167-unit bucket is genuinely unmappable vs a brief-coverage
gap. This is the largest single lever on the 2b validated count.

## NOT a bug: `comparison_dimensions` entries without `levels` (checked 2026-07-20)

**Do not "fix" this.** It has now been diagnosed as a defect once and the diagnosis was
wrong; this section exists so it is not re-diagnosed a third time.

On the first 277 rows of the 500-GSE 1a test set, 46 of 529 `comparison_dimensions`
entries (8.7%, across 13% of series) have no `levels` key. That looks like the model
dropping data, and 15 of the affected series carry `curation_status='complete'`, which
looks like it failing to notice. Both readings are wrong.

Section 7 of the prompt makes `levels` OPTIONAL and explicitly instructs omission when the
values are unclear, too many, the study is a broad atlas, or listing them would be
"misleadingly incomplete". The model is obeying that rule, and obeying it well:

- `age` splits 11 with / 13 without. The ones WITH levels are discrete groups
  (`["neonate","adult"]`, `["2 months","18 months"]`); the omissions are continuous
  patient ages. That is the intended discrimination, not a failure of it.
- `treatment` is 133 with / 7 without — 5% omission where enumeration IS appropriate.
- The levels-less `treatment` case inspected (GSE122632) has a brief describing "genetic or
  pharmacological perturbation" without naming the arms — the "unclear" case exactly.

`curation_status='complete'` is therefore correct too: a legitimate omission is not an
ambiguity. And `{"type":"dose"}` is not contentless — it still answers "find studies with a
dose dimension", just not by value. That is graceful degradation of a SEARCH INDEX.

Both available "fixes" are worse than the behaviour. Requiring >=2 levels would either push
the model to enumerate continuous ages or refuse ~13% of otherwise-good rows for following
instructions — and refusing rows that obeyed the prompt inverts invariant 1, which refuses
AMBIGUITY, not compliance.

The one real residual gap, deliberately left open: the omission REASON is unrecoverable, so
`{"type":"age"}`-because-continuous cannot be told from `{"type":"treatment"}`-because-the-
metadata-was-thin. An optional `levels_omitted` enum (continuous|too_many|unclear|
atlas_scope) would close it and would additionally measure metadata thinness across GEO.
Rejected for now: it costs a prompt rule, a schema bump and a re-label, for a distinction no
current consumer makes. Revisit if the meta-analysis needs to weight by metadata quality.

## Known follow-ups

Ranked: corrupts results > loses coverage > cosmetic.

- **Stage 2 is pinned to the 2026-07-19 GEOmetadb while Stage 1 has moved on (2026-09-19).**
  Every Stage-2 provenance check keys on `geometadb_snapshot()` of the default file, so the
  6,179 series the September snapshot added have labels but can never be enumerated by
  2a/2b until (a) the default file is replaced AND (b) Stage 2 learns that an additive
  snapshot does not invalidate stored codegen (a brief_hash-based or registered-lineage
  rule, mirroring `stage1_update_worklist()`). The ARCHS4 h5 files would need refreshing
  too. Until then `data/for_raghavi/GEOmetadb.sqlite.gz` is also the old database.

- **Label-mode brief has no per-value text cap (4 series permanently unlabelable).**
  GSE97474/97476/97810/97948 carry up to ~56k characters of characteristics per sample and
  the "varies across samples" block enumerates every distinct value, so the 500-row sample
  cap does nothing. Add a per-value cap and a distinct-value cap in `build_brief()`; only
  briefs over the caps change hash. Then drop them from `config/stage1_known_unlabelable.txt`.

- **Azure Sol quota is now 1.2M TPM / 1.2k RPM with real 429s (measured 2026-09-19).** The
  July contract (180 workers, 10M TPM) fails ~20% of calls. `chat_azure.R` caps Retry-After
  at 8s, so a 429 storm exhausts its 3 tries in seconds and the unit goes to the retry list
  rather than waiting; that is cheap (no tokens billed) but wastes a pass. Either size the
  pool from `limit_tokens` (24 workers ran clean) or let the client-side admission control
  read the header at startup and pick the worker count itself.

- **1b summaries drift from the "by comparing X against Y" form.** One of three random new
  series (GSE328673, cavefish vs surface fish) said "by profiling" despite an explicit
  two-population comparison. Single observation; check the rate over the 710 new 1b rows
  before touching the prompt (invariant 9).

- **The 1a/1b population boundary is `LIKE`-vs-exact ambiguous (found 2026-07-20).**
  CLAUDE.md's 227,005 for variant 1a is an EXACT organism match. Matching with `LIKE` gives
  227,582 — 577 series whose only h/m/r evidence is a mixed string such as
  `Homo sapiens; Mus musculus` (xenografts, co-culture). By the documented arithmetic those
  577 fall into 1b and would receive the plant/microbe condition vocabulary, which cannot
  describe them. `select_label_gses.R --pop hmr` uses exact match so the partition stays
  checkable, but the boundary itself is probably wrong. Decide before 1b is written — that
  is when the wrong vocabulary would actually be applied.

- **Generated pattern matching can silently mis-assign samples — but the class is RARE
  (audited 2026-07-20).** The model invents a substring and nothing checks the result.
  GSE199089: `grepl("with glutamine", title)` never matches the arm titled "H1299 with
  glucose *and* glutamine", so it fell through to the reference level — **wrong fold changes
  stored with `status='ok'`**, not a dropped contrast.
  The earlier "26 risky studies" figure has now been checked. 68 of 291 scripts initialise a
  factor to a REAL level rather than the `"NA"` sentinel — the actual mechanism, since a miss
  becomes baseline instead of being dropped. Testing every assignment line against the exact
  field its pattern matched yields 9 candidates in 4 studies, of which **8 are false
  positives of substring containment** ("H1299 *no* glucose" contains `glucose`; `Ybx3
  heterozygote` is genuinely wildtype for Ybx2; "GDNF *replaced by* Lovastatin" has no GDNF).
  **GSE199089 remains the only confirmed case**; the other 25 are clean. Caveat: this detects
  a pattern missing a sample whose field literally contains the level name. A miss via
  synonym or abbreviation would not be caught — the detectable signature is rare, which is
  not proof of absence.
  Fix, in leverage order, and **more urgent now that Stage 2 stores code to run later, since
  static checks are the only guard**: (a) stop the model writing regexes — have it emit an
  enumerated value→level map over the distinct values the brief lists, erroring on any
  unmapped value, so a miss is impossible rather than silent; (b) as a net, group samples by
  full factor combination and assert each cell holds ONE distinct source string.

- **Historical free-form runner: contrast accounting was lossy in both directions.**
  Re-measured 2026-07-20 by replay: **906 planned, 895 stored.**
  - **11 planned contrasts never attempted**, 7 studies (GSE111079, GSE156601, GSE185819,
    GSE199089 ×2 each; GSE101730, GSE176385, GSE182959 ×1).
  - **21 attempted but never stored**, 7 studies. Replay recovers the per-group n that
    explains each: GSE101730 and GSE176385 had `n_num=0` (unreachable level — the aliasing
    bug below), while GSE111079 (3v4), GSE156601 (2v3) and GSE185819 (3v3) were estimable
    and dropped anyway. GSE45982 and GSE73653 failed as whole studies.

  Supersedes the earlier "26 of 921 never ran", which came from a different count and could
  not be reproduced; treat 906/895 as current. Reasons remain unrecoverable from the store:
  `[skip]` and `dropped constant design term` go to the generated script's stdout and are
  never persisted, and `de_result` had zero non-ok rows. The declarative executor now writes
  one `de_result` outcome per planned `contrast_id`, captures attempt stdout/stderr, and
  refuses study status `ok` unless every planned contrast is `ok`.

- **Silent sample dropping — 88 samples, 6 studies (2.3% of 3,759).** `build_dds` drops
  samples that are NA in a design factor and logs only to stdout, so a study can lose most
  of its samples with `status='ok'`. Concentrated, not systemic:

  | GSE | avail | dropped | |
  |---|---|---|---|
  | GSE185819 | 6 | 6 | 100% — factor entirely NA, both planned contrasts vanished |
  | GSE45982 | 41 | 33 | 80% |
  | GSE135408 | 39 | 31 | 79% — `"GBM edge/core tissue"` matched neither `"tumor tissue"` nor `"non-neoplastic cortical tissue"` |
  | GSE173667 | 31 | 10 | 32% |
  | GSE111178 | 33 | 6 | 18% (excluded by the stratum anyway; its 2 contrasts are clean) |
  | GSE212990 | 26 | 2 | 8% |

  Coverage loss, not corrupted numbers — dropped samples never enter a contrast. Same fix:
  persist the harness messages.

- **23% of stored contrasts rest on a 2-sample group** (was recorded as 12%). Re-measured by
  replay: **206 of 895 contrasts, 63 studies, carrying 732,273 of 3,245,748 DEGs (23%)**. The
  old 12% counted only 2-vs-2 (`n_samples=4`); a 2-vs-6 has `n_samples=8` and hid in that
  framing. Zero contrasts rest on n=1, so the `MIN_REP` floor works — it is just set low.
  DESeq2's dispersion estimate is unreliable at n=2 and the reported FDR correspondingly
  optimistic. Checked and NOT confirmed: low n does not inflate the DE rate (mean 13.4% at
  n≤4 vs 17.1% at n>12), so this is a power caveat, not corruption — but a meta-analysis
  should weight or flag these rather than pool them naively. `de_result` stores only total
  `n_samples`; **carrying per-group n would make this queryable** instead of needing a
  replay, and raising `MIN_REP` to 3 would drop them.

- **Stage 2a v1 can mistake dependent GSMs for biological replication (identified during
  the Stage-2b unit audit, 2026-07-22).** The frozen RNA-seq design currently applies its
  replication floor to GSM samples. Multiple GSMs can instead be technical libraries,
  repeated tissues or time points from one subject/animal, or cultures from the same
  experimental unit. Treating those rows as independent can admit a contrast with fewer
  than two real units and underestimate uncertainty even when the factor assignment itself
  is correct. This is the same design problem fixed in Stage 2b; it is independent of the
  choice of DESeq2 versus limma.

  Do not change the running Stage-2a production sweep. After it finishes, port the
  modality-independent experimental-unit declaration under a new `DESIGN_SRC`: count
  distinct units per arm, sum raw counts for genuine technical libraries sharing a unit
  and complete design cell (never average counts), and use a subject fixed effect for clean
  paired designs. More complex repeated-measure structures need a count-model-appropriate
  method or an abstention; limma `duplicateCorrelation` must not be copied into DESeq2.
  Version the changed execution semantics separately with `EXECUTION_SRC` and rerun a
  measured rollout before replacing the frozen v1 results.

- **Stage-2a production audit fixes for the next design/execution versions (2026-07-22).**
  Two non-overlapping manual audits covered 62 validated units: 12 ordinary units followed
  by 50 units including ten with 101–499 samples. Eight designs required correction
  (2/12 and 6/50), and one additional scientifically sound 308-sample design did not finish
  its first DESeq2 fit after 2,051 seconds. The live frozen sweep remains untouched. Full
  evidence and counterfactual fits are in `results/stage2a_quality_audit_20260722.md` and
  `results/stage2a_quality_audit2_20260722.md`. Before a future sweep or new snapshot:

  1. **Refuse continuous covariates disguised as categorical factors.** GSE137143 mapped
     numeric age to 38 levels, producing 39–40-column models and materially different
     results from numeric-age fits. Add a deterministic numeric-looking/high-cardinality
     rejection. Either introduce an evidence-grounded numeric-covariate constructor under
     a new `DESIGN_SRC`, or abstain; never silently omit the covariate or encode it as
     dozens of categories.
  2. **Enforce the stratify-versus-adjust replication rule mechanically.** GSE114981,
     GSE119855, GSE75210, and GSE206130 pooled effects over replicated subtype, tissue,
     genotype, treatment/time, or cell-line cells and showed large sign disagreement with
     within-cell fits. A biological factor that retains at least two independent units in
     both arms of every required cell must be stratified unless the study supplies explicit
     evidence for a common pooled estimand. Refuse an output that exceeds the contrast cap
     rather than converting it silently to an additive common effect.
  3. **Handle explicit QC failures and exclusions as provenance, not covariates.**
     GSE236077 included six libraries marked `fail STAR` and modeled QC as an adjuster.
     Add an exact, auditable sample-exclusion declaration tied to raw metadata, or abstain
     when failed samples cannot be separated confidently. Exclusions change frozen
     membership and canonical design provenance and therefore belong in a new design
     version. Technical duplicates and longitudinal subjects are covered by the preceding
     experimental-unit item; GSE112304 and GSE235921 are regression fixtures for it.
  4. **Persist contrast coverage.** Record the union of included samples, its fraction of
     the analysis unit, replicated design cells available versus tested, and biological
     factors with no emitted contrast. Narrow comparisons may remain valid, but results
     such as GSE214600's 10/403 samples must not appear to summarize the whole series.
  5. **Schedule Stage 3 by fit geometry.** Preflight and store the number of distinct fits,
     samples per fit, model-matrix columns, and contrast count. Accession sample count is a
     poor runtime predictor: audited 403-sample units took 13 seconds and 43 minutes because
     their effective fits were 10×2 and about 133×40. Route wide fits to conservative,
     memory-aware workers and benchmark a high-complexity path before changing statistics.
  6. **Add a real per-study execution deadline and interrupt-safe lifecycle closure.** An
     external interruption can currently leave `de_execution_attempt.status='in_progress'`.
     A timeout must close the attempt, write an outcome for every planned contrast, and
     materialize `de_study` as failed or partial. Scheduling-only changes do not require a
     new `EXECUTION_SRC`; changes to fitting, shrinkage, or result semantics do.
  7. **Harden downstream result consumption.** Preserve exact-zero DESeq2 FDR values in raw
     output but floor them only when computing `-log10(FDR)`. Use `ashr`-shrunken LFC for
     ranking/display while retaining raw Wald LFC/SE/p/FDR for inference and meta-analysis.
     Flag sparse or low-information extreme effects rather than applying a universal LFC
     cap; the separately planned `deseq2_ashr_v2` support fields address this.
  8. **Pin the mechanisms with hermetic fixtures.** Cover continuous age (GSE137143),
     replicated-factor pooling (GSE114981/GSE119855/GSE75210/GSE206130), failed QC
     (GSE236077), duplicate libraries (GSE112304), longitudinal blocking (GSE235921),
     incomplete coverage (GSE214600), and wide-fit timeout closure (GSE184383). Prompt or
     canonical-design changes bump `DESIGN_SRC`; executor semantic changes bump
     `EXECUTION_SRC`. Do not relabel or rewrite the current production rows in place.

- **Stage 3 low-information effect flag (planned for `deseq2_ashr_v2`, measured
  2026-07-21).** `deseq2_ashr_v1` now retains the raw DESeq2 LFC/SE/Wald p/FDR and adds
  `ashr`-shrunken LFC, posterior SD, and `base_mean`. Shrinkage moderates noisy estimates;
  it does not cap a likelihood-supported on/off effect. Across the final 10-study test
  (37 contrasts), 275 genes had raw `|LFC|>20` and 166 remained above 20 after shrinkage;
  significant members fell from 91 to 63. In GSE237033's metastasis contrast, 44 of 50
  significant shrunken effects above 20 had `base_mean<10`, while the recurrence
  contrast retained 8 such effects with `base_mean>=12.9`. A universal LFC cap would
  therefore erase both weakly supported artifacts and plausible high-abundance on/off
  biology.

  Fix this in Stage 3 without touching or re-paying Stage 2 codegen. For each gene, carry
  numerator/denominator normalized-count means and the number of samples per arm with
  normalized count >=5; for interactions, calculate support across all four cells. Add an
  `effect_quality` flag rather than deleting rows. A provisional low-information rule is
  `base_mean<10` or fewer than two supported samples in any required arm/cell, but calibrate
  it on a larger run before freezing the threshold. Do not select studies or effects by
  p-value/FDR before pooling. Keep raw LFC+SE available for inverse-variance meta-analysis
  and use shrunken LFC for ranking/display and sensitivity analyses. Because this changes
  result semantics only, bump `EXECUTION_SRC` to `deseq2_ashr_v2`; stored declarative
  designs remain current.

- **Implemented: Stage 2b designs; Stage 3b normalizes.** Microarray codegen remains metadata-only and
  decides sample groups, factors, adjusters/strata, and main or interaction contrasts over
  all 14,630 platform-specific units. Stage 3b inspects the frozen matrix before limma:
  RMA/log2-like values pass through, while uniformly raw/highly-skewed values receive
  `log2(c + max(x, 0))` with `c=max(1, unit-wide floored q10)` followed by quantile
  normalization. Centered, mixed, sparse, or ambiguous matrices record
  `unsupported_scale`. The detected scale, method, per-sample diagnostics, offset/floor,
  and probe counts are stored under `NORMALIZATION_SRC=affymetrix_value_scale_v1`;
  `EXECUTION_SRC=limma_ashr_v3` retains raw limma LFC/SE/p/FDR and adds `ashr`-shrunken
  LFC plus posterior SD. Changing either execution source invalidates only execution
  artifacts, not paid Stage-2b designs. This shifted-log path is not labelled RMA because
  the local matrices do not contain CEL-level probe intensities.

- **Resolved: SuperSeries are labelled in Stage 1 and skipped independently in Stage 2.**
  The old `annotate_one()` skipped a SuperSeries pre-LLM because under a full sweep each
  subseries is annotated on its own, so analysing the super too would double-count GSMs.
  That premise was
  false for a SAMPLED set: **55 studies (14%, 1,862 samples) were skipped and ZERO of the 147
  distinct subseries behind them are in the list** — `select_gses.R` samples ARCHS4 series
  independently, so drawing a super does not draw its children. Confirmed by shared-GSM
  lookup: GSE113673 → GSE113901/2/3, GSE124659 → GSE124657/8, GSE159879 →
  GSE159819/GSE159878, none listed. Stage 1 now includes these records, labels their umbrella
  scope, and stores deterministic `series_type='superseries'`. Stage 2 detects SuperSeries
  from its own brief and persists terminal `superseries_skipped` before counts or an LLM
  call; it does not read Stage 1. A sampled Stage-2 benchmark should still expand a selected
  SuperSeries into its SubSeries if it needs to preserve a fixed number of analysed studies.

- **An aliased technical factor can hide at `role=ignore`.** GSE173667's `platform_source` is
  perfectly aliased with `cell_type` (GPL18573 = macrophages, GPL18460 = the CD-sorted
  samples) and is marked `ignore`, so cross-cell-type contrasts confound platform with
  biology and nothing records it. An aliased factor genuinely cannot be ADJUSTED for — the
  bug is that `ignore` discards it silently instead of forcing a `caveats` entry or
  abstention. The opposite case is legitimate and must not break: GSE192790's ignored
  `treatment` restates the primary `cell_type`, so dropping it is correct. Encode *technical
  variable aliased with the primary* (confound — surface it) vs *redundant restatement*.

- **Aliased factors split as if crossed.** Rule 5c splits a fused treatment string into one
  factor per agent without checking the results are CROSSED. When agents are only ever
  co-administered the split invents cells that do not exist: GSE213481 and GSE149520 each
  emit a contrast selecting ZERO samples. (GSE199089 does NOT belong here — its two unrun
  contrasts are estimable at n=3 vs n=3 and were simply never emitted.) The mechanical
  analysis already flags ALIASED pairs; the split should consult it and emit ONE combination
  level. Costs coverage, not correctness. It moves between studies from run to run
  (GSE122979 self-resolved under v8), so it is a tendency, not a deterministic bug.

- **The converse of invariant 2 is not enforced.** A pooled-over factor should carry an
  adjuster role, but GSE223177 leaves `stimulus` role `primary` while pooling over it. One
  contrast; fold into the next prompt change rather than a re-annotation of its own.

- **Interaction contrasts are now narrowly evidence-gated.** Declarative Stage 2 supports
  replicated clean 2×2 difference-in-differences, but geometry alone cannot justify the
  biological claim. The LLM must record `high` confidence in both the fully crossed setup
  and an explicitly interaction-focused study question, cite verbatim evidence for both,
  and supply an evidence-linked rationale. Otherwise it emits ordinary primary-effect
  contrasts within modifier strata. Designs above 2×2 still abstain.

- **Continuous / regression designs (deferred).** `design_structure=continuous` exists for a
  numeric primary predictor (age, BMI, tumour purity, continuous dose), but the executor only
  runs level-vs-level contrasts, so these abstain. Adding regression (report the slope) would
  recover them.

- **`source.key` validation is implemented.** Exact source keys and every distinct raw
  value are resolved against the unit metadata before a design can become `validated`.

- **The old batch validator was not in the repo.** The audit above (replay every stored script
  with `build_dds`/`emit_contrast` stubbed, then check cell purity, baseline swallowing, NA
  drops, per-group n, and planned-vs-emitted labels) lives only in a session scratchpad. It
  covers the corpus in minutes because it never refits, and recovers the per-group n and drop
  reasons `de_result` discards. `audit_design.R` covers ONE study and checks neither
  replication nor isolation. Its load-bearing checks now run as the codegen gate in
  `stage2_common.R`; `test_stage2_split.R` hermetically exercises the historical failure
  mechanisms before any stored design can execute.

- **Reading the numbers.** MECHANISM checks (unresolved levels/references, constant factors,
  unreachable levels) are deterministic given a plan and readable from one run. JUDGEMENT
  checks are LLM samples and are NOT stable: `varying_factor_ignored` fires on nearly
  disjoint study sets between runs, `disease_in_theme` swings 10–14 with no related change.
  Separating a fix from sampling noise there needs repeated runs (invariant 9). The two
  families split cleanly along the label/design seam — separating the schemas would stop
  labelling noise polluting design validation.
