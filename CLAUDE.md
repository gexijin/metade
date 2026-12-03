# metade

Execute GEOmine's validated RNA-seq designs (22,000 human and 26,149 mouse units, about 114,000 contrasts) with DESeq2 on an HPC cluster, measure the design error rate, and produce per-gene results plus a contrast table for a DE results server and for meta-analysis.

The task is in `docs/briefs/de-run.md`. Read it, then `deg/CLAUDE.md` and `deg/REPORT.md`, before changing anything.

## Layout

```
R/                 design code and the DESeq2 executor, from GEOmine
deg/               one-unit harness: R/ (00 preflight, 01 export, 02 execute), run_unit.sh,
                   units/, case_studies/, the 20-unit REPORT.md
deg_validate/R/    independent audit of a stored unit, and the gene-filter comparison
hpc/               NEW  scheduler scripts, unit lists, outcome collection
accuracy/          NEW  the accuracy check
collect/           NEW  columnar conversion and the contrast table
reports/           NEW  pilot, accuracy, and full-run reports
docs/briefs/       the task brief, and the two releases that consume the output
docs/geomine/      GEOmine's CLAUDE.md, PIPELINE.md, note.md, and the gene-filter decision record
data/ results/ logs/   not tracked
```

## Where the code came from

`R/`, `deg/`, and `deg_validate/R/` were copied unchanged on 2026-12-02 from the GEOmine repository (commit `d06a221`; it has no git remote). `deg_validate/` is not tracked in GEOmine, so this is its only versioned copy.

GEOmine still owns design generation and the design format. If `R/stage2_common.R` or `R/geomine_common.R` changes there, replace the copies here; do not let the two drift. `R/execute_deseq2.R`, `deg/`, and everything new are developed here.

All paths in this file and in `docs/briefs/` are relative to the root of this repository. The files in `docs/geomine/` are GEOmine's own documents, kept as written: they describe the whole GEOmine repository, and they name files that are not here.

Not copied: the model client and design generation (`chat_azure.R`, `codegen_*.R`), Stage 1 labelling, the array executor (`execute_limma.R`), the harmonization pilot (`harmonization/`), and the tests that depend on them. Nothing here makes model calls.

## Running

Run everything from the repository root. The R files load each other by relative path.

```sh
Rscript deg/R/test_deg_common.R                 # no data needed
Rscript deg/R/00_check_env.R $(cat units.txt)   # once per machine
./deg/run_unit.sh <analysis_id>                 # export + execute one unit
```

Runtime: R 4.6 with DBI, RSQLite, rhdf5, DESeq2, edgeR, ashr, digest, filelock, jsonlite.

## Data

Nothing is in the repository. The code looks for these paths under the root:

| File | Default path | Override | Size |
|---|---|---|---|
| Design store | `data/geomine_stage2.sqlite` | `GEOMINE_STAGE2_DB` | 457 MB |
| GEOmetadb, July 2026 snapshot | `data/GEOmetadb/GEOmetadb.sqlite` | `GEOMINE_GEOMETADB` | 24.4 GB |
| ARCHS4 human counts | `data/external/ARCHS4/human_gene_v2.latest.h5` | none, fixed in `R/geomine_common.R` | 58.7 GB |
| ARCHS4 mouse counts | `data/external/ARCHS4/mouse_gene_v2.latest.h5` | none | 49.1 GB |

Put the files, or symlinks to them, at these paths. The design store must be a copy, never the original. Ask the user where the originals are.

## Things to fix first

- **Output location is fixed.** `DEG_ROOT` in `deg/R/deg_common.R` is `"deg"`, so each unit's store and CSVs land in `deg/<analysis_id>/`. A cluster run needs this on scratch storage. Make it configurable.
- **ARCHS4 paths are fixed.** Add an override, or rely on symlinks.
- **`deg_validate/R/unit_common.R` reads `GEOMINE_ROOT`** and builds its own data paths. Keep it consistent with whatever the two changes above settle on.
- **`02_run_pipeline.R` stops at the first failed unit.** A batch must not; see invariant 6 in `deg/CLAUDE.md`.

## Rules

- Never write to the design store or to GEOmetadb. `run_unit.sh` gives each unit its own store for this reason. Running `R/execute_deseq2.R` or `R/execute_parallel.R` directly writes to whatever `GEOMINE_STAGE2_DB` names, so point it at a copy.
- Use the exact July 2026 GEOmetadb file. A newer one makes every design look stale.
- Exit code 0 is not success. Read `de_study.status` and compare `n_contrasts_ok` with `n_contrasts_planned`.
- Outside sample labels score designs. They never change or filter them. GEOMeta and the perturbation sets are for internal use; do not commit them or copy their content into anything public.
- Ask before starting cluster jobs larger than the pilot, and before pushing or deploying.
- Say what was verified and what was not.
