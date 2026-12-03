#!/usr/bin/env bash
#
# deg/run_unit.sh -- export one validated analysis unit and execute it.
#
#   ./deg/run_unit.sh GSE100088__archs4_rnaseq__mouse
#
# This is the GENERAL path and it is the same for every unit: 01 exports the stored
# design and rebuilds an isolated per-unit store, 02 runs the unmodified Stage-3
# executor against it.  Neither knows anything about a particular study.
#
# It deliberately stops there.  03/04/05 -- the reference fit, the verdict and the
# submitter label cross-check -- were written around GSE100088 and carry its shape,
# so they live in deg/case_studies/<analysis_id>/ and are run from there:
#
#   ./deg/case_studies/GSE100088__archs4_rnaseq__mouse/run_case.sh [--fetch]
#
# Calling them for an arbitrary unit is what made a PASS mean "the checks that
# applied passed" rather than "this unit is correct".
#
# 00_check_env.R is NOT run here either.  It is a NODE preflight, not a per-unit
# step: its cost is ~2.3 s of fixed startup whether you name one unit or twenty, and
# every per-unit check it makes is a strict subset of what execute_one() enforces.
# Run it once before a batch, naming every unit you intend to process:
#
#   Rscript deg/R/00_check_env.R $(cat units.txt)
#
# Exits nonzero if either step fails.

set -euo pipefail

if [ $# -lt 1 ]; then
  echo "usage: ./deg/run_unit.sh <analysis_id> [--force] [--filter=rowsums10|filterbyexpr]" >&2
  exit 2
fi

ID="$1"
shift

run() { echo; echo "### $*"; "$@"; }

# Remaining arguments go to 02 unchanged.  Without this they were silently dropped,
# so --force looked accepted and re-ran nothing.
run Rscript deg/R/01_export_unit.R "$ID"
run Rscript deg/R/02_run_pipeline.R "$ID" "$@"

echo
echo "done: deg/${ID}/"
