#!/usr/bin/env bash
#
# run_case.sh -- the full GSE100088 case study: export, execute, and the three
# checks that were written for this dataset.
#
#   ./deg/case_studies/GSE100088__archs4_rnaseq__mouse/run_case.sh [--fetch]
#
# 01 and 02 are the general path (deg/R/); 03/04/05 are specific to this study and
# are the reason this folder exists.  --fetch lets 05 download the submitter count
# table named by crosscheck.counts_url; without it nothing touches the network and
# 05 is skipped when the local file is absent.
#
# Run the node preflight once first:
#   Rscript deg/R/00_check_env.R GSE100088__archs4_rnaseq__mouse
#
# Exits nonzero if any step fails.  Note that 04 exits 1 on a FAIL verdict, so 05
# is skipped when 04 fails -- on a study whose labels are wrong that is backwards,
# and it is one of the things a general replacement should not inherit.

set -euo pipefail

ID=GSE100088__archs4_rnaseq__mouse
HERE="deg/case_studies/${ID}"

FETCH=""
for a in "$@"; do [ "$a" = "--fetch" ] && FETCH="--fetch"; done

run() { echo; echo "### $*"; "$@"; }

run Rscript deg/R/01_export_unit.R  "$ID"
run Rscript deg/R/02_run_pipeline.R "$ID"
run Rscript "$HERE/03_independent_deseq2.R" "$ID"
run Rscript "$HERE/04_compare.R"            "$ID"

# 05 needs a submitter-deposited count table with condition-bearing column names.
# Absent one, the unit simply has no independent witness for its labels.
if [ -n "$FETCH" ] || [ -f "deg/${ID}/submitter_counts.txt.gz" ]; then
  run Rscript "$HERE/05_submitter_crosscheck.R" "$ID" $FETCH
else
  echo
  echo "### skipping 05_submitter_crosscheck: no deg/${ID}/submitter_counts.txt.gz"
  echo "    (rerun with --fetch if crosscheck.counts_url is set in the params file)"
fi

echo
echo "done: deg/${ID}/"
