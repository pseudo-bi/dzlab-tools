#!/bin/bash
# One reconstruction experiment: alignment (or reuse of an earlier one),
# DZLab Tools downstream steps, site-level inventory against the published
# files, and a row in the experiment registry.
#
#   run_experiment.sh ID ALIGN_ID|- INDEX REFERENCE READS.fa READS.c2t MAXHITS RANDOM SEED [TREE]
#
# Steps whose outputs exist are skipped.
# ALIGN_ID names alignments/<ALIGN_ID>; it is created with run_perl_align.sh
# unless it exists (then INDEX, READS and MAXHITS must match what it was built with).
# MAXHITS is passed to bowtie (bs-seq.pl -mh) and to correlatePairedEnds.pl -m;
# RANDOM is correlatePairedEnds.pl -a; SEED seeds Perl's rand().
# TREE defaults to the upstream script tree.
set -euo pipefail
id=$1; aid=$2; idx=$3; ref=$4; fa=$5; c2t=$6; mh=$7; rnd=$8; seed=$9; tree=${10:-}
P=${DZLAB_PROJECT:-$(cd "$(dirname "$0")/../../.." && pwd)}
F=$P/results/comparison/Zemach2013_published_forensics_v1
here=$(cd "$(dirname "$0")" && pwd)
tree=${tree:-$F/upstream_tree}
cd "$P"
t0=$(date +%s)
if [ ! -d "$F/alignments/$aid" ]; then
    "$here/run_perl_align.sh" "$tree" "$idx" "$fa" "$c2t" "$F/alignments/$aid" "$mh" > "$F/logs/$aid.log" 2>&1
fi
t1=$(date +%s)
[ -e "$F/experiments/$id/sites.tsv.gz" ] || "$here/run_perl_downstream.sh" "$tree" "$F/alignments/$aid/left.eland3.post" "$F/alignments/$aid/right.eland3.post" \
    "$ref" "$F/experiments/$id" "$seed" -t 0 -d 0 -s 76 -2 0 -1 1 -m "$mh" -a "$rnd" > "$F/logs/$id.log" 2>&1
t2=$(date +%s)
[ -d "$F/experiments/$id/inventory" ] || "$P/repo/.venv/bin/python" "$here/inventory.py" --sites "$F/experiments/$id/sites.tsv.gz" --tag "$id" \
    --out "$F/experiments/$id/inventory" > "$F/experiments/$id/inventory.log" 2>&1
"$P/repo/.venv/bin/python" "$here/registry.py" add --id "$id" --align "$aid" --index "$idx" --reference "$ref" \
    --reads "$fa" --max-hits "$mh" --random-assign "$rnd" --seed "$seed" --tree "$tree" \
    --align-seconds $((t1 - t0)) --downstream-seconds $((t2 - t1)) --dir "$F/experiments/$id"
# keep the reconciled alignments (read-level forensics) compressed; the
# per-sequence split copies are redundant
rm -f "$F/experiments/$id"/reads-*.gff
pigz -p 16 -f "$F/experiments/$id"/reads.gff "$F/experiments/$id"/single-c/*.gff
