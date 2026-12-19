#!/bin/bash
# countMethylation.pl (from TREE) on the records of a correlatePairedEnds.pl
# alignment GFF (plain or .gz) that match an awk filter, inside the legacy image.
#
#   count_subset.sh TREE READS.gff[.gz] REFERENCE OUTDIR 'AWK_CONDITION'
#
# e.g. '$1=="chr1" && $3 ~ /^SRR578937_/' keeps chr1 reads of run SRR578937.
# Produces OUTDIR/sites.tsv.gz.  OUTDIR must not exist.
set -euo pipefail
tree=$(realpath "$1"); gff=$(realpath "$2"); ref=$(realpath "$3"); out=$4; cond=$5
P=${DZLAB_PROJECT:-$(cd "$(dirname "$0")/../../.." && pwd)}
here=$(cd "$(dirname "$0")" && pwd)
test -e "$out" && { echo "refusing: $out exists" >&2; exit 1; }
mkdir -p "$out/single-c"; out=$(realpath "$out")
echo "tree=$tree gff=$gff reference=$ref condition=$cond" > "$out/params.txt"
gzip -cdf "$gff" | awk -F'\t' "$cond" > "$out/subset.gff"
apptainer exec --cleanenv --bind "$P:$P" --pwd "$out" "$P/environments/legacy_v1.sif" \
    env PATH="$tree:/usr/local/bin:/usr/bin:/bin" \
    perl -S countMethylation.pl --ref "$ref" --gff "$out/subset.gff" --output "$out/single-c/subset.single-c.gff" --sort -d 0 \
    > "$out/count.log" 2>&1
"$P/repo/.venv/bin/python" "$here/singlec_to_sites.py" "$out/single-c" "$out/sites.tsv.gz"
rm "$out/subset.gff"
