#!/bin/bash
# Run the DZLab Tools steps downstream of bowtie (correlatePairedEnds.pl ->
# split_gff.pl -> countMethylation.pl per sequence) from a chosen script tree,
# on existing *.eland3.post files, inside the legacy Apptainer image.
#
#   run_perl_downstream.sh TREE LEFT.post RIGHT.post REFERENCE OUTDIR SEED [correlate options...]
#
# SEED seeds Perl's rand() (srand) through a preloaded module, so experiments
# that use --random-assign are reproducible.  The original run's seed is unknown.
# OUTDIR must not exist.  Produces OUTDIR/sites.tsv.gz (chrom pos strand context c t).
set -euo pipefail
tree=$(realpath "$1"); left=$(realpath "$2"); right=$(realpath "$3"); ref=$(realpath "$4")
out=$5; seed=$6; shift 6
here=$(cd "$(dirname "$0")" && pwd)
P=${DZLAB_PROJECT:-$(cd "$(dirname "$0")/../../.." && pwd)}
test -e "$out" && { echo "refusing: $out exists" >&2; exit 1; }
mkdir -p "$out/perl5" "$out/single-c"
out=$(realpath "$out")
cat > "$out/perl5/SeedRand.pm" <<EOF
package SeedRand; BEGIN { srand($seed) } 1;
EOF
run() {   # run a script from the tree inside the image
    apptainer exec --cleanenv --bind "$P:$P" --pwd "$out" "$P/environments/legacy_v1.sif" \
        env PATH="$tree:/usr/local/bin:/usr/bin:/bin" PERL5LIB="$out/perl5" PERL5OPT=-MSeedRand \
        perl -S "$@"
}
{
echo "tree=$tree"; echo "left=$left"; echo "right=$right"; echo "reference=$ref"; echo "seed=$seed"
echo "correlate_options=$*"; date
} > "$out/params.txt"
/usr/bin/time -f "correlate %e s %M KB" -a -o "$out/times.txt" \
    bash -c "$(declare -f run); P='$P' out='$out' tree='$tree' run correlatePairedEnds.pl -l '$left' -r '$right' -ref '$ref' -o '$out/reads.gff' $*" \
    > "$out/correlate.log" 2>&1
run split_gff.pl --sequence all "$out/reads.gff" > "$out/split.log" 2>&1
for g in "$out"/reads-*.gff; do
    s=$(basename "$g" .gff); s=${s#reads-}
    ( /usr/bin/time -f "count_$s %e s %M KB" -a -o "$out/times.txt" \
        bash -c "$(declare -f run); P='$P' out='$out' tree='$tree' run countMethylation.pl --ref '$ref' --gff '$g' --output '$out/single-c/$s.single-c.gff' --sort -d 0" \
        > "$out/count_$s.log" 2>&1 ) &
done
wait
"$P/repo/.venv/bin/python" "$here/singlec_to_sites.py" "$out/single-c" "$out/sites.tsv.gz"
date >> "$out/params.txt"
