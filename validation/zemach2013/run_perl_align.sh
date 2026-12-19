#!/bin/bash
# bs-seq.pl's single-end alignment steps for a chosen bowtie index, with bowtie
# run on NCHUNKS (default 32) contiguous blocks of the reads in parallel, one
# single-threaded bowtie each, outputs concatenated in block order (identical to
# one single-threaded run: bowtie handles every read independently) and
# parse_bowtie.pl from a chosen script tree.
#
#   run_perl_align.sh TREE INDEX READS.fa READS.c2t OUTDIR MAXHITS [MISMATCHES] [L5 L3 R5 R3]
#
# Defaults reproduce bs-seq.pl --read-size 76 --left-splice 1 45 --right-splice 46 76
# --mismatches 2: left -5 0 -3 31, right -5 45 -3 0.  MAXHITS 0 omits --strata -k -m,
# as bs-seq.pl does.  Writes OUTDIR/left.eland3.post and right.eland3.post.
# KONE=1 uses "--strata -k 1 -m MAXHITS" (bs-seq.pl 9760546, 2010-11-04 .. d57c77f).
# BOWTIE (default: bowtie 1.3.1 in the legacy image) can name another bowtie.
set -euo pipefail
tree=$(realpath "$1"); idx=$(realpath "$2"); fa=$(realpath "$3"); c2t=$(realpath "$4")
out=$5; maxhits=$6; mm=${7:-2}; l5=${8:-0}; l3=${9:-31}; r5=${10:-45}; r3=${11:-0}
P=${DZLAB_PROJECT:-$(cd "$(dirname "$0")/../../.." && pwd)}
SIF="$P/environments/legacy_v1.sif"
BOWTIE=${BOWTIE:-"apptainer exec --bind $P:$P $SIF bowtie"}
test -e "$out" && { echo "refusing: $out exists" >&2; exit 1; }
mkdir -p "$out"; out=$(realpath "$out")
strata=""; [ "$maxhits" != 0 ] && strata="--strata -k $maxhits -m $maxhits"
# KONE=1: the bs-seq.pl form of 2010-01 .. 2010-12-07 after commit 9760546
# ("--best --strata -k 1 -m MAXHITS"): bowtie itself picks one of <= MAXHITS hits
[ "${KONE:-0}" = 1 ] && strata="--strata -k 1 -m $maxhits"
echo "tree=$tree index=$idx reads=$fa maxhits=$maxhits bowtie_opts='$strata' mismatches=$mm left=-5 $l5 -3 $l3 right=-5 $r5 -3 $r3 bowtie=$BOWTIE" > "$out/params.txt"
$BOWTIE --version | head -2 >> "$out/params.txt"
nreads=$(grep -c "^>" "$c2t"); per=$(( (nreads + ${NCHUNKS:-32} - 1) / ${NCHUNKS:-32} ))
split -a 3 -d -l $((2 * per)) "$c2t" "$out/chunk."
llo=$((l5 + 1)); lhi=$((76 - l3)); rlo=$((r5 + 1)); rhi=$((76 - r3))
for side in left right; do
    if [ $side = left ]; then t5=$l5; t3=$l3; lo=$llo; hi=$lhi; else t5=$r5; t3=$r3; lo=$rlo; hi=$rhi; fi
    /usr/bin/time -f "bowtie_$side %e s %M KB" -a -o "$out/times.txt" bash -c '
        for b in "$0"/chunk.*; do
            $1 "$2" -f -B 1 -v "$3" -5 $4 -3 $5 --best $6 --norc "$b" "$b.$7.out" 2> "$b.$7.log" &
        done; wait' "$out" "$BOWTIE" "$idx" "$mm" $t5 $t3 "$strata" $side
    cat "$out"/chunk.*.$side.out > "$out/$side.eland3"
    cat "$out"/chunk.*.$side.log > "$out/bowtie_$side.log"
    rm "$out"/chunk.*.$side.out "$out"/chunk.*.$side.log
    ( /usr/bin/time -f "parse_$side %e s %M KB" -a -o "$out/times.txt" \
        apptainer exec --cleanenv --bind "$P:$P" --pwd "$out" "$SIF" env PATH="$tree:/usr/local/bin:/usr/bin:/bin" \
        perl -S parse_bowtie.pl -u "$fa" -s $lo $hi "$out/$side.eland3" -o "$out/$side.eland3.post" > "$out/parse_$side.log" 2>&1 ) &
done
wait
rm "$out"/chunk.*
