# dzmeth and dzlab-tidy: technical reference

This document gives the analytical definitions, compatibility information and
benchmarks for `dzmeth`. Installation and usage are described in the
[main README](../../README.md), and a worked example in the
[tutorial](../tutorial.md).

The repository contains the original DZLab Tools Perl scripts with minimal fixes,
and two additional tools:

* **dzmeth** implements the single-end bisulfite workflow
  `bs-seq.pl` → `countMethylation.pl` → `window_gff.pl` → `ends_analysis.pl` →
  `average_ends_new.pl` as one program with a C core. It uses the analytical
  definitions of those scripts. The option `--legacy` reproduces two documented
  errors of the originals (see [Legacy and corrected modes](#legacy-and-corrected-modes)).
* **dzlab-tidy** removes the intermediate files that `bs-seq.pl` leaves behind.

## Versions of the analysis

| | description | where | how to run |
|---|---|---|---|
| Original | the upstream Perl tools, unchanged | tag `upstream-8ea06f1` (= `master`) | run the scripts from the tag |
| Corrected | the same definitions, with the errors listed under [Fixes](#fixes-to-the-original-perl-tools) removed | Perl scripts on `development` | run the patched scripts, or `dzmeth` |
| `dzmeth --legacy` | reproduces the original behaviour, errors included | `python/`, `csrc/` | `dzmeth ... --legacy` |
| Published-data reconstruction | analysis of how the GEO files of one publication were generated | branch `validation/zemach2013` | not part of the software |

`dzmeth` has no random assignment of repeated fragments. `bs-seq.pl` assigns
such reads at random by default (`-rnd 1`) and also has `-mh 0` as its default;
neither setting is reproduced by `dzmeth`, with or without `--legacy`. The
documented usage example of `bs-seq.pl` (`-rnd 0 -mh 10`) is reproduced by
`--legacy` (see [Compatibility](#compatibility-with-the-perl-tools)).

## Alignment and calling

* The two fragments of each read (`--left-splice 1 45`, `--right-splice 46 76` for
  76-nt reads) are aligned to the C→T converted reference and its reverse
  complement with `bowtie -v 2 --best --strata -k 10 -m 10 --norc`.
* Fragments are combined with the single-end rules of `correlatePairedEnds.pl`.
  A fragment with several equally good alignments is used only if the other
  fragment of the read selects one of them.
* C and T read bases are counted at reference cytosines with the context rules
  of `countMethylation.pl`. Contexts are CG, CHG and CHH; the reference is padded
  with N beyond its ends.

`dzmeth` differs from the Perl pipeline in execution only: reads are split into
chunks that stream through pipes into two bowtie processes (no converted reads
are written to disk), the compact bowtie output is compressed, pairing and
counting run in C, and aggregation is vectorised with numpy. The output of
bowtie for a read does not depend on the other reads, so the merged result equals
that of a single process; this was verified on the full data set described under
[Compatibility](#compatibility-with-the-perl-tools).

## Analytical definitions

### Windows and genes

* **Windows** (`dzmeth windows`, `run`). For each sequence and context, windows
  start at 1, 1+*step*, 1+2·*step*, … and cover *width* bp; the last window ends at
  the last covered cytosine. Cytosines of both strands are pooled and `c` and `t`
  are summed. The methylation level of a window is Σc / Σ(c+t), which weights each
  cytosine by its coverage.
* **Genes** (`dzmeth loci`, `run --annotation`). The same sums over the interval
  `start`–`end` of each gene (all ranges of a gene with several records; identical
  ranges once). Genes without data are omitted. The level is c / (c+t).

### Gene-end profiles

`dzmeth ends` follows `ends_analysis.pl`; `dzmeth average` follows
`average_ends_new.pl`.

**Anchor and extent.** For each gene the anchor is the 5' end (`--end 5`: the start
of a `+` gene, the end of a `−` gene) or the 3' end (`--end 3`: the end of a `+`
gene, the start of a `−` gene). The region considered is at most
[anchor − *D*, anchor + *D*], with *D* = `--distance` (default 5,000) and the lower
limit clipped at 0.

**Neighbouring genes and stop flags.** Genes of a sequence are sorted by start.
For a gene *G*, let *P* be the preceding and *N* the following gene in that order,
and let *S* = `--stop-distance` (default 1,500). The region of *G* is:

| `--stop-flag` | anchor at the lower coordinate of *G* (5' end of a `+` gene, 3' end of a `−` gene) | anchor at the higher coordinate of *G* (3' end of a `+` gene, 5' end of a `−` gene) |
|---|---|---|
| 0 | [anchor − *D*, anchor + *D*] | [anchor − *D*, anchor + *D*] |
| 2 | [max(*P*.end, anchor − *D*), min(*G*.end, *N*.start, anchor + *D*)] | [max(*G*.start, *P*.end, anchor − *D*), min(*N*.start, anchor + *D*)] |
| 6 (default) | [max(*P*.end, anchor − *D*), min(*G*.end − *S*, *N*.start, anchor + *D*)] | [max(*G*.start + *S*, *P*.end, anchor − *D*), min(*N*.start, anchor + *D*)] |

Flag 2 limits the region by the neighbouring genes and by the other end of the gene
itself. Flag 6 additionally stops *S* bp before the other end of the gene. Flag 0
ignores neighbours. A region whose start lies after its end is dropped, and the
gene is then absent from that profile.

*Regions of the 5' and 3' profile of one gene can overlap.* Flag 6 shortens the
region towards the gene body, but it does not make the two regions disjoint. For a
gene of length *L* with no truncation by neighbours, the 5' and 3' regions share
positions when 2*S* < *L* ≤ 2*D* + 1 (3,001 to 10,001 bp with the default
parameters); a cytosine in the shared part contributes to both profiles. With flag 2
they share positions for every gene with *L* ≤ 2*D* + 1. With flag 0 the regions of a
gene are centred on its two ends and overlap likewise. For genes with
*L* ≤ 2*S* the flag-6 regions are disjoint but, as described below, may then
miss the bins next to the anchor.

**Bins.** There are 2·int(*D* / *bin width*) bins (100 for the defaults), numbered
−50 … 49 in the `ends` files. In `average` files each bin is labelled by its first
position relative to the anchor (−5000, −4900, …, 4900). Cytosines of both strands
are used, one context at a time. Output bins always run from upstream to
downstream in the direction of transcription: for the 5' end from outside the gene
into it, for the 3' end from inside the gene outwards. The bins of `−` genes are
reversed before output.

For a `+` gene, a cytosine at signed distance *x* from the anchor (negative =
upstream) falls into bin int((*x* + *D*) / *bin width*) − *D*/*bin width*. The
original program bins by genomic coordinate and reverses `−` genes afterwards, so
the anchor base is the first base of bin 0 for `+` genes but the last base of bin −1
for `−` genes. The two strands thus differ by one base at a bin boundary, which
matters only for `--bin-width 1`.

**Value of a gene in a bin.** The unweighted mean of c/(c+t) over the cytosines of
that gene in that bin. A cytosine with 2 reads weighs as much as one with 200. This
is not the pooled Σc / Σ(c+t) used for windows and genes. Each cytosine is assigned
to at most one gene (see below).

**Missing values.** A bin without covered cytosines is `na` in the gene's row. A
gene without any covered cytosine in its region is not written. In the `average`
file a bin is averaged over the genes that have a value there; `numscores` is the
number of those genes, and a bin without any is `NA` with `numscores` 0.

**Average across genes.** Every gene counts equally. `std` and `var` use the
denominator *n* − 1 and `ste` = `std`/√*n*. The quartiles are the sorted values at
positions int(*n*/4), int(*n*/2) and int(3*n*/4), without interpolation.
(`average_ends_new.pl` uses Statistics::Descriptive 3.08 and sequential sums.)

**Short genes.** With flag 6 the region ends *S* bp before the other end of the
gene. If *L* < *S* the region of the 5' end of a `+` gene stops before the anchor,
and that of the 5' end of a `−` gene starts beyond it. The bins next to the anchor
are `na` and only the more distant flank contributes. A region that becomes empty
is dropped. `--stop-flag 2` or a smaller `--stop-distance` retains the bins next to
the anchor.

**Overlapping and nested genes.** Neighbours are defined by start order, not by
overlap. A gene nested in another therefore has its host as preceding gene, and the
host's region is cut at the start of the nested gene. Where regions still overlap,
a cytosine is assigned to the region found first by a binary search over the
regions sorted by start, so it is counted for one gene only. Genes that start at the
same position on one sequence overwrite each other; the last in the file is kept.

**Chromosome ends.** The lower limit is clipped at 0. The upper limit is not clipped;
bins beyond the end of a sequence contain no data and are `na`.

## Legacy and corrected modes

Two errors of the original tools change results. `dzmeth` corrects them by default
and reproduces them with `--legacy` (`run`, `call`, `windows`, `ends`):

1. **Terminal base.** `countMethylation.pl` never examined the last base of an
   aligned fragment.
2. **R/U strand.** For reads whose left fragment is repeated and whose right
   fragment is unique, `correlatePairedEnds.pl` placed the right fragment on the
   opposite strand.

`--legacy` also reproduces two further behaviours: `window_gff.pl` dropped a final
1-bp window, and `ends_analysis.pl` dropped the last gene of every sequence. Scores
are rounded to `%g`, as in the legacy GFF text.

## Compatibility with the Perl tools

All comparisons below use the same data set: a wild-type *Arabidopsis thaliana*
root bisulfite data set (41,681,540 single-end 76-nt reads from two sequencing
runs; TAIR8 chromosomes 1–5 as reference) and bowtie 1.3.1. They were not repeated
on other organisms, read lengths or library types.

* `dzmeth --legacy` with the default `--max-hits 10` reproduced, site for site, a
  `bs-seq.pl` run of the unpatched upstream tools with random assignment off
  (`-rnd 0 -mh 10`).
* The corrected mode of `dzmeth` reproduced the patched Perl tools in this repository:
  its 15 window files were byte-identical to those of the patched `bs-seq.pl` run,
  and its single-cytosine files were identical except for the `n=` field.
* On the tutorial data set (26,000 reads), the 6 window files written by
  `dzmeth run --legacy-gff` were byte-identical to those of the patched `bs-seq.pl`.
* The bowtie index written by `dzmeth index` was byte-identical to that of `bs-seq.pl`.
* Repeated `dzmeth` runs on the full data set gave byte-identical outputs.

The automated tests that compare `dzmeth` with the Perl tools (`legacy` marker) run
the originals from the immutable tag `upstream-8ea06f1` and the patched tools from
the working tree, inside the container `environments/legacy_v1.sif`.

## Fixes to the original Perl tools

Each fix is a separate commit with a regression test (`tests/test_legacy_*.py`).

| commit | tool | problem | changes results? |
|---|---|---|---|
| 92747f1 | countMethylation.pl | last base of each fragment never examined (`<` for `<=`); 4 of 76 synthetic sites lost | yes |
| f76a83a | countMethylation.pl | `.freq` computed from an unflushed output; empty or partial summary, warnings | `.freq` only |
| 93012bb | window_gff.pl | out-of-bounds lookups and pattern match on undef at EOF | no (warnings only) |
| 0635cfe | window_gff.pl | second and later ranges of a multi-range locus searched with stale bounds | yes (multi-range loci) |
| 64fe562 | window_gff.pl | final 1-bp window dropped when last position = step·k+1 | yes (rare) |
| e6dfb67 | ends_analysis.pl | pattern match on undef at EOF | no |
| 69485e1 | ends_analysis.pl | last locus of every sequence dropped (sentinel 0) | yes |
| 225f64d | average_ends_new.pl | division by zero on an empty bin | yes (NA row instead of failure) |
| d397a63 | collect_align_stats.pl | right-end 1-mm count labelled "2-mm"; empty counts printed as blanks | labels only |
| 3a5fee5 | collect_align_stats.pl | reads with 10 hits at 2 mm (`0:0:10:0`) counted as unique 2-mm reads, inflating UT (+9,456 / +33,559 on the full data set) | yes (UT columns only) |
| 62bc924 | correlatePairedEnds.pl | R/U single-end reads: right fragment placed on the wrong strand | yes |

Behaviour that is documented but unchanged:

* U/U pairs closer than the fragment distance are accepted (5 of about 9,700 pairs
  in a pilot data set).
* `ends_analysis.pl` keys genes by start; 66 TAIR8 genes with duplicate starts are
  overwritten. When regions overlap, its binary search returns one of them.
* `countMethylation.pl` requires `/1` in read names.
* `bs-seq.pl` writes the converted reference files next to the reference.
* `collect_align_stats.pl` divides by zero when no reads align.
* `n=` in `.merged` files counts duplicate records created by the buffer flushes of
  `countMethylation.pl`. It is not a property of the data; `dzmeth` writes `n=1`.

## Benchmarks

The data set is the one described under [Compatibility](#compatibility-with-the-perl-tools),
processed on a machine with 16 cores (32 threads) and 192 GB RAM, with bowtie 1.3.1
from `environments/legacy_v1.sif`. Each run was the only job on the machine and wrote
to a new directory; every figure is from a single run. Times and memory are from
`/usr/bin/time -v`. Peak storage is the largest size of the output directory,
sampled every 2 s, including temporary files.

| run | wall | CPU time | CPU use | peak RSS | peak storage | final output |
|---|---|---|---|---|---|---|
| `bs-seq.pl` (patched Perl) | 130.8 min | 7,815 s | 99 % | 4.3 GiB | 45.5 GB | 45.5 GB |
| `dzmeth index` (once per reference) | 2.4 min | 146 s | 101 % | 1.4 GiB | 0.50 GB | 0.50 GB |
| `dzmeth run`, cached index | 4.3 min | 5,807 s | 2,234 % | 7.4 GiB | 1.24 GB | 0.24 GB |
| `dzmeth run`, two raw `.fastq.gz` files | 4.9 min | 6,555 s | 2,227 % | 7.5 GiB | 0.99 GB | 0.24 GB |
| `dzmeth run --legacy`, cached index | 5.0 min | 5,847 s | 1,935 % | 8.2 GiB | 1.21 GB | 0.24 GB |

* The Perl pipeline ran as a single process, `dzmeth` with 32 threads. Wall time and
  peak storage were 30 and 37 times lower for `dzmeth`; the CPU time was 1.35 times
  lower. The comparison is therefore one of the pipelines as shipped, not of
  efficiency per core. The unpatched Perl pipeline was not timed.
* Bowtie accounts for about 70 % of the wall time. The `dzmeth run` stages took:
  alignment 184 s, calling 24 s, windows 14 s, gene-end profiles and loci 35 s
  (79 s for the profiles in legacy mode).
* Peak storage is the compressed bowtie output (0.68 GB) plus the final output.
  `--legacy-gff` adds about 2.5 GB of uncompressed GFF.

## dzlab-tidy

```sh
dzlab-tidy results/run1                 # dry run: lists what would be removed and why
dzlab-tidy results/run1 --delete        # asks for confirmation; --yes to skip it
```

* It removes only recognised intermediates of a complete `bs-seq.pl` run. A
  complete run has the log, a single-c file and `.freq` file for every sequence,
  a `.merged` file for every sequence and context, and window files. The alignment
  GFF is removed only with `--include-alignment-gff`.
* It refuses incomplete, ambiguous or unrecognised directories, and directories
  with files modified in the last `--min-age` minutes (default 60).
* It never follows symbolic links, and it skips files replaced during the run.
* Each deletion is recorded in `TIDY_LOG.tsv`. Running it again is safe.

## Output and temporary-file safety

`dzmeth` refuses to replace existing result files unless `--overwrite` is given.
Temporary files are written to a private `dzmeth-tmp-*` directory inside
`--temp-dir` (default: the output directory), and only that directory is removed.
An existing index is reused only if the SHA-256 of its reference, recorded in
`<prefix>.dzmeth.json`, matches. Reads whose length differs from `--read-size` are
rejected. None of these checks changes a computed value.

## Tests

```sh
pytest -m "not slow"     # unit, edge-case, legacy-tool, synthetic, tidy and tutorial tests
pytest                   # also the real-data and publication checks, when their data are present
```

Tests marked `legacy` need `environments/legacy_v1.sif`. Tests that need data that
are not in the repository (the container image, the TAIR8 reference, the SRA reads
and the published GEO files) are skipped when it is absent. Their location is taken
from `DZLAB_PROJECT_ROOT`; the default is the directory that contains the repository,
with `data/`, `environments/` and `results/` beside it. The expected checksums are
in `tests/baseline/validation_assets.sha256`.

`validation/zemach2013_fig6d.py` compares gene-end profiles computed by `dzmeth` with
profiles computed from published files. It checks the analysis steps only and does
not reconstruct the published counts.
