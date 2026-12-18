# dzmeth and dzlab-tidy

This repository contains the original DZLab Tools Perl scripts, with minimal
fixes, plus two new tools:

* **dzmeth**: a fast successor to the single-end bisulfite workflow
  (`bs-seq.pl` → `countMethylation.pl` → `window_gff.pl` → `ends_analysis.pl` →
  `average_ends_new.pl`). It uses the same analytical definitions. A `--legacy`
  switch reproduces the historical outputs byte for byte.
* **dzlab-tidy**: safe removal of `bs-seq.pl` intermediate files.

## Installation

Requirements: Linux, gcc and zlib, [uv](https://docs.astral.sh/uv/), and bowtie 1
(tested with 1.3.1). pigz is optional and is used when it is present.

```sh
make -C csrc                 # builds build/dzmeth-bscall
uv sync                      # Python 3.12 environment from uv.lock
uv run dzmeth --help
```

bowtie is found on `PATH`, or through `DZMETH_BOWTIE` / `DZMETH_BOWTIE_BUILD`, which
hold a full command line, for example:

```sh
export DZMETH_BOWTIE="apptainer exec --bind /data:/data environments/legacy_v1.sif bowtie"
```

Alternatively, build the self-contained image, which includes bowtie, pigz,
the compiled core and the locked Python environment:

```sh
apptainer build modern_v1.sif environments/modern_v1.def
apptainer run --bind /data:/data modern_v1.sif run ...
```

## Usage

```sh
# one-off: bisulfite index (C->T converted forward + reverse-complement reference)
dzmeth index TAIR8_chr.fa --out-dir index/

# FASTQ (plain or .gz, any number of files) -> sites, windows, loci, gene-end profiles
dzmeth run --reads reads.fastq.gz --reference TAIR8_chr.fa --index index/TAIR8_chr.fa.c2t \
           --annotation TAIR8_gene.gff --out-dir out/ --threads 32
```

Each step is also available on its own: `call` (alignment and per-cytosine
counts), `windows`, `loci`, `ends`, `average` and `export-gff`. The `loci` and
`ends` steps accept either a sites table or a legacy single-cytosine GFF file.

Outputs of `run`:

| file | content |
|---|---|
| `sites.tsv.gz` | `chrom pos strand context c t`, one row per covered cytosine and strand (1-based) |
| `windows_w50.tsv.gz` | `chrom start end context n c t` for non-empty windows |
| `loci/loci_<CTX>.tsv` | per-gene `n c t` |
| `ends/<CTX>_<5|3>.ends.tsv`, `.average.tsv` | gene-end matrices and per-bin statistics |
| `call_summary.tsv`, `bowtie_summary.tsv` | alignment, pairing and call counts |
| `run.json` | parameters, versions and stage timings |
| `legacy_gff/` | (with `--legacy-gff`) the GFF files `bs-seq.pl` writes |

## Method

The method is the same as in the original workflow:

* The two fragments of each read (`--left-splice 1 45`, `--right-splice 46 76`)
  are aligned to the converted reference with
  `bowtie -v 2 --best --strata -k 10 -m 10 --norc`.
* Fragments are kept using `correlatePairedEnds.pl`'s single-end rules.
* C and T read bases are counted at reference cytosines with
  `countMethylation.pl`'s context rules. Contexts are CG, CHG and CHH; the
  reference is padded with N beyond its ends.

Windows, loci and gene ends follow `window_gff.pl` and `ends_analysis.pl`:

* A gene-end bin value is the **mean of site scores c/(c+t)**. It is not
  coverage-weighted.
* Neighbouring genes limit each gene's region according to stop flags 0, 2 and 6.
* Bins of minus-strand genes are reversed.
* Missing bins are `na`.

Per-bin averages reproduce `average_ends_new.pl`, whose arithmetic is
Statistics::Descriptive 3.08:
* sequential sums;
* variance with an n−1 denominator;
* quartiles taken from sorted positions int(n/4), int(n/2) and int(3n/4).

What differs is execution only:
* reads are split round-robin into chunks;
* each chunk streams through pipes into two bowtie processes, so no converted
  reads are written to disk;
* the compact bowtie output is gzip-compressed;
* pairing and counting run in C;
* aggregation is vectorised with numpy.

Bowtie's per-read output is independent of the other reads, so the merged result
is identical to that of one process. This was verified on the full data set.

### Legacy and corrected modes

Two errors of the original tools change results. dzmeth corrects them by default
and reproduces them with `--legacy` (`run`, `call`, `windows` and `ends`):

1. **Terminal base.** `countMethylation.pl` never examined the last base of an
   aligned fragment.
2. **R/U strand.** For reads whose left fragment is repeated and whose right
   fragment is unique, `correlatePairedEnds.pl` placed the right fragment on the
   opposite strand.
3. Also reproduced by `--legacy`: `window_gff.pl` dropped a final 1-bp window,
   and `ends_analysis.pl` dropped the last gene of every sequence. Scores are
   rounded to `%g` as in the legacy GFF text.

The patched Perl tools in this repository implement the corrected behaviour.
dzmeth's corrected mode matches them exactly. On the full root data, its 15 window
files are byte-identical to the patched `bs-seq.pl` run. Its single-c files are
identical except for the `n=` field.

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
| 225f64d | average_ends_new.pl | dies with division by zero on an empty bin | yes (NA row instead of death) |
| d397a63 | collect_align_stats.pl | right-end 1-mm count labelled "2-mm"; empty counts printed as blanks | labels only |
| 3a5fee5 | collect_align_stats.pl | reads with 10 hits at 2 mm (`0:0:10:0`) counted as unique 2-mm reads, inflating UT (+9,456 / +33,559 on the full root data) | yes (UT columns only) |
| 62bc924 | correlatePairedEnds.pl | R/U single-end reads: right fragment put on the wrong strand | yes |

Behaviour documented but deliberately left unchanged:
* U/U pairs within less than the fragment distance are accepted (5 of ~9,700
  pilot pairs).
* `ends_analysis.pl` keys genes by start, so 66 TAIR8 genes with duplicate starts
  are overwritten. When regions overlap, its binary search returns an arbitrary
  one.
* `countMethylation.pl` requires `/1` in read names.
* `bs-seq.pl` writes converted reference files next to the reference.
* `collect_align_stats.pl` divides by zero when no reads align.
* `n=` in `.merged` files counts duplicate records created by
  `countMethylation.pl`'s buffer flushes. It is not a property of the data, and
  dzmeth writes `n=1`.

## Benchmarks

Full wild-type root data set (41,681,540 single-end 76-nt reads, TAIR8), on
16 cores / 32 threads and 192 GB RAM, with bowtie 1.3.1 from
`environments/legacy_v1.sif`. Each run was the only job on the machine and wrote
to a new directory. Measurements come from `/usr/bin/time -v`. Peak storage is
the largest size of the output directory, sampled every 2 s, and includes
temporary files.

| run | wall | CPU time | CPU use | peak RSS | peak storage | final output |
|---|---|---|---|---|---|---|
| `bs-seq.pl` (upstream; figure from the task spec) | 128.5 min | – | – | – | ~45 GiB | – |
| `bs-seq.pl` (patched Perl) | 130.8 min | 7,815 s | 99 % | 4.3 GiB | 45.5 GB | 45.5 GB |
| `dzmeth index` (one-off) | 2.4 min | 146 s | 101 % | 1.4 GiB | 0.50 GB | 0.50 GB |
| `dzmeth run` corrected, cached index | **4.3 min** | 5,807 s | 2,234 % | 7.4 GiB | **1.24 GB** | 0.24 GB |
| `dzmeth run` corrected, two raw `.fastq.gz` | 4.9 min | 6,555 s | 2,227 % | 7.5 GiB | 0.99 GB | 0.24 GB |
| `dzmeth run --legacy`, cached index | 5.0 min | 5,847 s | 1,935 % | 8.2 GiB | 1.21 GB | 0.24 GB |

* With a cached index, a run takes about 30 times less wall time and 37 times less
  disk than the Perl pipeline. Building the index adds 2.4 min once per reference.
  It is byte-identical to the index built by `bs-seq.pl`.
* Alignment (bowtie) takes about 70 % of the wall time. The `dzmeth run` steps
  take: alignment 184 s, calling 24 s, windows 14 s, gene-end profiles and loci 35 s. In legacy
  mode, gene-end profiles take 79 s.
* Peak storage is the compressed bowtie output (0.68 GB) plus the final output.
  `--legacy-gff` adds about 2.5 GB of uncompressed legacy-format GFF.
* Repeated runs give byte-identical outputs. Every output file was compared.

## dzlab-tidy

```sh
dzlab-tidy results/run1                 # dry run: lists what would be removed and why
dzlab-tidy results/run1 --delete        # asks for confirmation; --yes to skip it
```

* It only removes recognised intermediates of a complete `bs-seq.pl` run: the
  log, a single-c file and `.freq` for every sequence, a `.merged` file for every
  sequence and context, and window files. Alignment GFF is removed only with
  `--include-alignment-gff`.
* It refuses incomplete, ambiguous or unrecognised directories and files modified
  in the last `--min-age` minutes.
* It never follows symlinks, and it skips files replaced during the run.
* Each deletion is recorded in `TIDY_LOG.tsv`. Running it again is safe.

## Tests

```sh
uv run pytest -m "not slow"     # ~2 min: unit, edge-case, legacy-tool, synthetic, tidy
uv run pytest                   # adds real-data and publication checks (~10 min)
```

Tests marked `legacy` need `environments/legacy_v1.sif`. The original tools are
run from the immutable tag `upstream-8ea06f1` (upstream) and from the working
tree (patched).
