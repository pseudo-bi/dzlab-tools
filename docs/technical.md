# dzmeth and dzlab-tidy: technical reference

This document gives the analytical definitions, compatibility information and
benchmarks for `dzmeth`. Installation and usage are described in the
[main README](../README.md), and a worked example in the
[tutorial](tutorial.md).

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
| Corrected | the same definitions, with the errors listed under [Fixes](#fixes-to-the-original-perl-tools) removed | Perl scripts in `legacy/` | run the patched scripts, or `dzmeth` |
| `dzmeth --legacy` | reproduces the original behaviour, errors included | `python/`, `csrc/` | `dzmeth ... --legacy` |
| Published-data reconstruction | analysis of how the GEO files of one publication were generated | branch `validation/zemach2013` | not part of the software |

`dzmeth` has no random assignment of repeated fragments. `bs-seq.pl` assigns
such reads at random by default (`-rnd 1`) and also has `-mh 0` as its default;
neither setting is reproduced by `dzmeth`, with or without `--legacy`. The
documented usage example of `bs-seq.pl` (`-rnd 0 -mh 10`) is reproduced by
`--legacy` (see [Compatibility](#compatibility-with-the-perl-tools)).

## Inputs, outputs and parameters

### Input requirements

**Reads (FASTQ)**
* Single-end, standard four-line FASTQ records, plain or `.gz`; several files can be given.
* All reads must have **exactly the same length** (default 76 nt, option `--read-size`).
  `dzmeth` stops with an error naming the first read of a different length. Trim adapters and
  filter or trim reads to one length beforehand.
* Directional library: reads come from the C-to-T converted top or bottom strand, as in standard
  Illumina bisulfite protocols. Base qualities are ignored. Read names may be anything
  (the old Perl tools require a `/1` suffix; `dzmeth` does not).

**Reference (FASTA)**
* Every sequence you want to analyse, including organelle genomes if you want to see their
  methylation, and an unmethylated spike-in (for instance lambda or chloroplast) if you want
  to measure the conversion rate.
* Unique sequence names (the first word of the header line). Names are matched to the
  annotation without regard to case.
* Upper and lower case sequence are both fine.

**Annotation (GFF), only for gene-level analyses**
* Tab-separated, nine columns, 1-based inclusive coordinates, strand `+` or `-`.
* The identifier is read from the attribute `ID=` (change with `--tag`).
* `loci` uses every line (or only `--feature` lines); `ends` and `run --annotation` use
  **every line of the file**, so give them a file that contains one record per gene. Genes
  with the same start on one sequence overwrite each other in `ends`; the later record wins.

**Methylation table** (for [analyses starting from existing data](tutorial.md#analysis-starting-from-existing-methylation-data)): see [the tutorial](tutorial.md#analysis-starting-from-existing-methylation-data).

**bowtie index**: built by `dzmeth index` (or on first use). It is a bowtie 1 index of the reference
with C converted to T, containing both strands. For the 120-Mb *Arabidopsis* genome it took about 2.4 min and 0.5 GB.

### Output formats

All tables are tab-separated with a header line unless stated. Positions are 1-based.

| file | columns / content |
|---|---|
| `sites.tsv.gz` | `chrom pos strand context c t`, one row for every cytosine (on either strand) with at least one informative read. `strand` is `+` or `-` (the strand of the cytosine); `context` is `CG`, `CHG` or `CHH`; `c` = reads showing C (methylated), `t` = reads showing T (unmethylated). The methylation level is `c/(c+t)` and is not stored. |
| `windows_w<W>.tsv.gz` | `chrom start end context n c t` for windows that contain data. `n` = cytosines with data in the window, `c`, `t` = summed counts. The last window of a sequence ends at its last covered cytosine. |
| `loci/loci_<CTX>.tsv` | `chrom id start end context n c t` (`dzmeth loci` without `--context` pools all contexts and has no `context` column). `n` = cytosines with data in the gene; gene methylation is `c/(c+t)`. Genes without data are omitted. |
| `ends/<CTX>_5.ends.tsv`, `<CTX>_3.ends.tsv` | no header; one row per gene: gene `ID`, then one value per bin (100 bins by default): mean methylation of the cytosines in that bin of that gene, or `na`. Bins run from upstream to downstream. |
| `ends/<CTX>_5.average.tsv`, `<CTX>_3.average.tsv` | `bin mean std var ste numscores 25% 50% 75%`, one row per bin: statistics over the genes that have a value in that bin; `bin` is the start of the bin in bp relative to the gene end; `NA` and `numscores` = 0 for bins without data. These are the files to plot. |
| `call_summary.tsv` | alignment and calling counts (reads, unique/repeated/unaligned fragments by mismatch count, calls) |
| `bowtie_summary.tsv` | bowtie's own counts for the left and right fragments |
| `run.json`, `dzmeth.log` | parameters, versions, timings; log |
| legacy GFF (optional) | see [tutorial](tutorial.md#legacy-gff-export) |

### Default parameters

| option | default | meaning |
|---|---|---|
| `--read-size` | 76 | length of every read |
| `--left-splice` / `--right-splice` | `1 45` / `46 76` | the two read fragments that are aligned separately (1-based, inclusive) |
| `--mismatches` | 2 | mismatches allowed per fragment (bowtie `-v`) |
| `--max-hits` | 10 | fragments with more than this many equally good alignments are discarded as repeats |
| `--library-size` | 0 | extra distance tolerated between the two fragments of one read |
| `--trust-dash-2` | off | also keep the right fragment when the left one does not align |
| `--threads` | all cores | |
| `--window` (`run`), `--width` (`windows`) | 50 / 50 | window size in bp; `--step` defaults to the width |
| `--bin-width` | 100 | metagene bin size in bp |
| `--distance` | 5000 | metagene extent on each side of the gene end |
| `--stop-flag` | 6 | how neighbouring genes limit the region (0, 2 or 6) |
| `--stop-distance` | 1500 | used by stop flag 6 |
| `--tag` | `ID` | attribute that identifies a gene |
| `--temp-dir` | the output directory | where temporary files go (see [safety](#output-and-temporary-file-safety)) |

### Read lengths and limitations

* Reads are split into a left and a right fragment which are aligned independently with
  bowtie 1 (`-v 2 --best --strata -k 10 -m 10 --norc`). The default 76 nt reads use bases
  1–45 and 46–76. For other lengths set all three options. Examples that were run on the
  tutorial genome:

  | read length | options |
  |---|---|
  | 50 | `--read-size 50 --left-splice 1 30 --right-splice 31 50` |
  | 76 (default) | none |
  | 100 | `--read-size 100 --left-splice 1 60 --right-splice 61 100` |
  | 150 | `--read-size 150 --left-splice 1 75 --right-splice 76 150` |

  The fragments should be unique in your genome, so very short fragments (below about
  25 nt) in a large genome produce many repeats that are discarded. Only the 76-nt
  workflow has been compared with the original tools on a full genome (one *Arabidopsis*
  data set, see the [compatibility](#compatibility-with-the-perl-tools));
  other lengths run the same code but were tested on the small tutorial data only.
* **Single-end only.** Paired-end reads are not supported; analyse the first mate as single-end if you
  must, or use a paired-end tool.
* **Directional libraries only** (`--norc`): reads from the complementary (CTOT/CTOB) strands of
  a non-directional library are not aligned.
* **No random assignment of repeats.** A fragment with several equally good alignments is used
  only if its partner fragment resolves it; otherwise it is discarded. (By default the original
  `bs-seq.pl` places such reads at random; `dzmeth` never does.) Methylation in highly repetitive regions is
  therefore under-represented.
* Reads with a mismatch inside a fragment still align (up to `--mismatches`); a C that is
  a T because of a sequencing error counts as unmethylated. Cytosines whose read base is
  neither C nor T are not counted.
* Duplicate reads are not removed; do this beforehand if your protocol requires it.
* Positions without a covering read are absent from `sites.tsv.gz`, not zero.

---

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

**Orientation and strands.** Cytosines of both strands are used, one context at a time. Bins run from upstream to downstream in the direction of transcription, for `+` and `−` genes alike.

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

```text
dzlab-tidy DIRECTORY                      # dry run (default)
dzlab-tidy DIRECTORY --delete             # delete after confirmation (--yes skips the question)
```

* It handles directories written by `bs-seq.pl` only, and removes only recognised intermediates: the converted and
  aligned read files, the per-chromosome alignment GFFs and the per-context split of the single-cytosine files.
  The final results (`single-c/*.gff`, `.freq`, `.merged`, `windows/`, the log, the all-alignment table) are kept;
  `--include-alignment-gff` also removes the whole-genome alignment file.
* It refuses to act on incomplete, ambiguous or unrecognised directories, and on directories in which a file was modified in the last
  `--min-age` minutes (default 60, so a run that is still going is never touched; use `--min-age 0` for a run you know has finished).
* It never follows symbolic links, never touches files it does not recognise (including your FASTQ files and the reference), skips files
  replaced during the run, and records every deletion in `TIDY_LOG.tsv`. Running it again is safe.
* `bs-seq.pl` also writes the converted reference (`*.c2t`, `*.rc`, `*.ebwt`) next to the reference FASTA; `dzlab-tidy` does not remove
  those.

## Output and temporary-file safety

* **Results are never replaced silently.** `dzmeth call`, `run`, `windows`, `loci`, `ends`, `average`, `export-gff`, `index`
  and `scripts/plot_metagene.R` stop before doing any work if one of the files they would write already exists, and
  tell you which. `--overwrite` (for the R script: delete the file yourself) replaces files of the same name and
  never removes anything else. In a populated `--out-dir` that is not yet used by `dzmeth`, other files are left alone.
* **Temporary files** (the compressed bowtie output, about 0.7 GB for 40 million reads) are written
  to a private directory `dzmeth-tmp-XXXXXXXX` created inside `--temp-dir` (default: the output directory). Only that
  directory is removed, also if the run fails; `--temp-dir` may therefore point to a directory that holds other files. With
  `--keep-temp` it is kept and its path is logged. Put `--temp-dir` on fast local storage for big runs.
* An existing **index** is reused only if it was built from the same reference file (checked by SHA-256);
  otherwise `dzmeth` stops. Indexes built by other programs (for instance `bs-seq.pl`'s) have no such record; a warning is printed.
* The read length is checked, and a warning is printed if the annotation's sequence names do not occur in the data.
None of these checks changes a computed value.

## Tests

```sh
uv run pytest                 # all tests whose prerequisites are present
uv run pytest -m "not slow"   # without the real-data checks
```

The tests fall into three groups.

* **Self-contained** (no marker): they need this repository, the compiled core, the locked
  Python environment and bowtie 1, either on the `PATH` or named by `DZMETH_BOWTIE` and
  `DZMETH_BOWTIE_BUILD`. The synthetic data set is regenerated by
  `tests/generate_synthetic_bsseq_v1.py`, the tutorial data are in `examples/tutorial/`, and the
  documented commands of the README and tutorial are run by `scripts/verify_documentation.py`.
  Without bowtie these tests fail; they are not skipped.
* **`legacy`**: comparisons with the original Perl tools, which run inside the Apptainer image
  `environments/legacy_v1.sif` (or the file named by `DZLAB_LEGACY_SIF`). Build it with
  `apptainer build environments/legacy_v1.sif environments/legacy_v1.def`. The originals are
  exported from the tag `upstream-8ea06f1` (commit 8ea06f1e46426708ee3ca29f5e786a3fcec0aca0),
  which must be fetched with the repository (`git fetch --tags`); the patched tools are
  taken from `legacy/`. The stored outputs of the original pipeline on the synthetic data are in
  `tests/baseline/synthetic_legacy/`. These tests are skipped when the image is absent.
* **`realdata`**: checks on the *Arabidopsis* data sets of the compatibility study (the TAIR8
  reference, the SRA reads and the published GEO files). These data are not in the repository.
  They are located through `DZLAB_PROJECT_ROOT` (default: the directory that contains the
  repository, with `data/`, `environments/` and `results/` beside it), and the tests are
  skipped when they are absent. The expected checksums are in
  `tests/baseline/validation_assets.sha256`. Accessions and preparation steps are described on
  the `validation/zemach2013` branch.

`validation/zemach2013/fig6d.py` compares gene-end profiles computed by `dzmeth` with
profiles computed from published files. It checks the analysis steps only and does
not reconstruct the published counts.

## Licensing

**New implementation.** `dzmeth`, `dzlab-tidy`, the C core, the tests and the documentation added in this fork are
declared as GPL-3.0-or-later in `pyproject.toml`; the licence text is in `LICENSE`.

**Historical Perl components** (`legacy/`, and the tag `upstream-8ea06f1`). `LICENSE` is not applied to them. Their
copyright notices, which name Pedro Silva and, for some files, Toshiro Nishimura, are unchanged. The licence information
that the files themselves provide is:

* 71 scripts and modules state GNU GPL version 3 or (at the user's option) any later version.
* `legacy/DZLab-Tools/README` and `lib/DZLab/Tools.pm` state version 2 or any later version, whereas
  `legacy/DZLab-Tools/Build.PL` specifies `gpl3`.
* 61 scripts and modules contain no licence notice (the four tools that `dzmeth` reimplements, `bs-seq.pl`,
  `window_gff.pl`, `ends_analysis.pl` and `average_ends_new.pl`, are not among them). No licence for these files is
  established by the repository, and their authors have not been asked. This needs to be settled with the authors or the
  laboratory before these files are redistributed separately from this repository.

**Submodule.** `legacy/System-Wrapper` is a historical dependency of a few Perl scripts (for example
`run_parent_imprinting.pl`). Its server (`git://dzlab.pmb.berkeley.edu`) no longer exists, so the directory is
empty and the entry in `.gitmodules` is kept unchanged as a record. An ordinary `git clone` does not fetch it
(do not use `--recursive`), and neither installation of `dzmeth` and `dzlab-tidy` nor the documented workflows and the tests
need it.

**Image.** The Apptainer image contains only `dzmeth`, `dzlab-tidy`, the tutorial data and Debian's `bowtie` and `pigz`
packages, which keep their own licences (see `/usr/share/doc/*/copyright` in the image); it contains none of the Perl tools.
