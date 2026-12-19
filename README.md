# DZLab Tools

Tools of the Zilberman lab for **bisulfite-sequencing (BS-seq) methylation analysis**.

* **`dzmeth`**: from single-end bisulfite FASTQ files to per-cytosine methylation calls,
  fixed-window and per-gene methylation, and TSS/TTS metagene profiles, in one command.
  It computes what the original Perl workflow (`bs-seq.pl`, `window_gff.pl`,
  `ends_analysis.pl`, ...) computes, 30 times faster and with 37 times less disk.
* **`dzlab-tidy`**: safely removes the large intermediate files that the original
  `bs-seq.pl` leaves behind.
* The original Perl tools (with fixes) are still in this repository, but you do not need
  them to analyse your data.

You do **not** need to know the Perl tools. This page is the user guide.
A hands-on walk-through with a small built-in data set is in
[`docs/tutorial.md`](docs/tutorial.md).

**What it can and cannot do, in short**

| | |
|---|---|
| supported | single-end, directional (Illumina-style) bisulfite reads of one fixed length, plain or gzipped FASTQ |
| not supported | paired-end reads, non-directional or PBAT libraries, reads of mixed lengths, other aligners than bowtie 1, base-quality filtering |
| species | any genome (you provide the FASTA and, for gene-level analyses, a GFF) |
| platform | Linux |

Contents: [Installation](#installation) ·
[Quick start](#quick-start) ·
[Examples](#examples) ·
[Input requirements](#input-requirements) ·
[Output formats](#output-formats) ·
[Default parameters](#default-parameters) ·
[Read lengths and limitations](#read-lengths-and-limitations) ·
[How the metagene profile is calculated](#how-the-metagene-profile-is-calculated) ·
[Windows and gene-level methylation](#how-windows-and-gene-level-methylation-are-calculated) ·
[Output safety](#output-directory-and-temporary-file-safety) ·
[dzlab-tidy](#safe-cleanup-with-dzlab-tidy) ·
[Tests](#tests) ·
[Further documentation](#further-documentation)

---

## Installation

### Requirements

| needed | for | how to get it (Debian/Ubuntu) |
|---|---|---|
| Linux, x86-64 | everything | |
| a C compiler, `make`, zlib headers | the compiled core `dzmeth-bscall` | `sudo apt install build-essential zlib1g-dev` |
| [uv](https://docs.astral.sh/uv/) | the locked Python 3.12 environment (numpy, pandas) | `curl -LsSf https://astral.sh/uv/install.sh \| sh` |
| **bowtie 1** (1.x; tested with 1.3.1) | alignment | `sudo apt install bowtie` or `conda install -c bioconda bowtie` |
| `pigz` (optional) | faster compression | `sudo apt install pigz` |
| R (optional) | the plotting script (base R only, no packages) | `sudo apt install r-base-core` |

Bowtie **1** is required (`bowtie`, `bowtie-build`), not bowtie 2.

### Install from a fresh clone

The software is on the `development` branch.

```text
git clone --branch development https://github.com/pseudo-bi/dzlab-tools.git
cd dzlab-tools
make -C csrc               # builds build/dzmeth-bscall (about 1 s)
uv sync                    # creates .venv from uv.lock (Python 3.12, numpy, pandas)
source .venv/bin/activate  # puts dzmeth and dzlab-tidy on your PATH
dzmeth --version
```

Every example below assumes that you are in the repository directory with the
environment activated. (Without activating, put `uv run` in front of `dzmeth`,
`dzlab-tidy` and `pytest`.)

### If bowtie is not on your PATH

`dzmeth` looks for `bowtie` and `bowtie-build` on the `PATH`. Otherwise give it the full
command line, which can start a container:

```text
export DZMETH_BOWTIE="apptainer exec --bind $PWD:$PWD my_image.sif bowtie"
export DZMETH_BOWTIE_BUILD="apptainer exec --bind $PWD:$PWD my_image.sif bowtie-build"
```

### All-in-one container (optional)

[`environments/modern_v1.def`](environments/modern_v1.def) is an
[Apptainer](https://apptainer.org/) definition that contains bowtie, pigz, the compiled core
and the locked Python environment:

```text
apptainer build modern_v1.sif environments/modern_v1.def
apptainer run --bind "$PWD:$PWD" --pwd "$PWD" modern_v1.sif run --reads ... --reference ... --out-dir ...
```

---

## Quick start

This analyses the small data set in [`examples/tutorial/`](examples/tutorial/) (a 100-kb
two-chromosome genome, 18 genes and 26,000 simulated 76-nt reads; no download needed).
It takes a few seconds.

```bash
dzmeth run \
    --reads      examples/tutorial/reads.fastq.gz \
    --reference  examples/tutorial/reference.fa \
    --annotation examples/tutorial/genes.gff \
    --out-dir    results/quickstart \
    --threads    4
```

```bash
Rscript scripts/plot_metagene.R --out results/quickstart/CG_metagene.png \
    --title "CG methylation around genes" \
    --tss "tutorial=results/quickstart/ends/CG_5.average.tsv" \
    --tts "tutorial=results/quickstart/ends/CG_3.average.tsv"
```

You now have, in `results/quickstart/`:

| file | what it is |
|---|---|
| `sites.tsv.gz` | methylation counts for every covered cytosine |
| `windows_w50.tsv.gz` | methylation in 50-bp windows |
| `loci/loci_CG.tsv` (and `CHG`, `CHH`) | methylation per gene |
| `ends/CG_5.average.tsv`, `ends/CG_3.average.tsv` (and `CHG`, `CHH`) | metagene profiles at the TSS and TTS |
| `CG_metagene.png` | the plot |
| `call_summary.tsv`, `bowtie_summary.tsv`, `run.json`, `dzmeth.log` | alignment statistics, parameters, log |

For your own data, replace the three input files (and add `--read-size` if your reads are
not 76 nt, see [Read lengths](#read-lengths-and-limitations)).
`--threads` defaults to the number of CPU cores. `dzmeth run --help` lists all options.

> `dzmeth` never replaces existing results. Running the same command again stops with a
> message; choose a new `--out-dir` or add `--overwrite`.

---

## Examples

All examples use the tutorial data and write below `results/`.
Replace the file names with your own.

### 1. FASTQ to methylation calls

`dzmeth call` aligns the reads and counts methylated (C) and unmethylated (T) reads at every
cytosine. Several FASTQ files (plain or `.gz`) may be given after `--reads`.

```bash
dzmeth call \
    --reads     examples/tutorial/reads.fastq.gz \
    --reference examples/tutorial/reference.fa \
    --out-dir   results/calls \
    --threads   4
zcat results/calls/sites.tsv.gz | head -4
cat results/calls/call_summary.tsv | head -8
```

`results/calls/sites.tsv.gz` is the starting point of all later analyses. The first run
also builds the bowtie index in `results/calls/index/` (a few minutes for a plant genome).

### 2. Reusing a reference index

The index only depends on the reference. Build it once, then pass it with `--index` to
`call` or `run` for every sample:

```bash
dzmeth index examples/tutorial/reference.fa --out-dir results/index
dzmeth call \
    --reads     examples/tutorial/reads.fastq.gz \
    --reference examples/tutorial/reference.fa \
    --index     results/index/reference.fa.c2t \
    --out-dir   results/calls_reused \
    --threads   4
```

`dzmeth index` prints the index prefix (`<out-dir>/<reference file name>.c2t`). The index
records which reference it was built from, and `dzmeth` refuses to use it with a different file
of the same name. Alternatively, `--index-dir DIR` builds the index in `DIR` the first time and
finds it there afterwards.

### 3. Window-based methylation analysis

```bash
dzmeth windows results/calls/sites.tsv.gz --width 200 --out results/windows_w200.tsv.gz
zcat results/windows_w200.tsv.gz | head -4
```

Use `--step` for overlapping (sliding) windows, e.g. `--width 200 --step 50`.
Methylation of a window is `c / (c + t)`; compute it from the table, for example:

```bash
zcat results/windows_w200.tsv.gz | awk -F'\t' 'NR>1 && $4=="CG" && $7+$6>0 {printf "%s\t%d\t%d\t%.3f\n",$1,$2,$3,$6/($6+$7)}' | head -3
```

(`dzmeth run` writes the same table for 50-bp windows; change it with `--window`.)

### 4. Gene-level methylation analysis

```bash
dzmeth loci results/calls/sites.tsv.gz \
    --annotation examples/tutorial/genes.gff --context CG \
    --out results/genes_CG.tsv
head -4 results/genes_CG.tsv
```

For all three contexts at once, use `dzmeth run --annotation GENES.gff` (files
`loci/loci_CG.tsv`, `loci_CHG.tsv`, `loci_CHH.tsv`). If your annotation also has exons,
mRNAs, etc., either select a feature type with `--feature gene` (only for `dzmeth loci`) or
create a genes-only file first, which is required for `dzmeth run` and `dzmeth ends`:

```bash
awk -F'\t' '/^#/ || $3=="gene"' examples/tutorial/annotation.gff > results/genes_only.gff
```

### 5. TSS and TTS metagene profiles

`dzmeth ends` calculates the profile at the 5' end (`--end 5`, the TSS) or the 3' end
(`--end 3`, the TTS) of the genes. `--average` also writes the per-bin average used for plotting.
[How it is calculated](#how-the-metagene-profile-is-calculated) is explained below.

```bash
mkdir -p results/metagene
for ctx in CG CHG CHH; do
  for end in 5 3; do
    dzmeth ends results/calls/sites.tsv.gz \
        --annotation examples/tutorial/genes.gff --context $ctx --end $end \
        --out     results/metagene/${ctx}_${end}.ends.tsv \
        --average results/metagene/${ctx}_${end}.average.tsv
  done
done
```

Plot it (generic R script, base R only; see `Rscript scripts/plot_metagene.R --help`).
Several samples or contexts can be overlaid by repeating `--tss` / `--tts`:

```bash
Rscript scripts/plot_metagene.R --out results/metagene/contexts_TSS_TTS.png \
    --title "Methylation around genes" --ylab "Mean methylation" \
    --tss "CG=results/metagene/CG_5.average.tsv"  --tts "CG=results/metagene/CG_3.average.tsv" \
    --tss "CHG=results/metagene/CHG_5.average.tsv" --tts "CHG=results/metagene/CHG_3.average.tsv" \
    --tss "CHH=results/metagene/CHH_5.average.tsv" --tts "CHH=results/metagene/CHH_3.average.tsv"
```

Useful options: `--distance 3000` (default 5000) and `--bin-width 50` (default 100) change the
extent and resolution; `--stop-flag` and `--stop-distance` control how neighbouring genes limit a gene's region;
`--genes LIST.txt` reports (and averages) only the listed gene identifiers (one per line) while the other genes
still act as neighbours. **Always give `--context`**: without it the cytosines of all three contexts are pooled.

### 6. Analysis starting from existing methylation data

`windows`, `loci` and `ends` do not need FASTQ files or bowtie. They accept

* a **sites table** (tab-separated, header `chrom pos strand context c t`; 1-based
  positions; `context` is `CG`, `CHG` or `CHH`; `c` and `t` are the numbers of methylated and
  unmethylated reads; sorted by position within each chromosome), plain or gzipped, or
* (`loci` and `ends` only) a **legacy single-cytosine GFF** such as `bs-seq.pl` writes
  (`*.single-c-CG.gff.merged`), one context per file (give `--context` if its third column is not
  `CG`, `CHG` or `CHH`). The attribute column must contain `c=<n>; ... t=<n>`.

Example: a table with these columns from any other pipeline. A Bismark `CX_report`
(`chrom pos strand count_methylated count_unmethylated context trinucleotide`) is converted with

```text
{ printf 'chrom\tpos\tstrand\tcontext\tc\tt\n'
  zcat sample.CX_report.txt.gz | awk -F'\t' -v OFS='\t' '$4+$5>0 {print $1,$2,$3,$6,$4,$5}' | sort -t$'\t' -k1,1 -k2,2n
} | gzip > sites.tsv.gz
```

and then used exactly like `results/calls/sites.tsv.gz` above:

```bash
dzmeth windows results/calls/sites.tsv.gz --width 500 --out results/existing_windows.tsv.gz
dzmeth loci    results/calls/sites.tsv.gz --annotation examples/tutorial/genes.gff --out results/existing_loci.tsv
dzmeth ends    results/calls/sites.tsv.gz --annotation examples/tutorial/genes.gff --context CG --end 5 \
    --out results/existing_CG_5.ends.tsv --average results/existing_CG_5.average.tsv
```

Chromosome names in the data and the annotation must agree (case does not matter);
`dzmeth` prints a warning when they do not.

### 7. Legacy GFF export

To feed older DZLab scripts or genome browsers, write the files `bs-seq.pl` produces
(GFF3-like lines, score = `c/(c+t)`, attributes `c=..; n=..; t=..`):

```bash
dzmeth export-gff results/calls/sites.tsv.gz --out-dir results/legacy_single_c --base-name sample
dzmeth windows results/calls/sites.tsv.gz --width 50 --out results/windows_w50.tsv.gz \
    --legacy-gff-dir results/legacy_windows --base-name sample
dzmeth loci results/calls/sites.tsv.gz --annotation examples/tutorial/genes.gff --context CG \
    --legacy-gff --out results/legacy_genes_CG.gff
ls results/legacy_single_c results/legacy_windows
head -2 results/legacy_single_c/sample-chr1.single-c-CG.gff.merged
```

`dzmeth run --legacy-gff` writes them under `legacy_gff/` in the run directory
(this takes a lot of disk space on a real genome, about 2.5 GB for 40 million reads).
The separate `--legacy` flag reproduces the old tools' historical errors and is only for
regression comparisons; see the [technical reference](docs/modern/README.md).

### 8. Safe cleanup with dzlab-tidy

`dzlab-tidy` is for directories written by the old `bs-seq.pl` (`--out-directory`),
which keeps tens of GB of intermediate files. `dzmeth` itself leaves no intermediate files.
A complete example, including how to create such a directory from the tutorial data, is in
[`docs/tutorial.md`](docs/tutorial.md#part-6-cleaning-up-old-bs-seqpl-output-with-dzlab-tidy).
Summary:

```text
dzlab-tidy results/old_run               # dry run: lists what would be removed and why (nothing is changed)
dzlab-tidy results/old_run --delete      # asks for confirmation before deleting
```

See [Safe cleanup](#safe-cleanup-with-dzlab-tidy) below for its safety rules.

---

## Input requirements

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

**Methylation table** (for [analyses starting from existing data](#6-analysis-starting-from-existing-methylation-data)): see above.

**bowtie index**: built by `dzmeth index` (or on first use). It is a bowtie 1 index of the reference
with C converted to T, containing both strands. For the 120-Mb *Arabidopsis* genome it takes about 2.4 min and 0.5 GB.

## Output formats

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
| legacy GFF (optional) | see [example 7](#7-legacy-gff-export) |

## Default parameters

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
| `--temp-dir` | the output directory | where temporary files go (see [safety](#output-directory-and-temporary-file-safety)) |

## Read lengths and limitations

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
  workflow has been validated against the original tools on a full genome; other lengths
  run the same code but have only been tested on small data.
* **Single-end only.** Paired-end reads are not supported; analyse the first mate as single-end if you
  must, or use a paired-end tool.
* **Directional libraries only** (`--norc`): reads from the complementary (CTOT/CTOB) strands of
  a non-directional library are not aligned.
* **No random assignment of repeats.** A fragment with several equally good alignments is used
  only if its partner fragment resolves it; otherwise it is discarded. (The original `bs-seq.pl`
  can place such reads at random; `dzmeth` never does.) Methylation in highly repetitive regions is
  therefore under-represented.
* Reads with a mismatch inside a fragment still align (up to `--mismatches`); a C that is
  a T because of a sequencing error counts as unmethylated. Cytosines whose read base is
  neither C nor T are not counted.
* Duplicate reads are not removed; do this beforehand if your protocol requires it.
* Positions without a covering read are absent from `sites.tsv.gz`, not zero.

---

## How the metagene profile is calculated

`dzmeth ends` (and the `ends/` files of `dzmeth run`) follow the original `ends_analysis.pl` and
`average_ends_new.pl`, with the same definitions. Everything below was checked against the
original programs and with hand-made examples.

**1. Anchor and flanks.** For every gene the *anchor* is its 5' end (`--end 5`: the start of
a `+` gene, the end of a `-` gene) or its 3' end (`--end 3`: the end of a `+` gene, the start of a `-` gene).
The profile covers `--distance` bp (default 5,000) on each side of the anchor, so the maximum
region is `[anchor − 5000, anchor + 5000]`, limited to positions ≥ 0.

**2. Neighbouring genes limit the region (stop flags).** Genes on a sequence are sorted by
start. Let *P* be the previous gene and *N* the next gene in that order, *S* = `--stop-distance`,
*D* = `--distance`. The region of gene *G* is:

| stop flag | anchor at the left end of G (`+` gene 5', `-` gene 3') | anchor at the right end of G (`-` gene 5', `+` gene 3') |
|---|---|---|
| `0` | anchor ± D | anchor ± D |
| `2` | `[max(P.end, anchor−D), min(G.end, N.start, anchor+D)]` | `[max(G.start, P.end, anchor−D), min(N.start, anchor+D)]` |
| `6` (default) | `[max(P.end, anchor−D), min(G.end − S, N.start, anchor+D)]` | `[max(G.start + S, P.end, anchor−D), min(N.start, anchor+D)]` |

In words: with flag 2 the region stops at the neighbouring genes and at the other end of the
gene itself. Flag 6 additionally stops *S* bp **before** the other end of the gene, so
that the 5' profile and the 3' profile of one gene do not use the same bases. Flag 0 takes no
account of neighbours. A region whose start is after its end is dropped; the gene is then
missing from that profile.

**3. Strand orientation.** Cytosines of both strands are used, one context at a time. Bin 0 is
placed so that profiles of `+` and `-` genes read **from upstream to downstream** in the
direction of transcription: for the 5' end the bins run from outside the gene (negative) into the gene (positive); for the 3' end
from inside the gene (negative) to outside the gene (positive). `-` genes are reversed
before the output is written.

**4. Bins.** There are `2 × int(D / bin-width)` bins (100 by default), numbered
`−50 … 49`; the `average.tsv` files label each bin by its first position, `−5000, −4900, …, 4900`.
For a `+` gene, a cytosine at `x` bp from the anchor (negative = upstream) falls into bin
`int((x + 5000)/100) − 50`, i.e. bin 0 covers 0–99 bp from the anchor. Because the original program
bins by genomic coordinate and then flips minus-strand genes, the anchor base itself is the first
base of bin 0 for `+` genes but the last base of bin −1 for `-` genes. This is a 1-bp difference at a bin boundary
(irrelevant for 100-bp bins, noticeable only with `--bin-width 1`).

**5. Value of a gene in a bin.** The **unweighted mean of `c/(c+t)` over the cytosines of
that gene in that bin**. Every covered cytosine counts once, whatever its coverage
(a cytosine with 2 reads weighs as much as one with 200). This is a mean of per-site
methylation levels, not the pooled `sum(c) / sum(c + t)` used for `loci` and `windows`.
Each cytosine is assigned to at most one gene.

**6. Missing values.** A bin without any covered cytosine is `na` in the gene's row. Genes
without any covered cytosine in their region do not appear in the file; a gene can appear with
only `na`. In `average.tsv` a bin is averaged over the genes that have a value there; `numscores`
is that number of genes, and a bin with none is `NA` with `numscores` 0. **Always look at `numscores`:** it
falls towards the edges of the profile because regions get shorter. The plotting script hides
bins with fewer than `--min-genes` (default 5) genes.

**7. Average across genes.** Each gene counts equally (a mean of gene means). `std` and `var` use
the denominator *n − 1*, `ste = std/√n`; `25%`, `50%` and `75%` are the sorted values at
positions `int(n/4)`, `int(n/2)` and `int(3n/4)` (no interpolation).

**8. Short genes.** With the default flag 6 the region ends *S* = 1,500 bp before the other end of the gene. A
gene shorter than that has a region that stops **before reaching its own anchor** (5' end of a `+` gene)
or begins **after it** (5' end of a `-` gene), so the bins next to the anchor are `na` for that gene and only
the more distant flank is used. In the tutorial data the 1,074-bp `gene01` (a `-` gene whose TSS is at 2,873) has a 5' region
that starts at 3,300 and has data in 25 bins with flag 6, but in 40 bins with `--stop-flag 2`. The 450-bp `gene05` has a 5' region
`chr1:12,920–14,003` that ends 1,051 bp before its TSS (15,054); with flag 6 it does not even appear in the CG 5' profile
(its region lies inside that of its neighbour `gene04`, see 9) and with flag 2 it has data in 5 bins.
Use `--stop-flag 2` (stop only at the gene's other end) or a smaller `--stop-distance` to include short genes.

**9. Overlapping and nested genes.** Neighbours are defined by start order, not by overlap. A gene nested in another
one therefore gets a region limited by its host as previous gene, and the host's region is cut at the nested gene's start.
Regions that become empty are dropped (the tutorial's nested `gene03` and its host `gene02` are both missing from the 5'
profile with flag 6, and present but truncated in the 3' profile). If two regions
still overlap (for example two genes whose 5' ends face each other), a cytosine is assigned to just
one of them (the one that the binary search over regions sorted by start finds first), so it is counted for one gene only. Genes that start at exactly the same
position on one sequence overwrite each other (the last one in the file is kept).

**10. Chromosome ends.** The left limit is clipped at position 0; the right limit is not clipped, but there
are no cytosines beyond the end of the sequence, so those bins are `na`.

## How windows and gene-level methylation are calculated

* **Windows** (`dzmeth windows`, `run`): per sequence and context, windows start at 1, 1+step, 1+2·step, …
  and cover `width` bp; the last window ends at the last covered cytosine. Cytosines of both strands are
  pooled; `c` and `t` are summed. Methylation of a window is `sum(c) / sum(c + t)`, which weights each cytosine by its coverage.
* **Genes** (`dzmeth loci`, `run --annotation`): the same sums over the whole `start–end` of each gene (all
  ranges of a gene with several records; identical ranges once). Methylation = `c / (c + t)`.

## Output directory and temporary file safety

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

## Safe cleanup with dzlab-tidy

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

## Tests

```text
pytest -m "not slow"     # a few minutes
pytest                   # complete suite, with the real-data checks when their data are present
```

Most tests need bowtie 1; the tests that compare with the original Perl tools also need the Apptainer image
`environments/legacy_v1.sif` (built from `environments/legacy_v1.def`). See the
[technical reference](docs/modern/README.md#tests) for where the test data are expected. The tests that
only need bowtie use the `DZMETH_BOWTIE` / `DZMETH_BOWTIE_BUILD` variables described above.

## Further documentation

* [`docs/tutorial.md`](docs/tutorial.md): step-by-step tutorial with the example data and explained outputs.
* [`examples/tutorial/`](examples/tutorial/): the tutorial data and the script that generates them.
* [`docs/modern/README.md`](docs/modern/README.md): technical reference: how `dzmeth` is built, legacy and corrected modes,
  the fixes made to the original Perl tools, benchmarks, storage.
* The original, unchanged Perl code is on branch `master` and under the tag `upstream-8ea06f1`.
* The forensic reconstruction of the published Zemach et al. 2013 data is on the separate branch
  `validation/zemach2013`. It is not needed to use the software.

## Acknowledgment

AI-assisted development tools, including Claude Code and ChatGPT, were used during implementation, testing,
and validation.
