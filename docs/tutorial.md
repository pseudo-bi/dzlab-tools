# Tutorial: from bisulfite reads to methylation profiles

This tutorial takes you through a complete analysis with the data in
[`examples/tutorial/`](../examples/tutorial/). Nothing needs to be downloaded, the whole
tutorial runs in under a minute, and you can compare the result with the methylation that was simulated.

Install the software as described in the [README](../README.md#installation), then work from the
repository directory with the environment active (`source .venv/bin/activate`). If bowtie is not on
your `PATH`, set `DZMETH_BOWTIE` and `DZMETH_BOWTIE_BUILD` (see [Apptainer](../README.md#apptainer-image)).
All results go to `results/tutorial/` (ignored by git). To repeat a step, choose another directory or delete
the old one yourself: `dzmeth` does not overwrite results.

## Using the Apptainer image

With the [image](../README.md#apptainer-image) no installation is needed. The tutorial data are in the
image under `/opt/dzmeth/examples/tutorial/`; results are written to the current directory, which Apptainer mounts.
Replace the `dzmeth run` command of Part 2 by

```text
IMG=dzlab-tools_v0.1.0_linux-x86_64.sif
apptainer exec $IMG dzmeth run \
    --reads /opt/dzmeth/examples/tutorial/reads.fastq.gz --reference /opt/dzmeth/examples/tutorial/reference.fa \
    --annotation /opt/dzmeth/examples/tutorial/genes.gff --out-dir results/tutorial --threads 4
apptainer exec $IMG cat /opt/dzmeth/scripts/plot_metagene.R > plot_metagene.R   # needs R on the host
Rscript plot_metagene.R --out results/tutorial/CG_metagene.png --tss "tutorial=results/tutorial/ends/CG_5.average.tsv" \
    --tts "tutorial=results/tutorial/ends/CG_3.average.tsv"
```

For your own files, bind their directory with `--bind /data:/data` if it is not below the current directory or home.

## Part 1. The data

| file | content |
|---|---|
| `reads.fastq.gz` | 26,000 single-end bisulfite reads of 76 nt (about 20-fold coverage), from both strands |
| `reference.fa` | two chromosomes: `chr1` (60 kb) and `chr2` (40 kb) |
| `genes.gff` | 18 genes, one line each (`ID=gene01` …) |
| `annotation.gff` | the same genes plus an `exon` line for each, to show how to select features |
| `truth.tsv` | the methylation that was simulated (never used by the tools) |
| `make_example_data.py` | regenerates all of the above (standard-library Python, seeded, identical every time) |

The simulation was designed to show typical features: CG methylation is high in gene bodies (70 %)
and low at the transcription start site (8 %, from 1,200 bp upstream to 250 bp inside the gene); CHG and CHH
methylation is higher upstream of genes than in them. It also contains a 600-bp repeat (so some reads cannot be
placed), a 450-bp gene, a gene nested inside another one on the opposite strand, and a gene that starts
1,800 bp from the chromosome end.

```bash
zcat examples/tutorial/reads.fastq.gz | head -4
head -4 examples/tutorial/genes.gff
cat examples/tutorial/truth.tsv
```

A FASTQ record is four lines. Every read has the same length, which `dzmeth` requires.

## Part 2. Align the reads and call methylation

```bash
dzmeth run \
    --reads      examples/tutorial/reads.fastq.gz \
    --reference  examples/tutorial/reference.fa \
    --annotation examples/tutorial/genes.gff \
    --out-dir    results/tutorial \
    --threads    4
```

The log shows the steps: bowtie index (built on first use), alignment of both read fragments, fragment
selection and counting, windows, genes and gene-end profiles.
Run `dzmeth run --help` to see every option and its default.

```bash
ls results/tutorial results/tutorial/ends results/tutorial/loci
```

If you run the command again it stops and lists the files it would have replaced.

## Part 3. What happened to the reads

```bash
cat results/tutorial/call_summary.tsv
```

Key lines (every fragment of a read is classified as `U` unique, `R` repeated or `NM` unaligned):

| key | value | meaning |
|---|---|---|
| `reads` | 26000 | reads in the FASTQ |
| `left_unique`, `right_unique` | 25725, 25712 | fragments with exactly one best alignment (`_0mm`, `_1mm`, `_2mm`: with 0, 1, 2 mismatches) |
| `left_repeat`, `right_repeat` | 269, 286 | fragments with several equally good alignments (the simulated repeat) |
| `pairs_U/U` | 25692 | reads whose two fragments are both unique and agree |
| `calls_C`, `calls_T` | 75021, 418023 | methylated and unmethylated base calls |
| `sites_CG`, `sites_CHG`, `sites_CHH` | 12686, 9475, 27857 | cytosines with data in each context |

Repeated fragments are used only if the other fragment of the read identifies the place; otherwise the read
is discarded. A few reads fail to align because of sequencing errors. `bowtie_summary.tsv` has bowtie's own counts.

The methylation of each cytosine is in `sites.tsv.gz`:

```bash
zcat results/tutorial/sites.tsv.gz | head -5
zcat results/tutorial/sites.tsv.gz | awk 'NR>1 {c[$4]+=$5; t[$4]+=$6} END {for (k in c) printf "%s overall methylation %.3f\n", k, c[k]/(c[k]+t[k])}'
```

Each row is a cytosine on one strand with its context and counts of C (methylated) and T (unmethylated) reads.
Overall methylation is about 0.39 (CG), 0.12 (CHG) and 0.06 (CHH).

## Part 4. Windows and genes

```bash
zcat results/tutorial/windows_w50.tsv.gz | head -4
head -4 results/tutorial/loci/loci_CG.tsv
```

`windows_w50.tsv.gz` has `n` cytosines and `c`, `t` counts for each 50-bp window and context.
`loci/loci_CG.tsv` has the same sums for each gene. To get the methylation level of each gene:

```bash
awk -F'\t' 'NR>1 {printf "%s\t%s\tn=%s\tmethylation=%.2f\n", $2, $5, $6, $7/($7+$8)}' \
    results/tutorial/loci/loci_CG.tsv
```

Most genes have CG methylation of 0.55–0.66: their body is 70 % methylated, but the first 250 bp are
not. The 450-bp `gene05` is lower (0.33) because most of it lies in that hypomethylated part.

## Part 5. Metagene profiles at the TSS and TTS

`dzmeth run` already wrote the profiles, for every context, in `results/tutorial/ends/`:

```bash
head -3 results/tutorial/ends/CG_5.ends.tsv | cut -f1-12
awk -F'\t' '$6 > 0 {printf "%s\t%.2f\tgenes=%s\n", $1, $2, $6}' results/tutorial/ends/CG_5.average.tsv | sed -n 1,3p
awk -F'\t' '$1==-1200 || $1==0 || $1==300 {print}' results/tutorial/ends/CG_5.average.tsv | cut -f1-6
```

* `CG_5.ends.tsv`: one row per gene, 100 bins from 5 kb upstream of the 5' end to 5 kb downstream (the bin
  size is 100 bp); `na` marks bins without data.
* `CG_5.average.tsv`: the average over genes for every bin (`mean`, `ste`, and `numscores` = how many genes have a value).

Plot them:

```bash
Rscript scripts/plot_metagene.R --out results/tutorial/CG_metagene.png \
    --title "CG methylation around genes (tutorial data)" \
    --tss "tutorial=results/tutorial/ends/CG_5.average.tsv" \
    --tts "tutorial=results/tutorial/ends/CG_3.average.tsv"
```

![CG metagene](tutorial_CG_metagene.png)

The profile recovers what was simulated: CG methylation of about 0.3 in the flanks drops to 0.08 from 1,200 bp
upstream of the TSS and rises to about 0.7 about 250 bp inside the gene; at the TTS (right panel) the gene body is
about 0.7 and drops to the lower level outside. The curves stop where fewer than five genes
contribute, as the plot hides bins with `numscores` below 5.

To compare contexts or samples, repeat `--tss` and `--tts`:

```bash
Rscript scripts/plot_metagene.R --out results/tutorial/contexts_TSS.png --ylim 0,1 \
    --tss "CG=results/tutorial/ends/CG_5.average.tsv" \
    --tss "CHG=results/tutorial/ends/CHG_5.average.tsv" \
    --tss "CHH=results/tutorial/ends/CHH_5.average.tsv"
```

### Short and overlapping genes

The region of each gene is limited by its neighbours and, depending on the stop flag, by
its own other end; the rules are in the
[technical reference](technical.md#gene-end-profiles). The tutorial data contain a
450-bp gene (`gene05`), a 1,074-bp gene (`gene01`) and a gene nested in another one
(`gene03` in `gene02`). Running the 5' profile with both flags shows the effect:

```bash
for flag in 6 2; do
  dzmeth ends results/tutorial/sites.tsv.gz --annotation examples/tutorial/genes.gff \
      --context CG --end 5 --stop-flag $flag --out results/tutorial/CG_5_flag$flag.ends.tsv
  echo "stop flag $flag: $(wc -l < results/tutorial/CG_5_flag$flag.ends.tsv) genes in the CG 5' profile"
done
```

With the default flag 6 the 5' profile contains 15 genes and with flag 2 it contains 17.

* `gene01` is a 1,074-bp `-` gene with its TSS at 2,873. It is shorter than the stop
  distance (1,500 bp), so with flag 6 its 5' region starts at 3,300 and the bins next to
  the TSS are `na`. It has data in 25 bins with flag 6 and in 40 bins with flag 2.
* The region of `gene05` (TSS at 15,054) is `chr1:12,920-14,003` with flag 6. It ends
  1,051 bp before the TSS and lies within the region of its neighbour `gene04`, so
  `gene05` is absent from the 5' profile. With flag 2 it has data in 5 bins.
* In the 5' profile `gene03` is absent with both flags and `gene02`
  is present only with flag 2. In the 3' profile `gene02` is present with both flags and
  `gene03` with neither.

Which flag is appropriate depends on the question. Whichever is chosen should be reported
with the results.

## Part 6. The components separately

`dzmeth run` combines the steps below. Each step is also a command of its own, which is useful for
your own data: to change a parameter without realigning, or to start from methylation data produced elsewhere.
The examples reuse the tutorial files and write below `results/`.

### FASTQ to methylation calls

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

`results/calls/sites.tsv.gz` is the starting point of the analyses below. The first run
also builds the bowtie index in `results/calls/index/` (about 2.4 min for the 120-Mb *Arabidopsis* genome).

### Window-based methylation analysis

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

### Gene-level methylation analysis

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

### TSS and TTS metagene profiles

`dzmeth ends` calculates the profile at the 5' end (`--end 5`, the TSS) or the 3' end
(`--end 3`, the TTS) of the genes. `--average` also writes the per-bin average used for plotting.
The definitions are in the [technical reference](technical.md#gene-end-profiles).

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

The plotting script (base R only; see `Rscript scripts/plot_metagene.R --help`) overlays several
samples or contexts when `--tss` / `--tts` are repeated:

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
still act as neighbours. Give `--context`; without it the cytosines of all three contexts are pooled.

### Analysis starting from existing methylation data

`windows`, `loci` and `ends` do not need FASTQ files or bowtie. They accept

* a **sites table** (tab-separated, header `chrom pos strand context c t`; 1-based
  positions; `context` is `CG`, `CHG` or `CHH`; `c` and `t` are the numbers of methylated and
  unmethylated reads; sorted by position within each chromosome), plain or gzipped, or
* (`loci` and `ends` only) a **legacy single-cytosine GFF** such as `bs-seq.pl` writes
  (`*.single-c-CG.gff.merged`), one context per file (give `--context` if its third column is not
  `CG`, `CHG` or `CHH`). The attribute column must contain `c=<n>; ... t=<n>`.

Tables with these columns from other pipelines can be used. For example, a Bismark `CX_report`
(`chrom pos strand count_methylated count_unmethylated context trinucleotide`; check the column
order of your Bismark version) is converted with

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

### Legacy GFF export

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
regression comparisons; see the [technical reference](technical.md).

## Part 7. Cleaning up old `bs-seq.pl` output with dzlab-tidy

`dzmeth` leaves no intermediate files, so nothing needs cleaning after the steps above. `dzlab-tidy` is for directories
produced by the original Perl pipeline `bs-seq.pl`, which can occupy tens of GB. To try it you need such a directory.
The Perl tools need their old environment, an Apptainer image that you build once from
[`environments/legacy_v1.def`](../environments/legacy_v1.def) (the commands below are for
that image; set `LEGACY_SIF` to its path). The Perl tools need `/1` at the end of read names, which the tutorial reads have.

```text
apptainer build legacy_v1.sif environments/legacy_v1.def
export LEGACY_SIF=$PWD/legacy_v1.sif
```

```bash perl-env
mkdir -p results/perl/data
cp examples/tutorial/reference.fa results/perl/data/
zcat examples/tutorial/reads.fastq.gz > results/perl/data/reads.fastq
REPO=$PWD
( cd results/perl && apptainer exec --cleanenv --bind "$REPO:$REPO" --pwd "$REPO/results/perl" "$LEGACY_SIF" \
    env PATH="$REPO/legacy:/usr/local/bin:/usr/bin:/bin" \
    perl -S bs-seq.pl --left-read data/reads.fastq --right-read data/reads.fastq \
      --reference data/reference.fa --base-name WT --read-size 76 --library-size 0 --mismatches 2 \
      --organism tutorial --left-splice 1 45 --right-splice 46 76 --single-ends 1 \
      --trust-dash-2 0 --random-assign 0 --max-hits 10 --out-directory out > bsseq.log 2>&1 )
du -sh results/perl/out
```

The output directory is about 34 MB for these 26,000 reads (about 45 GB for 40 million). Now look at what
`dzlab-tidy` would remove. **This is a dry run; nothing is changed.**

```bash perl-env
dzlab-tidy results/perl/out --min-age 0
```

`--min-age 0` is needed here because the files are only seconds old (by default `dzlab-tidy` refuses to delete
anything modified within the last 60 minutes). The report lists the intermediate files (converted reads, bowtie output, per-chromosome
alignment GFFs, per-context split files) and the final results it keeps. Remove them:

```bash perl-env
dzlab-tidy results/perl/out --min-age 0 --delete --yes
du -sh results/perl/out
ls results/perl/out results/perl/out/single-c | head -12
cat results/perl/out/TIDY_LOG.tsv | head -3
```

(Without `--yes` it asks for confirmation.) The final results remain, and `TIDY_LOG.tsv` lists every deleted file.
Your FASTQ, the reference and anything it does not recognise are never touched.

## Part 8. Reusing the index, and what protects your results

```bash
dzmeth index examples/tutorial/reference.fa --out-dir results/tutorial_index
dzmeth run --reads examples/tutorial/reads.fastq.gz --reference examples/tutorial/reference.fa \
    --index results/tutorial_index/reference.fa.c2t --out-dir results/tutorial_reuse --threads 4
```

The second command does not build an index. Now the safety rules (see the
[technical reference](technical.md#output-and-temporary-file-safety)): repeating a command stops with an
explanation and changes nothing.

```bash
dzmeth run --reads examples/tutorial/reads.fastq.gz --reference examples/tutorial/reference.fa \
    --index results/tutorial_index/reference.fa.c2t --out-dir results/tutorial_reuse --threads 4 \
    || echo "stopped: existing results are protected (exit status $?)"
```

Temporary files go into a private subdirectory of `--temp-dir` that is removed afterwards, so even a directory
with other files in it is safe to use:

```bash
mkdir -p results/scratch && echo "keep me" > results/scratch/notes.txt
dzmeth run --reads examples/tutorial/reads.fastq.gz --reference examples/tutorial/reference.fa \
    --index results/tutorial_index/reference.fa.c2t --out-dir results/tutorial_scratch \
    --temp-dir results/scratch --threads 4
ls results/scratch
cat results/scratch/notes.txt
```

## Where to go next

* Replace the tutorial files with your reads, reference and annotation and use the options in the
  [technical reference](technical.md#default-parameters). Reads of another length need `--read-size`, `--left-splice` and `--right-splice`.
* Check `call_summary.tsv` for every sample: the fraction of unique reads, and the conversion rate (methylation of
  an unmethylated spike-in, such as chloroplast or lambda, should be close to 0).
* Technical details, benchmarks and the differences from the original Perl tools are in
  [`docs/technical.md`](technical.md).
