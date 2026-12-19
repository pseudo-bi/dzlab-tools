# Tutorial: from bisulfite reads to methylation profiles

This tutorial takes you through a complete analysis with the data in
[`examples/tutorial/`](../examples/tutorial/). Nothing needs to be downloaded, the whole
tutorial runs in under a minute, and you can compare the result with the methylation that was simulated.

Do the installation in the [README](../README.md#installation) first, then work from the
repository directory with the environment active (`source .venv/bin/activate`). If bowtie is not on
your `PATH`, set `DZMETH_BOWTIE` and `DZMETH_BOWTIE_BUILD` as described there.
All results go to `results/tutorial/` (ignored by git). To repeat a step, choose another directory or delete
the old one yourself: `dzmeth` does not overwrite results.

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

![CG metagene](images/tutorial_CG_metagene.png)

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
[technical reference](modern/README.md#gene-end-profiles). The tutorial data contain a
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

## Part 6. Cleaning up old `bs-seq.pl` output with dzlab-tidy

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
    env PATH="$REPO:/usr/local/bin:/usr/bin:/bin" \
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

## Part 7. Reusing the index, and what protects your results

```bash
dzmeth index examples/tutorial/reference.fa --out-dir results/tutorial_index
dzmeth run --reads examples/tutorial/reads.fastq.gz --reference examples/tutorial/reference.fa \
    --index results/tutorial_index/reference.fa.c2t --out-dir results/tutorial_reuse --threads 4
```

The second command does not build an index. Now the safety rules (see the
[README](../README.md#output-directory-and-temporary-file-safety)): repeating a command stops with an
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
  [README](../README.md#default-parameters). Reads of another length need `--read-size`, `--left-splice` and `--right-splice`.
* Check `call_summary.tsv` for every sample: the fraction of unique reads, and the conversion rate (methylation of
  an unmethylated spike-in, such as chloroplast or lambda, should be close to 0).
* Technical details, benchmarks and the differences from the original Perl tools are in
  [`docs/modern/README.md`](modern/README.md).
