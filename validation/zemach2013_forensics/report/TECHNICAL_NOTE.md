# Reconstruction of the processing of the published wild-type root bisulfite data (GSM1014124)

Technical note. The analysis concerns the data set published with Zemach et al. (2013) and is
specific to it. It is not part of `dzmeth`. The scripts are in the parent directory, and
this directory holds the summary tables cited below. The full intermediate results (about 170 GB) are not part of the repository.

## 1. Summary

The single-cytosine counts published in GEO sample GSM1014124 (wild-type roots, three context files)
could be reproduced to within 0.02 % of the total counts, and for 90 % of individual sites, with the
original DZLab pipeline (`bs-seq.pl`: bowtie, `correlatePairedEnds.pl`, `countMethylation.pl`)
under three conditions that an earlier reconstruction (`bs-seq.pl -rnd 0 -mh 10`, TAIR8 chromosomes
1–5) did not use. Exact agreement of every site was not reached and, for the reason given in
section 6, probably cannot be reached from the available information.

| code | observation or inference | main evidence |
|---|---|---|
| M1 | Reads with several equally good alignments were assigned at random (`bs-seq.pl` default `-rnd 1`, `correlatePairedEnds.pl -a 1`). | CG C ratio (published / reconstruction) 1.306 → 0.993 and published-only CG sites 75,171 → 9,816 when random assignment is switched on (E00 → E01). |
| M2 | The chloroplast and mitochondrial genomes were part of the reference (TAIR8 chr1–5, chrC, chrM). | CG T ratio 0.964 → 1.000 (E01 → E02). In 100-kb bins of chr2 at 3.2–3.5 Mb (a mitochondrial insertion in the nuclear genome) the CG C ratio of the run without organelles is 0.54–0.67, and 1.00 once chrM is added. |
| M3 | The two sequencing runs were processed separately and their counts summed, and the chr1 CHH result of run SRR578936 ends at position 24,376,078. | Published chr1 CHH counts equal the sum of both runs up to 24,376,078 and run SRR578937 alone from 24,376,091 to the end of the chromosome. No other chromosome, context or run shows this. |
| M4 | Part of the remaining differences cannot be recovered: the original random choices and the order of bowtie's reported alignments are unknown. | No 32-bit seed reproduces the inferred published choices; ties between equally good placements in single-end reads (1.56 million reads) depend on bowtie's output order. |

Section 2 gives the data and methods, section 3 the observations, section 4 the hypotheses
and their outcomes, section 5 the gene-end profiles, and section 6 the remaining uncertainties.

## 2. Data and methods

### 2.1 Data

* **Reads.** SRR578936 (17,537,367 reads) and SRR578937 (24,144,173 reads), both from experiment
  SRX190991; single-end, 76 nt, untrimmed; 41,681,540 reads in total. The MD5 sums of the two
  downloaded files equal the `fastq_md5` values of the European Nucleotide Archive. The legacy
  input (reads renamed `@SRRxxxxxx_NNNNNNNNN/1`) has sequence and quality lines identical to the
  concatenation of the two files (MD5 of these lines: 88bbb4ba…).
* **Reference.** TAIR8 chromosomes 1–5 (`tair8.at.chromosomes.fas`, identical to the sequences from the TAIR FTP
  archive of 2008), plus chrC (154,478 bp; MD5 of the sequence 23eeba58…) and chrM (366,924 bp;
  MD5 41eb7f2a…) from the same archive. The README of the archive lists chr1–5, chrC and chrM
  as the TAIR8 assembly.
* **Published files.** `GSM1014124_wt_roots_bs-seq_{CG,CHG,CHH}_single-c.gff.gz`, used unmodified.
  All 39,027,963 published sites lie on a C (plus strand) or G (minus strand) of TAIR8 chr1–5 in
  the stated context (0 mismatches; `refcheck.py`).

### 2.2 Pipeline and experiments

All reconstructions ran the upstream Perl tools (tag `upstream-8ea06f1`) with bowtie 1.3.1 in the
container `environments/legacy_v1.sif`. Bowtie was called as `-f -B 1 -v 2 --best --strata -k 10 -m 10 --norc`,
after the read trimming of `bs-seq.pl`, followed by `parse_bowtie.pl`,
`correlatePairedEnds.pl -t 0 -d 0 -s 76 -2 0 -1 1 -m 10 -a {0,1}` and `countMethylation.pl`, run
per sequencing run and chromosome. Where random assignment was on, `rand` was seeded explicitly
(`-MSeedRand`) so that runs are repeatable; the original is unseeded. The per-site sums of the two runs
form the site table.

Experiments (full results in `experiments.tsv`; alignment-only runs, seed searches and
other analyses in `experiments_supplementary.tsv`). Ratios are published / reconstruction
for the total number of C or T calls, before the correction for M3. "Exact" is the fraction of CG
sites of the union of both site sets with identical C and T counts.

| id | reference | bowtie | max hits | random assignment | seed | CG exact | CG C | CG T | CHH C | CHH T |
|---|---|---|---|---|---|---|---|---|---|---|
| E00 | TAIR8 chr1–5 | `-k 10 -m 10` | 10 | off | – | 0.898 | 1.306 | 1.080 | 1.349 | 1.070 |
| E01 | TAIR8 chr1–5 | `-k 10 -m 10` | 10 | on | 1 | 0.902 | 0.993 | 0.964 | 0.988 | 0.958 |
| E02 | + chrC, chrM | `-k 10 -m 10` | 10 | on | 1 | 0.903 | 1.000 | 1.000 | 0.997 | 0.984 |
| E03 | + chrC, chrM | `-k 1` | 0 | on | 1 | 0.862 | 0.964 | 1.010 | 0.867 | 0.946 |
| E05 | + chrC, chrM; original read names | `-k 10 -m 10` | 10 | on | 1 | 0.903 | 1.000 | 1.000 | 0.997 | 0.984 |
| E06 | + chrC, chrM | `-k 10 -m 10` | 10 | on | 2 | 0.903 | 1.000 | 1.000 | 0.997 | 0.984 |

E00 was the configuration of the earlier reconstruction. `dzmeth run --legacy` on the same input gives
the same numbers of sites and the same total C and T counts in all three contexts. Experiment E02 with the
M3 truncation applied (section 3.2) is called the *best reconstruction* below.

## 3. Observations

### 3.1 Parameters in the history of `bs-seq.pl`

From the repository history of `bs-seq.pl` (versions of 2010-10 to 2011-03):

* The defaults are `max_hits = 0` and `random_assign = 1` in every version of that period.
* The usage example of commit c802dae (2011-03-23) is the first to give `-rnd 0 -mh 10`. The earlier
  reconstruction followed it.
* From 2010-11-04 (9760546) bowtie is called with `--best --strata -k 1`, and with `-m MAX_HITS` added when
  `max_hits` is nonzero. From 2010-12-07 (d57c77f) it is called with `--best --strata -k MH -m MH`
  when `max_hits` is nonzero, and with `--best` only otherwise.
* Zemach et al. (2013, [doi:10.1016/j.cell.2013.02.033](https://doi.org/10.1016/j.cell.2013.02.033))
  refer to Ibarra et al. (2012, [doi:10.1126/science.1224839](https://doi.org/10.1126/science.1224839))
  for the processing of the bisulfite reads. The supplementary methods of Ibarra et al. were not
  available, so no parameter is taken from them.

### 3.2 Totals and site-level agreement of the best reconstruction

The best reconstruction was obtained from E02 by applying the M3 truncation, which is observed in the published
data (section 3.4).

| context | C published / model | T published / model | sites identical (C and T), of the union | identical at sites without randomly placed reads |
|---|---|---|---|---|
| CG | 15,044,267 / 15,043,645 | 37,677,394 / 37,680,432 | 90.26 % | 98.54 % |
| CHG | 4,394,654 / 4,393,917 | 45,164,543 / 45,167,257 | 90.77 % | 98.61 % |
| CHH | 5,251,860 / 5,251,746 | 182,993,460 / 183,007,009 | 90.66 % | 98.26 % |

The total counts agree to within 0.02 % (largest difference: CHG C, 0.017 %). The numbers of sites
(CG 5,363,755 against 5,363,627 published; CHG 5,851,092 against 5,851,018; CHH 27,813,268 against
27,813,318) agree to within 0.003 %.

Sites were classified with `assemble.py` (`E02_trunc_summary.txt`, `E02_trunc_decomposition.tsv`; CG values):
identical without random reads, 4,835,169 sites of which 98.54 % are identical; published
count below the deterministic count of the model, 37,107 sites; published count above it at sites where the model has only
deterministic reads, 64,069 sites; sites with randomly placed reads that differ, 422,441. On chr4, the
sites with lower published counts (5,645 CG, 5,878 CHG and 21,322 CHH sites) are within the sites covered by reads
that were placed by the nearest-hit rule; this attribution was made from the read-level
tables and is not tabulated here.

### 3.3 Genomic distribution of the differences

Differences are not uniform. Table: CG sites, "exact" is the fraction of sites with identical C and T;
the C ratio is published / reconstruction (`genomic_strata.tsv`; TE-dense: at least 30 % of a 100-kb bin
is transposable element).

| CG stratum | sites | exact, E00 | exact, best | C ratio, E00 | C ratio, best |
|---|---|---|---|---|---|
| chromosome arms (< 30 % TE) | 4,199,125 | 0.950 | 0.953 | 1.067 | 1.000 |
| TE-dense bins | 1,174,483 | 0.711 | 0.721 | 1.456 | 1.000 |
| genes | 2,986,574 | 0.965 | 0.968 | 1.134 | 1.000 |
| TE genes | 506,158 | 0.616 | 0.627 | 1.219 | 1.000 |
| transposable elements | 472,266 | 0.688 | 0.698 | 1.262 | 1.001 |
| intergenic | 1,408,610 | 0.928 | 0.931 | 1.603 | 1.000 |
| without randomly placed reads (best) | 4,835,192 | 0.985 | 0.985 | 1.008 | 1.008 |
| with randomly placed reads (best) | 538,416 | 0.115 | 0.159 | 1.829 | 0.992 |

* The excess of C calls of the E00 reconstruction is concentrated in individual 100-kb bins (CG C ratio 3.84 at chr3
  13.7 Mb, 3.82 at chr5 12.8 Mb and 3.36 at chr5 11.1 Mb; `bins_100kb.tsv`, not committed) and in TE families
  (`genomic_te_families.tsv`: ATHILA 1.30, VANDAL 1.33, GYPSY 1.26, ATLANTYS 1.16; ATDNA, with 14,998 sites, 2.26).
* In CG, the C ratio of the best reconstruction lies between 0.96 and 1.05 in every 100-kb bin with more than 1,000
  sites. The fraction of identical sites follows the TE density and the presence of randomly placed reads. It does not differ
  between strands (0.903 and 0.902 for the plus and minus strand, CG).

### 3.4 Run-wise truncation

`run_segments.py` classifies stretches of each chromosome and context by whether the published counts equal the
sum of both runs or those of run SRR578937 (or SRR578936) alone. The only stretches with at least 1,000 informative
sites in which the counts are not the sum of both runs are on chr1 in the CHH context: the published counts equal
the sum up to position 24,376,078 and run SRR578937 alone from 24,376,091 to the end of the chromosome. The cause
of this truncation (for example an interrupted write) is not known.

### 3.5 Random assignment

`random_calls.py` lists the 4,770,478 calls of `rand` made by `correlatePairedEnds.pl` for the full data
set (2,193,457 in SRR578936 and 2,577,021 in SRR578937). A model of the generator in use on Linux (`drand48`)
reproduces all 4,770,478 choices of E02 from seed 1.

* Published choices were inferred for 1,428 reads from the counts at positions covered by only one of
  the candidate placements (`observe.py`). A control with a single candidate (164 reads) agrees in 164 of 164.
* All 2^32 seeds were searched against the inferred choices (`seedsearch.c`), per run and as one stream
  in both run orders and both read-name orders. The best seed mismatched 298 of 708 and 314 of 720
  choices (42–44 %), a rate that is consistent with chance for the best of 2^32 random streams at this sample
  size. The same search finds the correct seed (1) uniquely in the choices of E02.
* Ties between equally good placements of single-end reads (the R/R rule) are decided by the order in
  which bowtie reports the alignments. There are 1,556,983 such reads (96 % of the 1,620,893 R/R placements;
  the reimplementation in `rr_calls.py` reproduces all 1,620,893 placements of E02). For 24 tied reads with
  an observable published choice, 8 (legacy read names) and 12 (original read names) agree with the first
  alignment in bowtie's list; about 11 would be expected by chance. Example: for `SRR578937_015391688/1`, with four equally good
  placements, the published support (`0/12, 12/12, 0/14, 0/15`) identifies the second, whereas the first is selected here.
* Two runs differing only in the seed (E02, E06) have identical C and T counts at 90.64 %, 91.12 % and 91.05 % of the
  CG, CHG and CHH sites. The published data agree with E02 at 90.26 %, 90.78 % and 90.67 % and with E06 at 90.28 %, 90.79 %
  and 90.67 % (`seed_noise_floor.tsv`; computed on the union of the sites of all three data sets, so the third digit
  differs slightly from section 3.2). The difference between the published data and the reconstruction is therefore
  close to the difference between two random placements of the same reads.

### 3.6 Format of the published files

The three published files can be regenerated byte for byte from their own C and T values
(`export_gff.py --check-published`): `chrN<TAB>dzlab<TAB>window<TAB>pos<TAB>pos<TAB>score<TAB><TAB><TAB>c=C;t=T<CR><LF>`,
sorted, only sites with C + T > 0; the score is C/(C+T) as a single-precision number printed with seven decimals
(ties away from zero), without trailing zeros and without the leading zero. This format differs from that of
`countMethylation.pl` (LF line ends, source `dz_cm`, context in column 3, strand column, `%e` scores), which
indicates that the published files were written by another program. That program is not known.

## 4. Hypotheses

| hypothesis | result | evidence |
|---|---|---|
| Random assignment of multi-mapped reads (default `-rnd 1`) | supported | E00 → E01 (section 1) |
| Organelle genomes in the reference | supported | E01 → E02; chr2 mitochondrial insertion |
| Runs processed separately, with a truncated chr1 CHH result of one run | supported (observed directly) | section 3.4 |
| `max_hits = 0` (bowtie `-k 1`) | rejected | E03: fewer identical sites (0.862 against 0.903) and more sites found only in the reconstruction (56,561 against 9,958 CG sites) than E02 |
| `--strata -k 1 -m 10` (form of 2010-11) with bowtie's own choice | rejected | agreement with 1,428 inferred choices 47.5 % (original names), 49.7 % (legacy names): indistinguishable from chance |
| Bowtie version 0.12.7 instead of 1.3.1 | no effect | alignment output and index files byte-identical |
| Original read names instead of legacy names | changes the order of alignments (3,968,441 reads), not the sets | E05 against E02 |
| Perl `srand` seed | no seed fits | section 3.5 |
| Published data pooled with a second root data set (GSM1093622) | not needed, not tested | totals already agree to 0.02 % |
| Other bowtie builds (0.12.6, 0.12.9, 32-bit) | not tested | 0.12.7 was identical to 1.3.1 |

## 5. Gene-end profiles

`zemach2013_fig6d.py` computes average CG, CHG and CHH profiles at the 5' and 3' ends of genes (100-bp bins,
5 kb, stop flag 6, stop distance 1,500; 5,766–5,906 genes) with `ends_analysis.pl` and
`average_ends_new.pl` (the historical implementation, including its omission of the last gene of each sequence)
from the published files, from E00 (legacy reconstruction) and from the best reconstruction. The mean level is the mean of the bin averages; the deviation is the largest absolute
difference of a bin average from that of the published files (`profiles_fig6d_summary.tsv`).

| context, end | mean level, published | E00 | best | largest deviation, E00 | largest deviation, best |
|---|---|---|---|---|---|
| CG 5' | 0.34699 | 0.34641 | 0.34687 | 0.0078 | 0.0046 |
| CG 3' | 0.37489 | 0.37453 | 0.37499 | 0.0084 | 0.0049 |
| CHG 5' | 0.07522 | 0.07533 | 0.07513 | 0.0094 | 0.0056 |
| CHG 3' | 0.06835 | 0.06788 | 0.06822 | 0.0089 | 0.0066 |
| CHH 5' | 0.02611 | 0.02599 | 0.02603 | 0.0033 | 0.0032 |
| CHH 3' | 0.02236 | 0.02213 | 0.02233 | 0.0054 | 0.0041 |

The Pearson correlation between the average profiles of a reconstruction and of the published files is at least
0.9989 for both reconstructions. The deviations are small, presumably because genes consist mostly of unique sequence. The best
reconstruction reduces the largest deviation in CG by about 40 %.

## 6. Remaining uncertainties

* The random choices of `rand` (unseeded in 2010–2012) and the original order of bowtie's reported
  alignments cannot be recovered from the available data. They are the likely cause of the roughly 10 % of sites
  that differ; these lie in multi-mapping sequence (98.5 % of the CG sites without randomly placed reads are identical).
* The original read names, the bowtie build, and the program that wrote the GEO files are not documented. Builds 0.12.6
  and 0.12.9 and 32-bit builds were not tested.
* The parameter `max_hits = 10` is supported by the experiments (E02 against E03) and by the usage example of
  `bs-seq.pl`, not by the methods of the publication.
* The statement that Zemach et al. processed the data as in Ibarra et al. was taken from the publication
  record and was not checked against the full text.
* The truncation is applied in the best reconstruction because it is seen in the published data. It is a defect
  of the published files and is not recommended for new analyses.
* The inferred published choices cover only a small part of the 4.77 million random choices: 1,428 in the first
  set, and 5,001 and 6,020 in a revised set, which gave the same conclusion.

## 7. Files

| file | content |
|---|---|
| `experiments.tsv`, `experiments_supplementary.tsv` | all runs, with input checksums, parameters, seeds, bowtie statistics and site statistics |
| `E02_trunc_summary.txt`, `E02_trunc_decomposition.tsv` | site classification of the best reconstruction |
| `genomic_strata.tsv`, `genomic_te_families.tsv` | agreement by region, annotation, strand, GC content, TE family |
| `seed_noise_floor.tsv` | agreement between runs differing in the seed |
| `profiles_fig6d_summary.tsv` | gene-end profile comparison (section 5) |
| `best_reconstruction_MD5SUMS` | checksums of the reconstructed single-cytosine files (the files are not in the repository) |

## References

* Zemach A, Kim MY, Hsieh PH, Coleman-Derr D, Eshed-Williams L, Thao K, Harmer SL, Zilberman D (2013).
  The Arabidopsis nucleosome remodeler DDM1 allows DNA methyltransferases to access H1-containing heterochromatin.
  Cell 153:193–205. doi:10.1016/j.cell.2013.02.033
* Ibarra CA, Feng X, Schoft VK, Hsieh TF, Uzawa R, Rodrigues JA, Zemach A, Chumak N, Machlicova A, Nishimura T,
  Rojas D, Fischer RL, Tamaru H, Zilberman D (2012). Active DNA demethylation in plant companion cells
  reinforces transposon methylation in gametes. Science 337:1360–1364. doi:10.1126/science.1224839
