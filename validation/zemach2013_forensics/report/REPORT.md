# Forensic reconstruction of the published Zemach et al. 2013 WT-root methylation data (GSM1014124)

Results directory: `results/comparison/Zemach2013_published_forensics_v1/`
Scripts: `repo/validation/zemach2013_forensics/` (publication-specific, not part of dzmeth)
Published files: `data/Zemach2013/WT_roots/published/GSM1014124_wt_roots_bs-seq_{CG,CHG,CHH}_single-c.gff.gz` (read only, unmodified)

## 1. Summary

The published single-c counts can be explained by the historical DZLab pipeline
(bs-seq.pl → bowtie → correlatePairedEnds.pl → countMethylation.pl) run with
three conditions that the earlier reconstruction did not use, plus one file
defect.

| rank | cause | evidence | effect on CG (published / reconstruction) |
|---|---|---|---|
| M1 | **random assignment of multi-mapped reads** (`correlatePairedEnds.pl -a 1`, bs-seq.pl's default `random_assign = 1`) | E00 → E01: C ratio 1.306 → 0.993, pub_only sites 75,171 → 9,816 | removes the +30 % C excess and most missing sites |
| M3 | **chloroplast and mitochondrial genomes in the reference** (TAIR8 assembly = chr1-5 + chrC + chrM) | E01 → E02: T ratio 0.964 → 0.9999; chr2 3.2–3.6 Mb mitochondrial insertion coverage ratio 0.5 → 1.0 | removes the excess T at NUMT/NUPT regions |
| M2 | **runs processed separately and summed per site, with the SRR578936 chr1 CHH output truncated after position 24,376,078** | published chr1 CHH = 936+937 up to 24,376,078 and 937 alone from 24,376,091 to the end; no other truncation in any chromosome × context × run | affects only chr1 CHH tail |
| M4 | **unrecoverable placement choices**: Perl `rand` (unseeded) for 4.77 M randomly assigned reads, and bowtie hit-list order for 1.56 M tied R/R reads | no 32-bit seed reproduces the published choices; bowtie -k 1, bowtie 0.12.7, original read names all at chance | the remaining ~10 % of sites, all in multi-mapping regions |

With M1–M3 (experiment E02 assembled with the M2 truncation, `assembled/E02_trunc`) the reconstruction matches
the published totals to within 0.01 %:

| context | C published / model | T published / model | sites identical (C and T) of union | identical at sites without random reads |
|---|---|---|---|---|
| CG  | 15,044,267 / 15,043,645 | 37,677,394 / 37,680,432 | 90.26 % | 98.54 % |
| CHG | 4,394,654 / 4,393,917 | 45,164,543 / 45,167,257 | 90.77 % | 98.61 % |
| CHH | 5,251,860 / 5,251,746 | 182,993,460 / 183,007,009 | 90.66 % | 98.26 % |

Exact identity of all integers is **not** achieved and, on the evidence below, cannot be achieved: two runs
of our own pipeline that differ only in the random seed (E02 vs E06) agree with each other at 90.6 / 91.1 / 91.1 %
of sites, while the published data agree with either at 90.3 / 90.8 / 90.7 %. The published dataset is at the
random-placement noise floor of the reconstruction. Every 100-kb bin without randomly placed reads is exact
(section 6).

## 2. Documented facts versus hypotheses

Documented (sources in the repository history or the files themselves):
* bs-seq.pl defaults in every version from 2010-11 to 2011-03: `max_hits = 0`, `random_assign = 1`.
  The usage example (commit c802dae, 2011-03-23) uses `-rnd 0 -mh 10`; the earlier reconstruction followed this example.
* All bs-seq.pl versions use `--best --strata`; 2010-11-04 (9760546) to 2010-12-07 (d57c77f) used `-k 1 -m MAX_HITS`, later `-k MH -m MH`.
* TAIR8 assembly README (`data/reference/TAIR8_ftp_OLD_2008/README_old_versions.txt`): chr1-5 plus chrC and chrM.
* According to PubMed, Zemach et al. 2013 state that data processing was performed exactly as in Ibarra et al. 2012
  ([10.1016/j.cell.2013.02.033](https://doi.org/10.1016/j.cell.2013.02.033); [10.1126/science.1224839](https://doi.org/10.1126/science.1224839)).
  The Ibarra supplementary methods could not be retrieved (access gate); no parameter is taken from them.
* Published GFF format (section 8), determined from the files.

Hypotheses tested and the result:
* random assignment on (default) — supported (M1).
* organelles in the reference — supported (M3).
* per-run processing + truncation — supported (M2), directly visible in the data.
* max_hits 0 (bowtie -k 1, default) — rejected: E03 worse on every measure (CG exact 0.862, rec_only sites 56,561).
* `--strata -k 1 -m 10` (2010-11 form): bowtie itself picks a hit — rejected: 47.5 % (original names) / 49.7 % (SRA names) agreement with 1,428 observed published choices, chance level.
* bowtie version (0.12.7 vs 1.3.1) — no effect: index and alignments byte-identical.
* original Illumina read names instead of SRA names — changes the hit order of 3.97 M reads but not the hit sets;
  no measurable change in agreement (E05 vs E02).
* Perl `srand` seed: all 2^32 seeds searched (drand48, as Perl uses on Linux), per run and as one stream in both
  run orders, with both read-name orders — no seed better than ~42 % mismatches (chance). A self-test on E02's own
  choices finds seed 1 uniquely, so the method works.
* pooling with GSM1093622 (root-WT2) — not needed: totals already agree to 0.01 %; not tested further.
* Not tested (blocked in this session): further historical bowtie builds (0.12.6, 0.12.9, 32-bit i386 builds).
  Bowtie 0.12.7 and 0.12.8 were obtained; 0.12.7 was identical to 1.3.1.

## 3. Primary data and reference (spec §7, §8)

* SRR578936 (GA2_0016_FC lane 3, 17,537,367 reads) and SRR578937 (GA4_0044_FC lane 8, 24,144,173 reads), 76 nt,
  untrimmed: gzip MD5s equal ENA `fastq_md5`; the legacy FASTQ is the in-order concatenation (sequence and
  quality identical, MD5 88bbb4ba…). Original names (SRA defline token 2) are unique.
* TAIR8 chr1-5 downloaded from the TAIR FTP OLD area are identical to the reference used; chrC 154,478 bp
  (MD5 23eeba58…), chrM 366,924 bp (MD5 41eb7f2a…). Combined reference `data/reference/TAIR8_with_organelles/`.
* `refcheck/`: all 39 M published sites lie on C/G of TAIR8 chr1-5 with the stated context (0 mismatches).

## 4. Experiments (spec §12)

Machine-readable: `experiments.tsv` (full pipeline runs, with input MD5s, versions, parameters, seeds, run times,
bowtie statistics and per-context site statistics) and `experiments_supplementary.tsv` (alignment-only runs,
seed searches, tie analyses, noise floor, format check).

| id | reference | bowtie | max_hits | random | seed | CG exact of union | CG C ratio | CG T ratio | CHH C ratio | CHH T ratio |
|---|---|---|---|---|---|---|---|---|---|---|
| E00 | TAIR8 | -k10 -m10 | 10 | 0 | – | 0.898 | 1.306 | 1.080 | – | – |
| E01 | TAIR8 | -k10 -m10 | 10 | 1 | 1 | 0.902 | 0.993 | 0.964 | 0.988 | 0.958 |
| E02 | TAIR8+C+M | -k10 -m10 | 10 | 1 | 1 | 0.903 | 1.0000 | 0.9999 | 0.997 | 0.984 |
| E03 | TAIR8+C+M | -k1 | 0 | 1 | 1 | 0.862 | 0.964 | 1.010 | 0.867 | 0.946 |
| E05 | TAIR8+C+M, original names | -k10 -m10 | 10 | 1 | 1 | 0.9025 | 1.0000 | 0.9999 | – | – |
| E06 | TAIR8+C+M | -k10 -m10 | 10 | 1 | 2 | 0.9027 | 1.0000 | 0.9999 | – | – |

(Ratios are published / reconstruction before the M2 truncation; CHH ratios after it are 1.000 / 1.000.)
E00 reproduces `dzmeth run --legacy` (dzmeth_full_legacy_v3) site for site; A00 reproduces the historical
alignment files byte for byte.

## 5. Site-level inventory (spec §4)

* Historical reconstruction (E00 / legacy): `inventory_legacy/` and `experiments/E00_upstream_rand0/inventory/`
  (per chromosome × context tables, delta classes, delta histograms).
* Best reconstruction: `assembled/E02_trunc/` — `decomposition.tsv` and `summary.txt` classify every site:
  * `det_exact`: identical, no random reads;
  * `pub_below_det`: published has fewer calls than our deterministic reads give (CG 37,107 sites);
  * `pub_above_det_only`: published has extra calls at sites that we cover only deterministically (CG 64,069);
  * `rnd_site_differs`: random reads present and the site differs (CG 422,441).
* All `pub_below_det` deficits on chr4 (5,645 CG, 5,878 CHG, 21,322 CHH sites) are within the calls of
  nearest-hit placed reads (R/R, R/U, U/R). Those reads cover only ~11 % of sites without random reads.
  The residual is therefore placement, not missing or extra reads.

## 6. Genomic distribution (spec §5)

`genomic/strata.tsv`, `genomic/te_families.tsv`, `genomic/bins_100kb.tsv`, figures `genomic/figures/genome_bins_{CG,CHG,CHH}.png`.

| CG stratum | sites | exact, historical | exact, best | C ratio, historical | C ratio, best |
|---|---|---|---|---|---|
| arm (TE < 30 % per 100 kb) | 4,199,125 | 0.950 | 0.953 | 1.067 | 1.000 |
| TE-dense (pericentromeric proxy) | 1,174,483 | 0.711 | 0.721 | 1.456 | 1.000 |
| genes | 2,986,574 | 0.965 | 0.968 | 1.134 | 1.000 |
| TE genes | 506,158 | 0.616 | 0.627 | 1.219 | 1.000 |
| TEs | 472,266 | 0.688 | 0.698 | 1.262 | 1.001 |
| intergenic | 1,408,610 | 0.928 | 0.931 | 1.603 | 1.000 |
| no random reads in best | 4,835,192 | 0.985 | 0.985 | 1.008 | 1.008 |
| random reads present in best | 538,416 | 0.115 | 0.159 | 1.829 | 0.992 |

* The historical reconstruction's C excess (orange in the figures) is concentrated in pericentromeres, rDNA
  (chr2 0–10 kb, chr3 14.20–14.22 Mb) and TE families (ATHILA, VANDAL, ATLANTYS, GYPSY); the chr2 3.2–3.6 Mb
  mitochondrial insertion shows the opposite sign (published ≈ 0.5 × reconstruction) until chrM is added.
* In the best reconstruction, local C ratios are flat at 1.0 genome-wide; exactness follows TE density
  (multi-mapping), with no strand or GC effect beyond what mappability explains (strata.tsv).
* 10-kb profiles of chr2 3.3–3.5 Mb, chr1 14.3–14.5 Mb and 15.2–15.5 Mb: published coverage = deterministic +
  random coverage of the reconstruction within ±5 % in every bin, while published / deterministic is 1.1–8×.
  In chr4 1.0–1.2 Mb, every bin without random reads is exact.

## 7. Read-level case studies (spec §11)

* Random assignment, read `SRR578936_000000013/1`: hits `chrM:175263, chr2:3431728`; E02 seed 1 chose chrM.
  Calls in `seedsearch/E02_calls.tsv.gz` (4,770,478 rand() calls: 2,193,457 in SRR578936, 2,577,021 in SRR578937;
  a drand48 model reproduces all 4,770,478 choices of E02 from seed 1).
* Published choices were inferred where a candidate window overlaps no other candidate window (`observe.py`,
  `seedsearch/pub_obs*.tsv.gz`); the single-candidate control (164 R/R reads) agrees 164/164.
* R/R tie case: `SRR578937_015391688/1` has four equally good placements; published support `0/12, 12/12, 0/14, 0/15`
  identifies candidate 2 (index 1); our hit order takes index 0 (`seedsearch/pub_rr.tsv.gz`).
* Truncation: chr1 CHH published counts equal 936 + 937 through 24,376,078 and 937 alone from 24,376,091.
  `run_membership_E00/`.

## 8. Published file format

Byte-identical regeneration of all three published files from their own c and t values (`export_gff.py --check-published`):
`chrN<TAB>dzlab<TAB>window<TAB>pos<TAB>pos<TAB>score<TAB><TAB><TAB>c=C;t=T<CR><LF>`, sorted, only sites with
c + t > 0, score = c/(c+t) as a single-precision float printed to 7 decimals (ties away from zero), trailing
zeros and the leading zero dropped. The CRLF line ends and the single-precision rounding show the files were
written by a tool other than countMethylation.pl, which writes LF-terminated records with source `dz_cm`, the context in column 3, a strand, and `%e` ratios (`0.000000e+00`). The published files have source `dzlab`, feature `window`, no strand, and per-context files.

## 9. Downstream profiles (spec §14)

`profiles_fig6d/summary.tsv` (gene 5′/3′ ends, historical ends_analysis implementation, 5,766–5,906 genes):

| context end | mean level published | legacy reconstruction | best reconstruction | max abs diff of average, legacy | max abs diff, best |
|---|---|---|---|---|---|
| CG 5′ | 0.34699 | 0.34641 | 0.34687 | 0.0078 | 0.0046 |
| CG 3′ | 0.37489 | 0.37453 | 0.37499 | 0.0084 | 0.0049 |
| CHG 5′ | 0.07522 | 0.07533 | 0.07513 | 0.0094 | 0.0056 |
| CHG 3′ | 0.06835 | 0.06788 | 0.06822 | 0.0089 | 0.0066 |
| CHH 5′ | 0.02611 | 0.02599 | 0.02603 | 0.0033 | 0.0032 |
| CHH 3′ | 0.02236 | 0.02213 | 0.02233 | 0.0054 | 0.0041 |

Pearson correlation of the average profiles with the published one is ≥ 0.999 for both reconstructions. The
gene-end profiles were already close because genes are mostly unique sequence; the best reconstruction halves the
largest deviation in CG. TE-level agreement is given per TE family in `genomic/te_families.tsv` instead of a
separate TE-end profile.

## 10. Best reconstructed dataset

`best_reconstruction/` — `E02_trunc_sites.tsv.gz` and `E02_trunc_wt_roots_bs-seq_{CG,CHG,CHH}_single-c.gff.gz`
in the published format (rows: CG 5,363,755 vs published 5,363,627; CHG 5,851,092; CHH 27,813,268), with MD5SUMS.
Recipe: TAIR8 + chrC + chrM, bowtie `-f -B 1 -v 2 --best --strata -k 10 -m 10 --norc` with the bs-seq.pl
trims, parse_bowtie, correlatePairedEnds `-t 0 -d 0 -s 76 -2 0 -1 1 -m 10 -a 1` (seed 1), countMethylation per
run and chromosome, per-site sum of the two runs, SRR578936 chr1 CHH truncated after 24,376,078.
The truncation is applied because it is observed in the published data. It is a defect of the published files and
is not recommended for new analyses.

## 11. Remaining uncertainties

* The random choices (Perl `rand`, seeded from time/PID in 2010–2012) and the original bowtie hit order cannot be
  recovered from the data available. They determine ~10 % of site values, all in multi-mapping sequence.
* The original read names, bowtie build (0.12.6/0.12.9/32-bit not tested here) and the tool that wrote the GEO files are
  undocumented. The Ibarra et al. 2012 supplementary methods were not obtained.
* `max_hits = 10` is supported by experiment (E02 vs E03), not by a document.
* The truncation position is exact in the data. Its cause (an interrupted copy or write) is a hypothesis.
