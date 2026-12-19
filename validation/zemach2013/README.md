# Reconstruction of the published wild-type root data (GSM1014124)

Scripts, summary tables and a technical note on how the data published with Zemach et al. (2013) were generated.
They are specific to that publication, are not part of the `dzmeth` package and do not change it. The findings are in
[`TECHNICAL_NOTE.md`](TECHNICAL_NOTE.md).

The scripts run the upstream Perl pipeline (extracted with `git archive upstream-8ea06f1`) inside
`environments/legacy_v1.sif` and compare the result site by site with the published single-cytosine files. They expect
the project layout used for the analysis: the variable `DZLAB_PROJECT` (default: the directory that contains the
repository) must have `data/` with the reads, the TAIR8 reference and the published files, and `results/`. Results are
written to `$DZLAB_PROJECT/results/comparison/Zemach2013_published_forensics_v1/` (about 170 GB). They are not part of the
repository; [`tables/`](tables/) holds the small summary tables. The figures and the 100-kb bin table are regenerated
by `genomic.py`. In `tables/experiments.tsv`, `$DZLAB_PROJECT` stands for the project directory used for the experiments.

Python scripts need pandas and numpy (`genomic.py` also needs matplotlib). The `dzmeth` environment is sufficient for all
but `genomic.py`; a separate virtual environment works for that one.

| script | purpose |
|---|---|
| `common.py` | paths, published-file and sites-table loaders (cached), site merge and delta classes |
| `refcheck.py` | check every published site's base and context against the reference |
| `inventory.py` | per chromosome × context site inventory of a reconstruction vs published |
| `run_perl_align.sh` | bs-seq.pl alignment steps (bowtie + parse_bowtie), chunked; `KONE=1` for the 2010 `-k 1 -m N` form; `BOWTIE=` for another bowtie binary |
| `run_perl_downstream.sh` | correlatePairedEnds (seeded `srand` via `-MSeedRand`) → split_gff → countMethylation → sites table |
| `run_experiment.sh` | one registered experiment: align (if needed), downstream, inventory, registry row |
| `registry.py` | experiments table (inputs with MD5, versions, parameters, run times, statistics) |
| `count_subset.sh` | countMethylation on a filtered subset of correlated reads (per run, chromosome, source) |
| `singlec_to_sites.py` | countMethylation single-c GFF → sites table |
| `run_segments.py` | per-run membership of the published counts in 100-kb bins (detects per-run processing and truncation) |
| `assemble.py` | assemble per-run, per-chromosome counts the way the published files were assembled, and decompose residuals |
| `random_calls.py` | list the `rand()` calls of correlatePairedEnds with their candidates, in call order |
| `rr_calls.py` | reimplement the single-end R/R placement rule and list tied candidates in hit-list order |
| `observe.py` | infer the published choice of a read from residual counts at exclusive candidate windows |
| `seedsearch.c` | exhaustive 32-bit `srand` search for a Perl (drand48) `rand` stream against observed choices (`gcc -O3 -fopenmp`) |
| `genomic.py` | discrepancy by chromosome, TE density, annotation, TE family, strand, GC, multi-mapping; 100-kb figures |
| `export_gff.py` | write sites in the published single-c GFF format; `--check-published` regenerates the published files byte for byte |
| `fig6d.py` | gene-end profiles of the published and reconstructed data (technical note, section 5) |

| table (`tables/`) | content |
|---|---|
| `experiments.tsv`, `experiments_supplementary.tsv` | all runs and analyses, with input checksums, parameters and statistics |
| `seed_noise_floor.tsv` | agreement between runs that differ only in the random seed |
| `E02_trunc_summary.txt`, `E02_trunc_decomposition.tsv` | site classification of the best reconstruction |
| `genomic_strata.tsv`, `genomic_te_families.tsv` | agreement by region, annotation, strand, GC content and TE family |
| `profiles_fig6d_summary.tsv` | gene-end profile comparison |
| `best_reconstruction_MD5SUMS` | checksums of the reconstructed single-cytosine files (the files are not committed) |
