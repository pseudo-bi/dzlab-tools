# Zemach et al. 2013 (GSM1014124) forensic reconstruction

Publication-specific scripts. They are not part of the `dzmeth` package and do not change it.
They run the upstream Perl pipeline (`git archive upstream-8ea06f1`) inside
`environments/legacy_v1.sif` and compare the result site by site with the published single-c files.
Results are written outside the repository, under
`$DZLAB_PROJECT/results/comparison/Zemach2013_published_forensics_v1/`. `DZLAB_PROJECT`
defaults to the directory that contains the repository. The findings are in [`report/REPORT.md`](report/REPORT.md),
a copy of that directory's `REPORT.md` with its small summary tables. The figures and
100-kb bin table are not committed; `genomic.py` regenerates them.

Python scripts need pandas and numpy (`genomic.py` also needs matplotlib). The `dzmeth` environment is
enough for all but `genomic.py`. A separate uv venv works for that one.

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
