# DZLab Tools

DZLab Tools is a collection of programs for bisulfite-sequencing (BS-seq) methylation analysis,
developed in the Zilberman laboratory. This repository is an updated fork of the
[original project](https://github.com/pedros/dzlab-tools). It keeps the Perl tools, with minimal
fixes, in [`legacy/`](legacy/) and adds two programs that do not depend on them:

* **`dzmeth`** takes single-end bisulfite FASTQ files to per-cytosine methylation counts,
  window and per-gene methylation, and TSS/TTS metagene profiles. It uses the analytical
  definitions of the original scripts (`bs-seq.pl`, `window_gff.pl`, `ends_analysis.pl`,
  `average_ends_new.pl`) and is considerably faster; the conditions of the
  [benchmark](docs/technical.md#benchmarks) are given in the technical reference.
* **`dzlab-tidy`** removes the large intermediate files that `bs-seq.pl` leaves behind.

## Scope

| | |
|---|---|
| supported | single-end, directional bisulfite reads of one fixed length (76 nt by default), plain or gzipped FASTQ; Illumina-style libraries |
| not supported | paired-end reads, non-directional or PBAT libraries, reads of mixed length, aligners other than bowtie 1, base-quality filtering |
| genomes | any genome that bowtie 1 can index; validated on *Arabidopsis thaliana* (TAIR8) and a synthetic genome |
| platform | Linux, x86-64 |

## Installation

### From source

Requirements: a C compiler, `make`, zlib headers, [uv](https://docs.astral.sh/uv/), and
**bowtie 1** (`bowtie` and `bowtie-build`; tested with 1.3.1). `pigz` and R (for the plotting
script, base R only) are optional.

```text
sudo apt install build-essential zlib1g-dev bowtie pigz r-base-core
git clone --branch development https://github.com/pseudo-bi/dzlab-tools.git
cd dzlab-tools
make -C csrc                # builds build/dzmeth-bscall
uv sync                     # creates .venv from uv.lock
source .venv/bin/activate   # puts dzmeth and dzlab-tidy on the PATH
dzmeth --version
```

If bowtie is not on the `PATH`, `DZMETH_BOWTIE` and `DZMETH_BOWTIE_BUILD` give the full command
lines, for example `apptainer exec image.sif bowtie`.

### Apptainer image

A self-contained image of the release contains `dzmeth`, `dzlab-tidy`, the compiled core, the
locked Python environment, bowtie 1 and the tutorial data. It does not contain R. Download
`dzlab-tools_v0.1.0_linux-x86_64.sif` and `SHA256SUMS` from the
[releases page](https://github.com/pseudo-bi/dzlab-tools/releases), then:

```text
sha256sum -c SHA256SUMS
apptainer run dzlab-tools_v0.1.0_linux-x86_64.sif --help           # dzmeth
apptainer exec dzlab-tools_v0.1.0_linux-x86_64.sif dzlab-tidy --help
```

Apptainer mounts the current directory, home and `/tmp` by default; use `--bind SRC:DEST` for
data elsewhere. The image can be rebuilt from a clone with
`apptainer build dzlab-tools_v0.1.0_linux-x86_64.sif environments/modern_v1.def`.

## Quick start

The tutorial data set in [`examples/tutorial/`](examples/tutorial/) (a 100-kb genome, 18 genes,
26,000 simulated reads) is analysed in a few seconds. From the repository directory with the
environment active:

```bash
dzmeth run \
    --reads      examples/tutorial/reads.fastq.gz \
    --reference  examples/tutorial/reference.fa \
    --annotation examples/tutorial/genes.gff \
    --out-dir    results/quickstart \
    --threads    4

Rscript scripts/plot_metagene.R --out results/quickstart/CG_metagene.png \
    --title "CG methylation around genes" \
    --tss "tutorial=results/quickstart/ends/CG_5.average.tsv" \
    --tts "tutorial=results/quickstart/ends/CG_3.average.tsv"
```

With the Apptainer image, run the first command as
`apptainer exec IMAGE.sif dzmeth run --reads /opt/dzmeth/examples/tutorial/reads.fastq.gz ...` with the
files under `/opt/dzmeth/examples/tutorial/`, and make the plot on the host with the
repository's `scripts/plot_metagene.R`. The tutorial describes both variants.

The output directory contains

| file | content |
|---|---|
| `sites.tsv.gz` | methylated (`c`) and unmethylated (`t`) read counts for every covered cytosine |
| `windows_w50.tsv.gz` | counts in 50-bp windows |
| `loci/loci_<context>.tsv` | counts per gene |
| `ends/<context>_5.average.tsv`, `_3.average.tsv` | metagene profiles at the TSS and TTS |
| `call_summary.tsv`, `bowtie_summary.tsv`, `run.json`, `dzmeth.log` | alignment statistics, parameters and log |

For other data, replace the three input files and set `--read-size` if the reads are not 76 nt.
`dzmeth run --help` lists the options. Existing results are not overwritten unless `--overwrite`
is given. The individual steps (`call`, `windows`, `loci`, `ends`, `average`) can also be run
separately, including on methylation tables from other pipelines.

`dzlab-tidy DIRECTORY` lists the intermediate files of a `bs-seq.pl` run that can be removed
(dry run); `--delete` removes them after confirmation.

## Documentation

* [Tutorial](docs/tutorial.md): the example data set, each analysis step, plotting, and cleaning up.
* [Technical reference](docs/technical.md): input and output formats, parameters, analytical
  definitions, compatibility with the Perl tools, benchmarks and tests.
* The unmodified upstream code is on branch `master` and under tag `upstream-8ea06f1`.
  Branch `validation/zemach2013` contains a technical note on the reconstruction of a published
  data set (Zemach et al. 2013) and the scripts used.

## Tests

```text
uv run pytest
```

runs the tests that need only this repository and bowtie 1. Tests that compare `dzmeth` with the
original Perl tools need the legacy image (`apptainer build environments/legacy_v1.sif
environments/legacy_v1.def`); tests on the *Arabidopsis* data sets need data that are not in the
repository. Both groups are skipped when their prerequisites are absent, as described in the
[technical reference](docs/technical.md#tests).

## License

The new implementation (`dzmeth`, `dzlab-tidy`, the C core, the tests and documentation added in this
fork) is distributed under the GNU General Public License, version 3 or later ([`LICENSE`](LICENSE)).
`LICENSE` does not relicense the historical Perl code in `legacy/`: those files keep their own copyright and
licence notices, which are not uniform, and some have none. No licence is asserted here for files
without a notice; see the [technical reference](docs/technical.md#licensing).

## Credits and acknowledgment

DZLab Tools was written by Pedro Silva and Toshiro Nishimura, with contributions from Jonathan Graff, in the Zilberman laboratory. This fork was developed and is maintained by Tasuku Ito, building on their original work with fixes to the legacy tools and the introduction of dzmeth and dzlab-tidy.

AI-assisted development tools, including Claude Code and ChatGPT, were used during implementation, testing,
and validation.
