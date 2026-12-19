# DZLab Tools

Perl tools of the Zilberman lab for bisulfite-sequencing (single-end) and GFF
analysis, with fixes, regression tests, and two new tools:

* **dzmeth**: a fast successor to the `bs-seq.pl` single-end methylation workflow
  (Python with a compiled C core). It gives the same results as the corrected Perl
  tools, or as the original ones with `--legacy`.
* **dzlab-tidy**: safe removal of `bs-seq.pl` intermediate files.

The original code is kept unchanged on `master` and under the tag `upstream-8ea06f1`.

Documentation: [`docs/modern/README.md`](docs/modern/README.md). It covers
installation, usage, the method, the original, corrected and modern behaviours,
the fixes to the Perl tools, benchmarks and tests.

```sh
make -C csrc && uv sync
uv run dzmeth --help
uv run pytest -m "not slow"
```

Reproducible environments (Apptainer definitions) are in `environments/`.

## Acknowledgment

AI-assisted development tools, including Claude Code and ChatGPT, were used during implementation, testing,
and validation.
