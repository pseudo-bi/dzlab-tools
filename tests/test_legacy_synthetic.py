"""End-to-end tests of the original Perl pipeline on the synthetic data set.

* The immutable upstream commit must reproduce the historical outputs stored in
  results/legacy/synthetic_v1 byte for byte (72 sites; the historical baseline).
* The patched working tree must recover all 76 independently expected sites.
"""
import shutil
import filecmp
from pathlib import Path

import pytest

from conftest import SYNTH_DATA, SYNTH_LEGACY, run_legacy, need
from legacy_io import read_single_c, read_expected_tsv

pytestmark = pytest.mark.legacy

# The four sites lost by the historical off-by-one error in countMethylation.pl
# (last base of every aligned read fragment is never examined).
HISTORICAL_MISSING = {
    ("chr1", 545, "+", "CHH"),
    ("chr1", 576, "+", "CHH"),
    ("chr1", 2032, "-", "CG"),
    ("chr1", 2001, "-", "CHH"),
}

BSSEQ_ARGS = [
    "bs-seq.pl",
    "--left-read", "data/synthetic_v1/reads.fastq",
    "--right-read", "data/synthetic_v1/reads.fastq",
    "--reference", "data/synthetic_v1/reference.fa",
    "--base-name", "synthetic",
    "--read-size", "76", "--library-size", "0", "--mismatches", "2",
    "--organism", "Arabidopsis",
    "--left-splice", "1", "45", "--right-splice", "46", "76",
    "--single-ends", "1", "--trust-dash-2", "0", "--random-assign", "0",
    "--max-hits", "10",
    "--out-directory", "results/legacy/synthetic_v1",
]


def run_pipeline(tree, root):
    """Run bs-seq.pl from `tree` with the historical relative layout under `root`."""
    data = root / "data" / "synthetic_v1"
    data.mkdir(parents=True)
    for name in ("reference.fa", "reads.fastq"):
        shutil.copy(need(SYNTH_DATA / name), data / name)
    (root / "results" / "legacy").mkdir(parents=True)
    run_legacy(tree, BSSEQ_ARGS, cwd=root)
    return root / "results" / "legacy" / "synthetic_v1"


@pytest.fixture(scope="module")
def upstream_run(upstream_tree, tmp_path_factory):
    return run_pipeline(upstream_tree, tmp_path_factory.mktemp("synth_upstream"))


@pytest.fixture(scope="module")
def patched_run(working_tree, tmp_path_factory):
    return run_pipeline(working_tree, tmp_path_factory.mktemp("synth_patched"))


def _pipeline_files(d):
    # metagene/ was produced by a separate, later step and is not part of bs-seq.pl
    return sorted(p.relative_to(d) for p in d.rglob("*")
                  if p.is_file() and "metagene" not in p.parts)


def test_upstream_reproduces_historical_outputs_exactly(upstream_run):
    need(SYNTH_LEGACY)
    produced = _pipeline_files(upstream_run)
    historical = _pipeline_files(SYNTH_LEGACY)
    assert produced == historical
    mismatched = [str(p) for p in produced
                  if not filecmp.cmp(upstream_run / p, SYNTH_LEGACY / p, shallow=False)]
    assert mismatched == []


def test_upstream_has_72_sites_and_misses_terminal_cytosines(upstream_run):
    expected = read_expected_tsv(need(SYNTH_DATA / "expected_single_c.tsv"))
    got = read_single_c(upstream_run / "single-c" / "synthetic-chr1.single-c.gff")
    assert len(expected) == 76
    assert len(got) == 72
    assert set(expected) - set(got) == HISTORICAL_MISSING
    assert set(got) <= set(expected)
    assert all(got[k] == expected[k] for k in got)


def test_patched_recovers_all_76_expected_sites(patched_run):
    expected = read_expected_tsv(need(SYNTH_DATA / "expected_single_c.tsv"))
    got = read_single_c(patched_run / "single-c" / "synthetic-chr1.single-c.gff")
    assert got == expected


def test_patched_context_files_partition_sites(patched_run):
    expected = read_expected_tsv(SYNTH_DATA / "expected_single_c.tsv")
    for ctx in ("CG", "CHG", "CHH"):
        got = read_single_c(patched_run / "single-c" / f"synthetic-chr1.single-c-{ctx}.gff")
        assert got == {k: v for k, v in expected.items() if k[3] == ctx}


def test_patched_freq_summary_is_complete(patched_run):
    """countMethylation.pl must compute .freq from the fully written output."""
    lines = (patched_run / "single-c" / "synthetic-chr1.single-c.gff.freq").read_text().splitlines()
    header, values = lines[0].split("\t"), lines[1].split("\t")
    assert len(values) == len(header)
    row = dict(zip(header, values))
    # 76 sites, each c=1 t=1
    assert int(row["C"]) == 76 and int(row["T"]) == 76
    exp = read_expected_tsv(SYNTH_DATA / "expected_single_c.tsv")
    for ctx, tname in (("CG", "TG"), ("CHG", "THG"), ("CHH", "THH")):
        n = sum(1 for k in exp if k[3] == ctx)
        assert int(row[ctx]) == n and int(row[tname]) == n
