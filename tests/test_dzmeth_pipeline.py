"""End-to-end tests of the dzmeth alignment/calling pipeline.

Needs bowtie 1.  Tests that compare with the original Perl tools use the legacy
Apptainer image and are skipped without it.
"""
import gzip
import shutil
from pathlib import Path

import pytest

from conftest import SYNTH_DATA, SYNTH_LEGACY, run_legacy, need, have_apptainer
from legacy_io import read_single_c, read_expected_tsv
from dzmeth_helpers import dzmeth, make_bisulfite_dataset, read_sites_tsv

needs_legacy = pytest.mark.skipif(not have_apptainer(), reason="legacy Apptainer image not available")


def run_dzmeth(out, reference, reads, *extra):
    dzmeth("run", "--reads", *reads, "--reference", reference, "--index-dir", out.parent / f"{out.name}_index",
           "--out-dir", out, "--threads", "4", "--chunks", "3", *extra)
    return read_sites_tsv(out / "sites.tsv.gz")


def informative(sites):
    return {k: v for k, v in sites.items() if v[0] + v[1] > 0}


# ---------------------------------------------------------------------------
# synthetic data set with independent expectations
# ---------------------------------------------------------------------------

def test_synthetic_corrected_reproduces_all_76_expected_sites(tmp_path):
    expected = read_expected_tsv(need(SYNTH_DATA / "expected_single_c.tsv"))
    got = run_dzmeth(tmp_path / "out", SYNTH_DATA / "reference.fa", [SYNTH_DATA / "reads.fastq"])
    assert got == expected


@needs_legacy
@pytest.mark.legacy
def test_synthetic_legacy_reproduces_historical_72_sites(tmp_path):
    hist = informative(read_single_c(need(SYNTH_LEGACY / "single-c" / "synthetic-chr1.single-c.gff")))
    got = run_dzmeth(tmp_path / "out", SYNTH_DATA / "reference.fa", [SYNTH_DATA / "reads.fastq"], "--legacy")
    assert len(got) == 72
    assert got == hist


def test_gzip_and_multiple_fastq_inputs(tmp_path):
    """Compressed input, split over two files, gives the same result."""
    lines = (SYNTH_DATA / "reads.fastq").read_text().splitlines(True)
    with gzip.open(tmp_path / "a.fastq.gz", "wt") as fh:
        fh.writelines(lines[:16])
    (tmp_path / "b.fastq").write_text("".join(lines[16:]))
    got = run_dzmeth(tmp_path / "out", SYNTH_DATA / "reference.fa", [tmp_path / "a.fastq.gz", tmp_path / "b.fastq"])
    assert got == read_expected_tsv(SYNTH_DATA / "expected_single_c.tsv")


@needs_legacy
@pytest.mark.legacy
def test_synthetic_windows_match_legacy_pipeline(tmp_path):
    out = tmp_path / "out"
    run_dzmeth(out, SYNTH_DATA / "reference.fa", [SYNTH_DATA / "reads.fastq"], "--legacy", "--legacy-gff",
               "--base-name", "synthetic")
    for ctx in ("CG", "CHG", "CHH"):
        name = f"synthetic-chr1.w50-{ctx}.gff"
        assert (out / "legacy_gff" / "windows" / name).read_text() == (SYNTH_LEGACY / "windows" / name).read_text()


def test_empty_input(tmp_path):
    (tmp_path / "empty.fastq").write_text("")
    got = run_dzmeth(tmp_path / "out", SYNTH_DATA / "reference.fa", [tmp_path / "empty.fastq"])
    assert got == {}
    assert gzip.open(tmp_path / "out" / "windows_w50.tsv.gz", "rt").read().splitlines() == \
        ["chrom\tstart\tend\tcontext\tn\tc\tt"]


@pytest.mark.parametrize("bad,msg", [
    ("read1\nACGT\n+\nIIII\n", "does not start with '@'"),
    ("@read1\nACGT\n+\nIII\n", "quality length"),
    ("@read1\nACGT\n", "truncated"),
    ("@read1\nACGT\nIIII\nIIII\n", "missing '+'"),
])
def test_malformed_fastq_is_rejected(tmp_path, bad, msg):
    (tmp_path / "bad.fastq").write_text(bad)
    res = dzmeth("run", "--reads", tmp_path / "bad.fastq", "--reference", SYNTH_DATA / "reference.fa",
                 "--index-dir", tmp_path / "idx", "--out-dir", tmp_path / "out", "--threads", "2", check=False)
    assert res.returncode != 0
    assert msg in res.stderr


# ---------------------------------------------------------------------------
# randomized differential test against the original Perl pipeline
# ---------------------------------------------------------------------------

def legacy_bsseq(tree, root, reference, reads):
    data = root / "data"
    data.mkdir(parents=True)
    shutil.copy(reference, data / "reference.fa")
    shutil.copy(reads, data / "reads.fastq")
    run_legacy(tree, ["bs-seq.pl", "--left-read", "data/reads.fastq", "--right-read", "data/reads.fastq",
                      "--reference", "data/reference.fa", "--base-name", "t", "--read-size", "76",
                      "--library-size", "0", "--mismatches", "2", "--organism", "x",
                      "--left-splice", "1", "45", "--right-splice", "46", "76", "--single-ends", "1",
                      "--trust-dash-2", "0", "--random-assign", "0", "--max-hits", "10",
                      "--out-directory", "out"], cwd=root)
    sites = {}
    for f in sorted((root / "out" / "single-c").glob("t-*.single-c.gff")):
        sites.update(read_single_c(f))
    gff = (root / "out" / "t.gff").read_text()
    return informative(sites), gff


@needs_legacy
@pytest.mark.legacy
@pytest.mark.parametrize("seed", [1, 2, 3])
def test_random_genome_matches_original_pipeline(upstream_tree, working_tree, tmp_path, seed):
    ref, reads = make_bisulfite_dataset(tmp_path / "data", seed=seed, nreads=800)
    up, up_gff = legacy_bsseq(upstream_tree, tmp_path / "upstream", ref, reads)
    pa, _ = legacy_bsseq(working_tree, tmp_path / "patched", ref, reads)
    leg = run_dzmeth(tmp_path / "dz_legacy", ref, [reads], "--legacy")
    cor = run_dzmeth(tmp_path / "dz_corrected", ref, [reads])
    # the data set must exercise every single-end pairing class
    for cls in ("U/U", "U/NM", "U/R", "R/U", "R/R", "NM/U", "R/NM"):
        assert f"\t{cls}\t" in up_gff, f"pairing class {cls} not exercised"
    assert len(up) > 500
    assert leg == up                        # historical behaviour, exactly
    assert cor == pa                        # corrected behaviour == patched Perl tools
    assert cor != leg
