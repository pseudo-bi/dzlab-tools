"""Tests for the user-facing behaviour documented in README.md and docs/tutorial.md.

* the tutorial data set regenerates identically and gives the documented results;
* the documented metagene geometry (bins, strands, stop flags);
* output-directory and temporary-directory safety;
* the plotting script.
Tests that align reads need bowtie 1 (on PATH, via DZMETH_BOWTIE, or in the legacy image).
"""
import gzip
import hashlib
import os
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

from conftest import REPO, have_apptainer
from dzmeth_helpers import dzmeth, ensure_bscall, read_sites_tsv

TUTORIAL = REPO / "examples" / "tutorial"

HAVE_BOWTIE = bool(os.environ.get("DZMETH_BOWTIE") or shutil.which("bowtie") or have_apptainer())
needs_bowtie = pytest.mark.skipif(not HAVE_BOWTIE, reason="bowtie 1 is not available")


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def run_tutorial(out, *extra, annotation=True):
    args = ["run", "--reads", TUTORIAL / "reads.fastq.gz", "--reference", TUTORIAL / "reference.fa",
            "--out-dir", out, "--threads", "4"]
    if annotation:
        args += ["--annotation", TUTORIAL / "genes.gff"]
    return dzmeth(*args, *extra, check=False)


@pytest.fixture(scope="module")
def tutorial_run(tmp_path_factory):
    if not HAVE_BOWTIE:
        pytest.skip("bowtie 1 is not available")
    out = tmp_path_factory.mktemp("tutorial") / "out"
    res = run_tutorial(out)
    assert res.returncode == 0, res.stderr
    return out


# ---------------------------------------------------------------------------
# tutorial data and results
# ---------------------------------------------------------------------------

def test_tutorial_data_regenerate_identically(tmp_path):
    subprocess.run([sys.executable, str(TUTORIAL / "make_example_data.py"), str(tmp_path)], check=True,
                   stdout=subprocess.DEVNULL)
    for name in ("reference.fa", "genes.gff", "annotation.gff", "reads.fastq.gz", "truth.tsv"):
        assert sha(tmp_path / name) == sha(TUTORIAL / name), name


def test_tutorial_data_are_small_and_self_contained():
    total = sum(p.stat().st_size for p in TUTORIAL.iterdir())
    assert total < 2_000_000
    with gzip.open(TUTORIAL / "reads.fastq.gz", "rt") as fh:
        lines = fh.read().splitlines()
    assert len(lines) == 4 * 26000
    assert {len(s) for s in lines[1::4]} == {76}
    assert all(h.endswith("/1") for h in lines[0::4])      # the Perl tools need /1; dzmeth does not


@needs_bowtie
def test_tutorial_documented_counts(tutorial_run):
    summary = dict(l.split("\t") for l in (tutorial_run / "call_summary.tsv").read_text().splitlines()[1:])
    assert summary["reads"] == "26000"
    assert summary["pairs_U/U"] == "25692"
    assert (summary["sites_CG"], summary["sites_CHG"], summary["sites_CHH"]) == ("12686", "9475", "27857")
    assert (summary["calls_C"], summary["calls_T"]) == ("75021", "418023")
    sites = read_sites_tsv(tutorial_run / "sites.tsv.gz")
    assert len(sites) == 50018
    row = (tutorial_run / "loci" / "loci_CG.tsv").read_text().splitlines()[1].split("\t")
    assert row == ["chr1", "gene01", "1800", "2873", "CG", "126", "695", "544"]


@needs_bowtie
def test_tutorial_metagene_recovers_the_simulated_profile(tutorial_run):
    rows = [l.split("\t") for l in (tutorial_run / "ends" / "CG_5.average.tsv").read_text().splitlines()[1:]]
    mean = {int(r[0]): float(r[1]) for r in rows if r[1] != "NA" and int(r[5]) >= 5}
    assert all(mean[b] < 0.15 for b in range(-1100, 0, 100))          # hypomethylated around the TSS
    assert all(mean[b] > 0.55 for b in range(400, 1100, 100))         # methylated gene body
    assert all(0.2 < mean[b] < 0.5 for b in range(-3000, -1300, 100))  # background upstream


@needs_bowtie
def test_stop_flag_changes_the_documented_gene_counts(tutorial_run, tmp_path):
    n = {}
    for flag in (6, 2):
        out = tmp_path / f"f{flag}.tsv"
        dzmeth("ends", tutorial_run / "sites.tsv.gz", "--annotation", TUTORIAL / "genes.gff", "--context", "CG",
               "--end", 5, "--stop-flag", flag, "--out", out)
        n[flag] = len(out.read_text().splitlines())
    assert n == {6: 15, 2: 17}


@needs_bowtie
@pytest.mark.parametrize("length,left,right", [(50, "1 30", "31 50"), (100, "1 60", "61 100")])
def test_other_read_lengths(tmp_path, length, left, right):
    data = tmp_path / "data"
    subprocess.run([sys.executable, str(TUTORIAL / "make_example_data.py"), str(data), "--read-length", str(length)],
                   check=True, stdout=subprocess.DEVNULL)
    res = dzmeth("run", "--reads", data / "reads.fastq.gz", "--reference", data / "reference.fa",
                 "--out-dir", tmp_path / "out", "--threads", "4", "--read-size", length,
                 "--left-splice", *left.split(), "--right-splice", *right.split())
    sites = read_sites_tsv(tmp_path / "out" / "sites.tsv.gz")
    assert 49000 < len(sites) < 51000


# ---------------------------------------------------------------------------
# documented metagene geometry (no alignment needed)
# ---------------------------------------------------------------------------

def make_table(path, positions):
    rows = ["chrom\tpos\tstrand\tcontext\tc\tt"]
    for pos, c in positions:
        rows.append(f"chr1\t{pos}\t+\tCG\t{c}\t{10 - c}")
    Path(path).write_text("\n".join(rows) + "\n")


def profile(tmp_path, positions, end, gff_lines, *extra):
    ensure_bscall()
    sites, gff, out = tmp_path / "s.tsv", tmp_path / "g.gff", tmp_path / "e.tsv"
    make_table(sites, positions)
    gff.write_text("".join(f"chr1\tx\tgene\t{s}\t{e}\t.\t{st}\t.\tID={i}\n" for i, s, e, st in gff_lines))
    dzmeth("ends", sites, "--annotation", gff, "--end", end, "--out", out, "--overwrite", *extra)
    result = {}
    for line in out.read_text().splitlines():
        f = line.split("\t")
        result[f[0]] = {i - 50: float(v) for i, v in enumerate(f[1:]) if v != "na"}
    return result


GENES = [("plus", 10001, 12000, "+"), ("minus", 30001, 32000, "-")]


def test_bins_at_the_5prime_end_of_plus_and_minus_genes(tmp_path):
    plus = [(9901, 1), (9999, 2), (10000, 3), (10001, 4), (10100, 5), (10101, 6), (11901, 7)]
    minus = [(32100, 1), (32001, 2), (32000, 3), (31999, 4), (31901, 5), (31900, 6), (30100, 7)]
    res = profile(tmp_path, plus + minus, 5, GENES, "--stop-flag", 0)
    # + gene: the first base (10001) starts bin 0
    assert res["plus"] == pytest.approx({-1: 0.2, 0: 0.45, 1: 0.6, 19: 0.7})
    # - gene: the first base (32000) is the last base of bin -1 (the documented 1-bp offset)
    assert res["minus"] == pytest.approx({-2: 0.1, -1: 0.25, 0: 0.5, 18: 0.7})


def test_bins_at_the_3prime_end_of_plus_and_minus_genes(tmp_path):
    plus = [(11999, 1), (12000, 2), (12001, 3), (12099, 4), (12100, 5), (12101, 6)]
    minus = [(30101, 1), (30100, 2), (30002, 3), (30001, 4), (30000, 5), (29902, 6), (29901, 7), (29900, 8)]
    res = profile(tmp_path, plus + minus, 3, GENES, "--stop-flag", 0)
    assert res["plus"] == pytest.approx({-1: 0.1, 0: 0.3, 1: 0.55})      # last base 12000 is in bin 0
    assert res["minus"] == pytest.approx({-2: 0.1, -1: 0.3, 0: 0.6, 1: 0.8})   # last base 30001 is in bin -1


def test_stop_flag_6_leaves_no_data_next_to_the_anchor_of_a_short_gene(tmp_path):
    # a 1,074-bp minus gene: the flag-6 region starts 1,500 bp after the gene's start, i.e. beyond its 5' end
    gene = [("short", 1800, 2873, "-")]
    near = [(2874 + 50, 5), (3300 + 50, 7)]       # 5' flank: 50 bp and 477 bp beyond the 5' end (2873)
    res6 = profile(tmp_path, near, 5, gene, "--stop-flag", 6)
    res2 = profile(tmp_path, near, 5, gene, "--stop-flag", 2)
    assert list(res6["short"].values()) == [0.7]            # only the site inside the region (>= 3300)
    assert sorted(res2["short"].values()) == [0.5, 0.7]


def test_missing_bins_are_na_and_means_are_not_coverage_weighted(tmp_path):
    ensure_bscall()
    sites = tmp_path / "s.tsv"
    # one cytosine with 1 of 1 reads methylated and one with 1 of 100: unweighted mean is 0.505
    Path(sites).write_text("chrom\tpos\tstrand\tcontext\tc\tt\nchr1\t10010\t+\tCG\t1\t0\nchr1\t10020\t+\tCG\t1\t99\n")
    gff = tmp_path / "g.gff"
    gff.write_text("chr1\tx\tgene\t10001\t12000\t.\t+\t.\tID=g1\n")
    out = tmp_path / "e.tsv"
    dzmeth("ends", sites, "--annotation", gff, "--end", 5, "--stop-flag", 0, "--out", out)
    fields = out.read_text().rstrip("\n").split("\t")
    assert fields[0] == "g1" and fields.count("na") == 99
    assert float(fields[1 + 50]) == pytest.approx(0.505)       # both sites are in bin 0


# ---------------------------------------------------------------------------
# safety
# ---------------------------------------------------------------------------

@needs_bowtie
def test_existing_results_are_never_overwritten_silently(tutorial_run, tmp_path):
    out = tmp_path / "out"
    assert run_tutorial(out).returncode == 0
    before = {p.name: sha(p) for p in out.iterdir() if p.is_file() and p.name != "dzmeth.log"}
    res = run_tutorial(out)
    assert res.returncode != 0 and "refusing to overwrite" in res.stderr + res.stdout
    after = {p.name: sha(p) for p in out.iterdir() if p.is_file() and p.name != "dzmeth.log"}
    assert before == after
    res = run_tutorial(out, "--overwrite")
    assert res.returncode == 0
    assert read_sites_tsv(out / "sites.tsv.gz") == read_sites_tsv(tutorial_run / "sites.tsv.gz")


def test_single_file_commands_refuse_to_overwrite(tmp_path):
    ensure_bscall()
    sites = tmp_path / "s.tsv"
    make_table(sites, [(100, 3), (110, 4)])
    target = tmp_path / "w.tsv"
    target.write_text("precious\n")
    res = dzmeth("windows", sites, "--out", target, check=False)
    assert res.returncode != 0 and target.read_text() == "precious\n"
    assert dzmeth("windows", sites, "--out", target, "--overwrite", check=False).returncode == 0
    assert target.read_text().startswith("chrom\tstart")


@needs_bowtie
def test_temp_dir_with_other_files_is_not_deleted(tmp_path):
    scratch = tmp_path / "scratch"
    (scratch / "sub").mkdir(parents=True)
    (scratch / "notes.txt").write_text("keep me")
    (scratch / "sub" / "data.txt").write_text("keep me too")
    res = run_tutorial(tmp_path / "out", "--temp-dir", scratch, annotation=False)
    assert res.returncode == 0, res.stderr
    assert sorted(p.name for p in scratch.iterdir()) == ["notes.txt", "sub"]
    assert (scratch / "notes.txt").read_text() == "keep me"
    assert (scratch / "sub" / "data.txt").read_text() == "keep me too"


@needs_bowtie
def test_existing_tmp_directory_in_output_is_not_deleted(tmp_path):
    out = tmp_path / "out"
    (out / "tmp").mkdir(parents=True)
    (out / "tmp" / "mine.txt").write_text("mine")
    assert run_tutorial(out, annotation=False).returncode == 0
    assert (out / "tmp" / "mine.txt").read_text() == "mine"
    assert not any(p.name.startswith("dzmeth-tmp-") for p in out.iterdir())


@needs_bowtie
def test_temp_files_are_removed_after_a_failed_run_and_kept_on_request(tmp_path):
    bad = tmp_path / "bad.fastq"
    bad.write_text("@r1\nACGTACGTAC\n+\nIIIIIIIIII\n")
    res = dzmeth("run", "--reads", bad, "--reference", TUTORIAL / "reference.fa", "--out-dir", tmp_path / "out",
                 "--threads", "2", check=False)
    assert res.returncode != 0
    assert "all reads must have exactly the same length" in res.stderr
    assert not list((tmp_path / "out").glob("dzmeth-tmp-*"))
    res = run_tutorial(tmp_path / "out2", "--keep-temp", annotation=False)
    assert res.returncode == 0 and list((tmp_path / "out2").glob("dzmeth-tmp-*"))


@needs_bowtie
def test_index_from_another_reference_is_refused(tmp_path):
    idx = tmp_path / "idx"
    dzmeth("index", TUTORIAL / "reference.fa", "--out-dir", idx)
    other = tmp_path / "reference.fa"          # same file name, different content
    other.write_text(">chr1\n" + "ACGTTGCA" * 100 + "\n")
    res = dzmeth("run", "--reads", TUTORIAL / "reads.fastq.gz", "--reference", other, "--index-dir", idx,
                 "--out-dir", tmp_path / "out", "--threads", "2", check=False)
    assert res.returncode != 0 and "different file" in res.stderr
    # the same reference again is accepted (and not rebuilt)
    res = dzmeth("index", TUTORIAL / "reference.fa", "--out-dir", idx)
    assert "already exists" in res.stderr


def test_warning_when_annotation_names_do_not_match_the_data(tmp_path):
    ensure_bscall()
    sites = tmp_path / "s.tsv"
    make_table(sites, [(10100, 3)])
    gff = tmp_path / "g.gff"
    gff.write_text("Chr1\tx\tgene\t10001\t12000\t.\t+\t.\tID=g1\n")           # case differs: fine
    res = dzmeth("loci", sites, "--annotation", gff, "--out", tmp_path / "a.tsv")
    assert "WARNING" not in res.stderr
    gff.write_text("scaffold9\tx\tgene\t10001\t12000\t.\t+\t.\tID=g1\n")
    res = dzmeth("loci", sites, "--annotation", gff, "--out", tmp_path / "b.tsv")
    assert "none of the annotation sequence names" in res.stderr


# ---------------------------------------------------------------------------
# plotting script and documentation
# ---------------------------------------------------------------------------

@pytest.mark.skipif(shutil.which("Rscript") is None, reason="R is not installed")
def test_plot_script_makes_a_figure_and_does_not_overwrite(tutorial_run, tmp_path):
    out = tmp_path / "plot.png"
    cmd = ["Rscript", str(REPO / "scripts" / "plot_metagene.R"), "--out", str(out),
           "--tss", f"a={tutorial_run}/ends/CG_5.average.tsv", "--tts", f"a={tutorial_run}/ends/CG_3.average.tsv"]
    assert subprocess.run(cmd, capture_output=True, text=True).returncode == 0
    assert out.read_bytes()[:8] == b"\x89PNG\r\n\x1a\n"
    again = subprocess.run(cmd, capture_output=True, text=True)
    assert again.returncode != 0 and "refusing to overwrite" in again.stderr


def test_plot_script_contains_no_project_specific_names():
    text = (REPO / "scripts" / "plot_metagene.R").read_text().lower()
    for word in ("zemach", "arabidopsis", "tair", "/mnt/", "/home/", "endosperm"):
        assert word not in text


def test_readme_has_the_ai_acknowledgment():
    text = " ".join((REPO / "README.md").read_text().split())
    assert ("AI-assisted development tools, including Claude Code and ChatGPT, were used during implementation, "
            "testing, and validation.") in text
