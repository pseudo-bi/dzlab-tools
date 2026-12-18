"""Unit, edge-case and differential tests of the dzmeth Python modules.

Tests marked `legacy` compare against the original Perl tools (upstream and/or
patched working tree) run in the legacy Apptainer image on randomly generated
inputs; the others need nothing but Python.
"""
import gzip
import math
import random
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from conftest import run_legacy
from dzmeth import average, ends, io, loci, reference, windows
from legacy_io import read_window_gff


def site(chrom, pos, c, t):
    score = f"{c / (c + t):g}" if c + t else "0"
    return f"{chrom}\tdzlab\twindow\t{pos}\t{pos}\t{score}\t.\t.\tc={c}; n=1; t={t}\n"


def sites_df(rows):
    return pd.DataFrame(rows, columns=["chrom", "pos", "strand", "context", "c", "t"])


# ---------------------------------------------------------------------------
# io
# ---------------------------------------------------------------------------

def test_legacy_score_strings_match_printf_g():
    rng = np.random.default_rng(0)
    c = rng.integers(0, 50, 2000)
    t = rng.integers(0, 50, 2000)
    got = io.legacy_score_strings(c, t)
    for a, b, s in zip(c, t, got):
        assert s == ("%g" % (a / (a + b)) if a + b else "0")
    assert np.allclose(io.legacy_scores(c, t), [float(s) for s in got])


@pytest.mark.parametrize("suffix", [".tsv", ".tsv.gz"])
def test_sites_roundtrip_plain_and_gzip(tmp_path, suffix):
    df = sites_df([("chr1", 5, "+", "CG", 3, 1), ("chr1", 9, "-", "CHH", 0, 2), ("Chr2", 1, "+", "CHG", 1, 0)])
    path = tmp_path / f"s{suffix}"
    io.write_sites(df, path)
    if suffix.endswith(".gz"):
        assert gzip.open(path, "rt").readline().startswith("chrom\tpos")
    back = io.read_sites(path)
    assert back.astype({"chrom": str, "strand": str, "context": str}).equals(df)


def test_read_sites_rejects_bad_tables(tmp_path):
    (tmp_path / "a.tsv").write_text("chrom\tpos\tc\tt\nchr1\t1\t1\t1\n")
    with pytest.raises(ValueError, match="missing columns"):
        io.read_sites(tmp_path / "a.tsv")
    (tmp_path / "b.tsv").write_text("chrom\tpos\tstrand\tcontext\tc\tt\nchr1\t1\t+\tCG\t-1\t1\n")
    with pytest.raises(ValueError, match="negative"):
        io.read_sites(tmp_path / "b.tsv")


def test_read_gff_sites_lowercases_and_parses_counts(tmp_path):
    (tmp_path / "x.gff").write_text("# comment\n" + site("Chr1", 7, 2, 1) +
                                    "chr1\tdzlab\tCG\t9\t9\t.\t+\t.\tc=0;t=0\n")
    g = io.read_gff_sites(tmp_path / "x.gff")
    assert list(g["chrom"].astype(str)) == ["chr1", "chr1"]
    assert list(g["c"]) == [2, 0] and list(g["t"]) == [1, 0]
    assert g["score"].iloc[0] == pytest.approx(2 / 3, rel=1e-5) and math.isnan(g["score"].iloc[1])


# ---------------------------------------------------------------------------
# windows
# ---------------------------------------------------------------------------

@pytest.mark.parametrize("upper,legacy,expected", [
    (100, False, [(1, 50), (51, 100)]),
    (101, False, [(1, 50), (51, 100), (101, 101)]),     # final 1-bp window kept
    (101, True, [(1, 50), (51, 100)]),                  # historical: dropped
    (102, True, [(1, 50), (51, 100), (101, 102)]),
    (1, False, [(1, 1)]),
    (49, False, [(1, 49)]),
    (0, False, []),
])
def test_window_bounds(upper, legacy, expected):
    s, e = windows.window_bounds(upper, 50, 50, legacy)
    assert list(zip(s.tolist(), e.tolist())) == expected


def test_window_bounds_overlapping_steps():
    s, e = windows.window_bounds(10, 4, 2)
    assert list(zip(s.tolist(), e.tolist())) == [(1, 4), (3, 6), (5, 8), (7, 10), (9, 10)]


def test_aggregate_is_inclusive_at_both_ends():
    pos = np.array([1, 50, 51, 100])
    n, c, t = windows.aggregate(pos, np.array([1, 2, 4, 8]), np.array([0, 1, 0, 1]),
                                np.array([1, 51]), np.array([50, 100]))
    assert n.tolist() == [2, 2] and c.tolist() == [3, 12] and t.tolist() == [1, 1]


def test_compute_windows_contexts_strands_and_zero_coverage():
    df = sites_df([
        ("chr1", 3, "+", "CG", 1, 1), ("chr1", 4, "-", "CG", 2, 0),      # both strands of a CpG
        ("chr1", 60, "+", "CHH", 0, 3), ("chr1", 70, "+", "CHH", 0, 0),  # zero coverage ignored
        ("chr2", 1, "-", "CHG", 1, 0),
    ])
    w = windows.compute_windows(df, 50)
    got = {(r.chrom, r.context, r.start, r.end): (r.n, r.c, r.t) for r in w.itertuples()}
    assert got == {("chr1", "CG", 1, 4): (2, 3, 1),
                   ("chr1", "CHH", 1, 50): (0, 0, 0), ("chr1", "CHH", 51, 60): (1, 0, 3),
                   ("chr2", "CHG", 1, 1): (1, 1, 0)}


def test_compute_windows_requires_sorted_unique_positions():
    df = sites_df([("chr1", 9, "+", "CG", 1, 0), ("chr1", 3, "+", "CG", 1, 0)])
    with pytest.raises(ValueError, match="sorted"):
        windows.compute_windows(df, 10)
    dup = sites_df([("chr1", 3, "+", "CG", 1, 0), ("chr1", 3, "+", "CG", 1, 0)])
    with pytest.raises(ValueError, match="sorted"):
        windows.compute_windows(dup, 10)


def test_compute_windows_empty():
    assert len(windows.compute_windows(sites_df([]), 50)) == 0


@pytest.mark.legacy
@pytest.mark.parametrize("seed", range(3))
def test_windows_match_patched_window_gff(working_tree, tmp_path, seed):
    rng = random.Random(seed)
    positions = sorted(rng.sample(range(1, 3000), 300))
    rows = [("chr1", p, "+", "CG", rng.randint(0, 6), rng.randint(0, 6)) for p in positions]
    rows = [r for r in rows if r[4] + r[5]]
    (tmp_path / "s.gff").write_text("".join(site("chr1", p, c, t) for _, p, _, _, c, t in rows))
    for width, step in ((50, 50), (100, 25), (1, 1)):
        out = tmp_path / f"w{width}_{step}.gff"
        run_legacy(working_tree, ["window_gff.pl", "s.gff", "--width", width, "--step", step,
                                  "--no-skip", "--output", out.name], cwd=tmp_path)
        w = windows.compute_windows(sites_df(rows), width, step)
        assert "".join(windows.legacy_window_lines(w, "chr1")) == out.read_text()


# ---------------------------------------------------------------------------
# loci
# ---------------------------------------------------------------------------

def test_loci_several_ranges_and_boundaries(tmp_path):
    (tmp_path / "loci.gff").write_text(
        "chr1\tt\texon\t5\t15\t.\t+\t.\tID=X\n"
        "chr1\tt\texon\t55\t75\t.\t+\t.\tID=X\n"
        "Chr1\tt\tgene\t70\t70\t.\t-\t.\tID=Y;Note=a\n"
        "chr1\tt\tgene\t200\t300\t.\t-\t.\tID=Z\n")                       # no data -> not reported
    ann = loci.read_loci(tmp_path / "loci.gff")
    rec = pd.DataFrame({"chrom": "chr1", "pos": [10, 20, 30, 40, 50, 60, 70], "c": 1, "t": 0})
    got = loci.compute_loci(rec, ann)
    assert got.values.tolist() == [["chr1", "X", 5, 75, 3, 3, 0], ["chr1", "Y", 70, 70, 1, 1, 0]]


def test_read_loci_rejects_malformed(tmp_path):
    (tmp_path / "a.gff").write_text("chr1\tt\tgene\t5\n")
    with pytest.raises(ValueError, match="malformed"):
        loci.read_loci(tmp_path / "a.gff")
    (tmp_path / "b.gff").write_text("chr1\tt\tgene\t9\t5\t.\t+\t.\tID=a\n")
    with pytest.raises(ValueError, match="end < start"):
        loci.read_loci(tmp_path / "b.gff")


@pytest.mark.legacy
def test_loci_match_patched_window_gff(working_tree, tmp_path):
    rng = random.Random(7)
    positions = sorted(rng.sample(range(1, 5000), 400))
    rows = [(p, rng.randint(0, 5), rng.randint(0, 5)) for p in positions]
    rows = [r for r in rows if r[1] + r[2]]
    (tmp_path / "s.gff").write_text("".join(site("chr1", p, c, t) for p, c, t in rows))
    genes = []
    for k in range(25):
        s = rng.randint(1, 4800)
        genes.append(f"chr1\tt\tgene\t{s}\t{s + rng.randint(0, 300)}\t.\t+\t.\tID=G{k:02d};Note=n\n")
    (tmp_path / "g.gff").write_text("".join(genes))
    run_legacy(working_tree, ["window_gff.pl", "s.gff", "--gff", "g.gff", "--tag", "ID", "--output", "o.gff"],
               cwd=tmp_path)
    rec = pd.DataFrame(rows, columns=["pos", "c", "t"]).assign(chrom="chr1")
    got = loci.legacy_locus_lines(loci.compute_loci(rec, loci.read_loci(tmp_path / "g.gff")))
    assert "".join(got) == (tmp_path / "o.gff").read_text()


# ---------------------------------------------------------------------------
# reference conversion
# ---------------------------------------------------------------------------

def random_fasta(rng):
    out = []
    for k in range(3):
        out.append(f">seq{k} description {k}\n")
        seq = "".join(rng.choice("ACGTNacgtnWYRKMS") for _ in range(rng.randint(1, 400)))
        width = rng.choice([60, 79, 80, 81])
        out += [seq[i:i + width] + "\n" for i in range(0, len(seq), width)]
    return "".join(out)


def test_c2t_converts_only_lines_starting_with_acgtn():
    assert reference.c2t(b">chr C\nACCT\nWCCT\nnCc\n") == b">chr C\nATTT\nWCCT\nnTt\n"


def test_rcfas_reverse_complement_layout():
    out = reference.rcfas(b">a desc\nACGTT\n>b\nGG\n")
    assert out == b">a\nACGTT\n>b\nGG\n>RC_a\nAACGT\n>RC_b\nCC"


@pytest.mark.legacy
@pytest.mark.parametrize("seed", range(3))
def test_reference_conversion_matches_original_scripts(upstream_tree, tmp_path, seed):
    data = random_fasta(random.Random(seed))
    (tmp_path / "r.fa").write_text(data)
    with open(tmp_path / "r.fa.rc", "w") as fh:
        run_legacy(upstream_tree, ["rcfas.pl", "r.fa"], cwd=tmp_path, stdout=fh)
    with open(tmp_path / "r.fa.c2t", "w") as fh:
        run_legacy(upstream_tree, ["convert.pl", "c2t", "r.fa.rc"], cwd=tmp_path, stdout=fh)
    assert reference.rcfas(data.encode()) == (tmp_path / "r.fa.rc").read_bytes()
    assert reference.c2t(reference.rcfas(data.encode())) == (tmp_path / "r.fa.c2t").read_bytes()


# ---------------------------------------------------------------------------
# gene ends
# ---------------------------------------------------------------------------

ENDS_GENES = (
    "chr1\tt\tgene\t1000\t2000\t.\t+\t.\tID=g1;Note=x\n"
    "chr1\tt\tgene\t5000\t6000\t.\t-\t.\tID=g2;Note=x\n"
    "chr1\tt\tgene\t9000\t10000\t.\t+\t.\tID=g3;Note=x\n"
)
ENDS_SITES = [(950, 1, 3), (960, 1, 1), (1150, 3, 1), (6050, 1, 1), (5850, 1, 0),
              (8950, 0, 1), (9150, 1, 1), (3000, 1, 1)]


def run_ends(gff_text, sites, tmp_path, end=5, d=500, b=100, flag=6, k=200, legacy=False):
    (tmp_path / "genes.gff").write_text(gff_text)
    ann = ends.read_annotation(tmp_path / "genes.gff")
    reg = ends.build_regions(ann, end, d, flag, k, legacy_last_locus=legacy)
    rec = {"chrom": np.array(["chr1"] * len(sites), dtype=object),
           "start": np.array([s[0] for s in sites]), "end": np.array([s[0] for s in sites]),
           "score": io.legacy_scores([s[1] for s in sites], [s[2] for s in sites])}
    names, mat = ends.ends_profile(rec, reg, end, b, d)
    return {l.split("\t")[0]: l.rstrip("\n").split("\t")[1:] for l in ends.format_ends(names, mat)}


def expected_row(*bins):
    row = ["na"] * 10
    for b, v in bins:
        row[b] = f"{v:g}"
    return row


def test_ends_bins_strands_and_last_gene(tmp_path):
    g1 = expected_row((4, (0.25 + 0.5) / 2), (6, 0.75))
    g2 = expected_row((4, 0.5), (6, 1.0))
    g3 = expected_row((4, 0.0), (6, 0.5))
    assert run_ends(ENDS_GENES, ENDS_SITES, tmp_path) == {"g1": g1, "g2": g2, "g3": g3}
    assert run_ends(ENDS_GENES, ENDS_SITES, tmp_path, legacy=True) == {"g1": g1, "g2": g2}


def test_ends_empty_input(tmp_path):
    assert run_ends(ENDS_GENES, [], tmp_path) == {}


def test_ends_rejects_unknown_flag(tmp_path):
    with pytest.raises(ValueError, match="not implemented"):
        run_ends(ENDS_GENES, ENDS_SITES, tmp_path, flag=3)


def random_genes(rng, n=40, length=60000):
    out = []
    for k in range(n):
        s = rng.randint(1, length)
        out.append(f"chr1\tt\tgene\t{s}\t{s + rng.randint(50, 4000)}\t.\t{rng.choice('+-')}\t.\t"
                   f"ID=AT{k:03d};Note=x\n")
    return "".join(out)


@pytest.mark.legacy
@pytest.mark.parametrize("flag,end", [(0, 5), (2, 5), (6, 5), (0, 3), (2, 3), (6, 3)])
def test_ends_match_original_tool(upstream_tree, working_tree, tmp_path, flag, end):
    """Random overlapping genes and sites; legacy mode == upstream, corrected == patched."""
    rng = random.Random(flag * 10 + end)
    genes = random_genes(rng)
    sites = [(p, rng.randint(0, 4), rng.randint(0, 4)) for p in sorted(rng.sample(range(1, 65000), 3000))]
    sites = [s for s in sites if s[1] + s[2]]
    (tmp_path / "s.gff").write_text("".join(site("chr1", p, c, t) for p, c, t in sites))
    (tmp_path / "genes.gff").write_text(genes)
    for tree, legacy in ((upstream_tree, True), (working_tree, False)):
        out = tmp_path / f"o_{legacy}.tsv"
        run_legacy(tree, ["ends_analysis.pl", "-g", "genes.gff", "-b", "100", "-d", "1000", "-s", flag,
                          "-k", "300", f"-{end}", "-x", "ID", "-o", out.name, "s.gff"], cwd=tmp_path)
        expected = {l.split("\t")[0]: l.split("\t")[1:] for l in out.read_text().splitlines()}
        assert len(expected) > 5
        got = run_ends(genes, sites, tmp_path, end=end, d=1000, b=100, flag=flag, k=300, legacy=legacy)
        got = {k: v[:20] for k, v in got.items()}
        assert got == expected


# ---------------------------------------------------------------------------
# averages
# ---------------------------------------------------------------------------

def test_bin_stats_statistics_descriptive_conventions():
    assert average.bin_stats([]) is None
    assert average.bin_stats([0.3]) == (0.3, 0.0, 0.0, 0.0, 1, 0.3, 0.3, 0.3)
    mean, std, var, ste, n, q1, q2, q3 = average.bin_stats([4.0, 1.0, 3.0, 2.0])
    assert (mean, n, q1, q2, q3) == (2.5, 4, 2.0, 3.0, 4.0)        # sorted[int(n/4)] etc.
    assert var == pytest.approx(5 / 3) and ste == pytest.approx(math.sqrt(5 / 3) / 2)
    for vals in ([0.1] * 7, [0.7, 0.7, 0.7]):                      # cancellation: clamped, never negative
        assert average.bin_stats(vals)[2] >= 0.0


@pytest.mark.legacy
def test_average_matches_patched_tool(working_tree, tmp_path):
    rng = random.Random(3)
    rows = []
    for g in range(300):
        vals = ["na" if rng.random() < 0.3 else "%g" % rng.random() for _ in range(10)]
        vals[7] = "na"                                       # an empty bin
        rows.append(f"G{g}\t" + "\t".join(vals) + "\n")
    rows.append("H\t" + "\t".join(["na"] * 8 + ["0.5", "na"]) + "\n")   # bin 8: one extra value
    (tmp_path / "x.ends").write_text("".join(rows))
    res = run_legacy(working_tree, ["average_ends_new.pl", "-s", "10", "-w", "100", "x.ends"], cwd=tmp_path)
    expected = res.stdout if isinstance(res.stdout, str) else res.stdout.decode()
    got = average.average_lines(average.read_ends(tmp_path / "x.ends"), 10, 100)
    assert "".join(got) == expected
