"""Targeted regression tests for individual original Perl tools.

Each test runs the immutable upstream version and the patched working-tree
version on the same small fixture.  Fixes that must not change numerical
results are checked for identical output; intentional corrections are checked
against independently derived expectations.
"""
from pathlib import Path

import pytest

from conftest import PILOT_LEGACY, run_legacy, need
from legacy_io import read_window_gff

pytestmark = pytest.mark.legacy


def write(path, rows):
    Path(path).write_text("".join("\t".join(map(str, r)) + "\n" for r in rows))
    return path


def site(chrom, pos, c, t):
    score = f"{c / (c + t):g}" if c + t else "0"
    return (chrom, "dzlab", "window", pos, pos, score, ".", ".", f"c={c}; n=1; t={t}")


def window(tree, tmp, args, name):
    out = tmp / f"{name}.out"
    res = run_legacy(tree, ["window_gff.pl", *args, "--output", out], cwd=tmp)
    return out, res.stderr


# --------------------------------------------------------------------------
# window_gff.pl
# --------------------------------------------------------------------------

def test_window_gff_warnings_removed_without_changing_output(upstream_tree, working_tree, tmp_path):
    data = write(tmp_path / "sites.gff",
                 [site("chr1", p, p % 3, 1) for p in (3, 7, 49, 50, 51, 120, 149)])
    args = [data, "--width", "50", "--step", "50", "--no-skip"]
    up, up_err = window(upstream_tree, tmp_path, args, "up")
    pa, pa_err = window(working_tree, tmp_path, args, "pa")
    assert "uninitialized" in up_err                      # historical warnings
    assert "uninitialized" not in pa_err
    assert up.read_text() == pa.read_text()


@pytest.mark.realdata
@pytest.mark.slow
def test_window_gff_pilot_outputs_unchanged(upstream_tree, working_tree, tmp_path):
    """Merging and windowing a real pilot single-c file gives identical results."""
    src = need(PILOT_LEGACY / "single-c" / "WT_roots-chr1.single-c-CG.gff")
    hist_merged = PILOT_LEGACY / "single-c" / "WT_roots-chr1.single-c-CG.gff.merged"
    hist_w50 = PILOT_LEGACY / "windows" / "WT_roots-chr1.w50-CG.gff"
    merged, err = window(working_tree, tmp_path, [src, "--width", "1", "--step", "1"], "merged")
    assert "uninitialized" not in err
    assert merged.read_bytes() == hist_merged.read_bytes()
    w50, err = window(working_tree, tmp_path, [merged, "--width", "50", "--step", "50", "--no-skip"], "w50")
    assert "uninitialized" not in err
    hist = hist_w50.read_text().splitlines()
    new = w50.read_text().splitlines()
    # identical except for the corrected final 1-bp window (see next test)
    assert new[:len(hist)] == hist
    assert len(new) - len(hist) in (0, 1)


def test_window_gff_locus_with_several_ranges_uses_all_ranges(upstream_tree, working_tree, tmp_path):
    """A locus made of several ranges (e.g. two exons with the same ID).

    Upstream kept the narrowed binary-search bounds of the first range when
    searching the second one and silently missed its data.
    """
    data = write(tmp_path / "sites.gff", [site("chr1", p, 1, 0) for p in (10, 20, 30, 40, 50, 60, 70)])
    loci = write(tmp_path / "loci.gff", [
        ("chr1", "t", "exon", 5, 15, ".", "+", ".", "ID=X"),
        ("chr1", "t", "exon", 55, 75, ".", "+", ".", "ID=X"),
    ])
    args = [data, "--gff", loci]
    up, _ = window(upstream_tree, tmp_path, args, "up")
    pa, err = window(working_tree, tmp_path, args, "pa")
    (u,), (p,) = read_window_gff(up), read_window_gff(pa)
    assert u[4]["c"] == "1"                          # historical: second exon missed
    assert (p[1], p[2], p[4]["c"], p[4]["n"]) == (5, 75, "3", "3")   # 10, 60, 70
    assert "uninitialized" not in err


def test_window_gff_keeps_final_one_bp_window(upstream_tree, working_tree, tmp_path):
    """When the last record lies at step*k + 1 the final 1-bp window was dropped."""
    data = write(tmp_path / "sites.gff", [site("chr1", 3, 1, 1), site("chr1", 101, 2, 0)])
    args = [data, "--width", "50", "--step", "50", "--no-skip"]
    up, _ = window(upstream_tree, tmp_path, args, "up")
    pa, _ = window(working_tree, tmp_path, args, "pa")
    u, p = read_window_gff(up), read_window_gff(pa)
    assert [(r[1], r[2]) for r in u] == [(1, 50), (51, 100)]           # site 101 lost
    assert [(r[1], r[2]) for r in p] == [(1, 50), (51, 100), (101, 101)]
    assert p[:2] == u
    assert p[2][4] == {"c": "2", "n": "1", "t": "0"} and p[2][3] == "1"


# --------------------------------------------------------------------------
# ends_analysis.pl
# --------------------------------------------------------------------------
# Three genes on one chromosome; flag 6, 5' ends, 100 bp bins, 500 bp distance
# (10 bins), stop distance 200.  Expected bins derived by hand:
#   g1 (+, 1000-2000): region [500,1500], bin = int((pos - 500) / 100)
#   g2 (-, 5000-6000): region [5500,6500], bin = 9 - int((pos - 5500) / 100)
#   g3 (+, 9000-10000, last gene): region [8500,9500]
ENDS_GENES = [
    ("chr1", "t", "gene", 1000, 2000, ".", "+", ".", "ID=g1;Note=x"),
    ("chr1", "t", "gene", 5000, 6000, ".", "-", ".", "ID=g2;Note=x"),
    ("chr1", "t", "gene", 9000, 10000, ".", "+", ".", "ID=g3;Note=x"),
]
ENDS_SITES = [  # (pos, c, t) -> score c/(c+t)
    (950, 1, 3), (960, 1, 1), (1150, 3, 1),     # g1: TSS-50, TSS-40 -> bin 4; TSS+150 -> bin 6
    (6050, 1, 1), (5850, 1, 0),                 # g2: TSS-50 -> bin 4; TSS+150 -> bin 6
    (8950, 0, 1), (9150, 1, 1),                 # g3: bin 4, bin 6
    (3000, 1, 1),                               # outside every region
]


def ends(tree, tmp, data, genes, name):
    out = tmp / f"{name}.ends"
    res = run_legacy(tree, ["ends_analysis.pl", "-g", genes, "-b", "100", "-d", "500", "-s", "6",
                            "-k", "200", "-5", "-x", "ID", "-o", out, data], cwd=tmp)
    rows = {l.split("\t")[0]: l.split("\t")[1:] for l in out.read_text().splitlines()}
    return rows, res.stderr


def expected_row(*bins):
    row = ["na"] * 10
    for b, v in bins:
        row[b] = f"{v:g}"
    return row


def test_ends_analysis_bins_and_last_gene(upstream_tree, working_tree, tmp_path):
    genes = write(tmp_path / "genes.gff", ENDS_GENES)
    data = write(tmp_path / "sites.gff", [site("chr1", p, c, t) for p, c, t in ENDS_SITES])
    up, up_err = ends(upstream_tree, tmp_path, data, genes, "up")
    pa, pa_err = ends(working_tree, tmp_path, data, genes, "pa")
    g1 = expected_row((4, (0.25 + 0.5) / 2), (6, 0.75))
    g2 = expected_row((4, 0.5), (6, 1.0))
    g3 = expected_row((4, 0.0), (6, 0.5))
    # historical behaviour: the last gene of each chromosome is always dropped
    assert up == {"g1": g1, "g2": g2}
    assert "uninitialized" in up_err
    # corrected
    assert pa == {"g1": g1, "g2": g2, "g3": g3}
    assert "uninitialized" not in pa_err


# --------------------------------------------------------------------------
# average_ends_new.pl
# --------------------------------------------------------------------------

def test_average_ends_empty_bin(upstream_tree, working_tree, tmp_path):
    data = write(tmp_path / "x.ends", [("a", 0.5, "na", 0.25, "na"), ("b", 0.25, "na", 0.75, 1)])
    args = ["average_ends_new.pl", "-s", "4", "-w", "100", data]
    up = run_legacy(upstream_tree, args, cwd=tmp_path, check=False)
    assert up.returncode != 0 and "division by zero" in up.stderr   # historical failure
    pa = run_legacy(working_tree, args, cwd=tmp_path)
    rows = [l.split("\t") for l in pa.stdout.splitlines()]
    assert rows[0][:6] == ["bin", "mean", "std", "var", "ste", "numscores"]
    # non-empty bins keep the original statistics and formatting
    assert rows[1][:6] == ["-200", "0.375000", "0.176777", "0.031250", "0.125000", "2"]
    assert rows[1][6:9] == ["0.250000", "0.500000", "0.500000"]     # sorted[int(n/4)], ...
    assert rows[3][:6] == ["0", "0.500000", "0.353553", "0.125000", "0.250000", "2"]
    assert rows[4][:6] == ["100", "1.000000", "0.000000", "0.000000", "0.000000", "1"]
    # the empty bin is reported, not fatal
    assert rows[2][:9] == ["-100", "NA", "NA", "NA", "NA", "0", "NA", "NA", "NA"]
    assert "uninitialized" not in pa.stderr


# --------------------------------------------------------------------------
# collect_align_stats.pl
# --------------------------------------------------------------------------

def test_collect_align_stats_labels(upstream_tree, working_tree, tmp_path):
    import shutil
    from conftest import SYNTH_LEGACY
    names = ["reads.fastq_1-45.eland3.post", "reads.fastq_46-76.eland3.post", "synthetic.gff"]
    for n in names:   # the script writes <gff>-all-alignment.table next to its input
        shutil.copy(need(SYNTH_LEGACY / n), tmp_path / n)
    args = ["collect_align_stats.pl", *names, "Arabidopsis", "1"]
    up = run_legacy(upstream_tree, args, cwd=tmp_path).stdout.splitlines()
    pa = run_legacy(working_tree, args, cwd=tmp_path).stdout.splitlines()
    assert up.count("No. 2-mm matched reads:\t") == 3          # historical: 1-mm line mislabelled
    labels = [l.split("\t")[0] for l in pa]
    assert labels.count("No. 1-mm matched reads:") == 2
    assert labels.count("No. 2-mm matched reads:") == 2
    # counts are unchanged; undefined counters are now printed as 0
    for u, p in zip(up, pa):
        uv, pv = u.split("\t")[1:], p.split("\t")[1:]
        assert [x or "0" for x in uv] == pv


def test_collect_align_stats_ten_hit_reads_not_unique(upstream_tree, working_tree, tmp_path):
    """A read with 10 hits at 2 mismatches ('0:0:10:0') is a repeat, not a 2-mm unique read.

    Upstream's unanchored /^[09]:[09]:1/ also matched '0:0:10:0', inflating the
    2-mm and total matched counts (by 9,456 left and 33,559 right reads on the
    full wild-type root data).
    """
    hits10 = ",".join(f"chr1:{100 * i}F2" for i in range(1, 11))
    codes = [("1:0:0:0", "chr1:5F0"), ("0:1:0:0", "chr1:6F1"), ("0:0:1:0", "chr1:7F2"),
             ("0:0:10:0", hits10), ("0:10:0:0", hits10), ("10:0:0:0", hits10), ("NM", "")]
    rows = [(f"r{i}/1", "ACGT", code, tgt) for i, (code, tgt) in enumerate(codes)]
    write(tmp_path / "l.eland3", rows)
    write(tmp_path / "r.eland3", rows)
    write(tmp_path / "c.gff", [("chr1", "U/U", "x", 1, 2, 1, "+", ".", ".")])
    args = ["collect_align_stats.pl", "l.eland3", "r.eland3", "c.gff", "Arabidopsis", "1"]

    def blocks(out):   # left fragment, right fragment, then the correlation summary
        res, cur = [], None
        for l in out:
            if l.startswith("No. total reads:"):
                cur = {}
                res.append(cur)
            if cur is not None and l.startswith("No. "):
                k, v = l.split("\t")
                cur[k] = v
        return res

    up = blocks(run_legacy(upstream_tree, args, cwd=tmp_path).stdout.splitlines())
    pa = blocks(run_legacy(working_tree, args, cwd=tmp_path).stdout.splitlines())
    assert len(up) == len(pa) == 3
    assert {k: v or "0" for k, v in up[2].items()} == pa[2]   # empty->0: earlier fix
    for u, p in zip(up[:2], pa[:2]):
        assert u["No. 2-mm matched reads:"] == "2"      # historical: '0:0:10:0' counted
        assert u["No. matched reads:"] == "4"
        assert p["No. 0-mm matched reads:"] == "1"
        assert p["No. 1-mm matched reads:"] == "1"
        assert p["No. 2-mm matched reads:"] == "1"
        assert p["No. matched reads:"] == "3"
        assert p["No. repeat reads:"] == u["No. repeat reads:"] == "3"
        assert p["No. non-matched reads:"] == u["No. non-matched reads:"] == "1"


# --------------------------------------------------------------------------
# correlatePairedEnds.pl, single-end mode
# --------------------------------------------------------------------------
import random as _random

_COMP = str.maketrans("ACGTN", "TGCAN")


def _revcomp(s):
    return s.translate(_COMP)[::-1]


@pytest.mark.parametrize("prefix,strand", [("RC_", "-"), ("", "+")])
def test_correlate_single_end_left_repeat_right_unique(upstream_tree, working_tree, tmp_path, prefix, strand):
    """R/U pairs: left fragment has 2 hits, right fragment 1 hit, 45 bp apart.

    Upstream applied paired-end logic and put the right fragment on the opposite
    strand with a reference window from the wrong strand.
    """
    rng = _random.Random(7)
    seq = "".join(rng.choice("ACGT") for _ in range(300))
    (tmp_path / "ref.fa").write_text(">chr1\n" + seq + "\n")
    padded = "NN" + seq + "NN"
    target_seq = {"+": padded, "-": _revcomp(padded)}
    left_seq, right_seq = "A" * 45, "C" * 31
    (tmp_path / "l.post").write_text(
        f"r1/1\t{left_seq}\t2:0:0:0\t{prefix}chr1:21F0,{prefix}chr1:151F0\n")
    (tmp_path / "r.post").write_text(f"r1/1\t{right_seq}\t1:0:0:0\t{prefix}chr1:66F0\n")
    args = ["correlatePairedEnds.pl", "-l", "l.post", "-r", "r.post", "-ref", "ref.fa", "-o", "out.gff",
            "-t", "0", "-d", "0", "-s", "76", "-2", "0", "-1", "1", "-m", "10", "-a", "0"]
    rows = {}
    for name, tree in (("up", upstream_tree), ("pa", working_tree)):
        run_legacy(tree, args, cwd=tmp_path)
        rows[name] = [l.split("\t") for l in (tmp_path / "out.gff").read_text().splitlines()]
    left, right = rows["pa"]
    assert left[1] == right[1] == "R/U" and left[5] == right[5] == "1"
    assert (left[3], left[4], left[6]) == ("21", "65", strand)
    assert left[8] == "target=" + target_seq[strand][20:20 + 49]
    assert (right[3], right[4], right[6]) == ("66", "96", strand)
    assert right[8] == "target=" + target_seq[strand][65:65 + 35]
    # historical: right fragment on the other strand, reference from the other strand
    other = "+" if strand == "-" else "-"
    assert rows["up"][0] == left
    assert rows["up"][1][6] == other
    assert rows["up"][1][8] == "target=" + target_seq[other][65:65 + 35]
