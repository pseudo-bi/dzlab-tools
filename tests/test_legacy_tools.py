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
