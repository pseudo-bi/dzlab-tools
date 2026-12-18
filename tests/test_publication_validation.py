"""Publication validation (Zemach et al. 2013, Figure 6D wild-type gene profiles).

Checks the three objectives separately:
1. historical implementation: dzmeth reproduces ends_analysis.pl / window_gff.pl
   exactly on the published data and the existing reconstruction exactly;
2. published dataset: the gene selection derived from the published GEO data;
3. figure definition: handled by validation/zemach2013_fig6d.py (reported, not
   asserted, because the published processing cannot be regenerated exactly).
"""
import numpy as np
import pandas as pd
import pytest

from conftest import PROJECT, FULL_LEGACY, TAIR8, need, run_legacy
from dzmeth import average, ends, io, loci

pytestmark = [pytest.mark.realdata, pytest.mark.slow]

V1 = PROJECT / "results/comparison/Zemach2013_Fig6D_v1"
GENES = TAIR8 / "TAIR8_gene.gff"


@pytest.fixture(scope="module")
def published_cg():
    return io.read_gff_sites(need(V1 / "published_CG.gff"))


def test_gene_level_cg_and_selection(published_cg):
    rec = pd.DataFrame({"chrom": published_cg["chrom"].astype(str), "pos": published_cg["start"],
                        "c": published_cg["c"], "t": published_cg["t"]})
    gl = loci.compute_loci(rec, loci.read_loci(GENES))
    assert "".join(loci.legacy_locus_lines(gl)) == (V1 / "gene_CG.gff").read_text()
    printed = io.legacy_scores(gl["c"], gl["t"])
    selected = sorted(gl["id"][(printed >= 0.2) & (printed <= 0.6)])
    assert selected == sorted(l.strip() for l in open(V1 / "selected_gene_ids.txt"))
    assert len(selected) == 6160


def test_ends_on_published_data_match_original_tool(upstream_tree, tmp_path, published_cg):
    run_legacy(upstream_tree, ["ends_analysis.pl", "-g", GENES, "-b", "100", "-d", "5000", "-s", "6",
                               "-k", "1500", "-5", "-x", "ID", "-o", tmp_path / "perl.tsv", V1 / "published_CG.gff"],
               cwd=tmp_path)
    ann = ends.read_annotation(GENES)
    reg = ends.build_regions(ann, 5, 5000, 6, 1500, legacy_last_locus=True)
    names, mat = ends.ends_profile({"chrom": published_cg["chrom"].astype(str).to_numpy(object),
                                    "start": published_cg["start"].to_numpy(), "end": published_cg["end"].to_numpy(),
                                    "score": published_cg["score"].to_numpy(float)}, reg, 5, 100, 5000)
    assert "".join(ends.format_ends(names, mat)) == (tmp_path / "perl.tsv").read_text()


@pytest.mark.parametrize("ctx", ["CG", "CHG", "CHH"])
@pytest.mark.parametrize("end", [5, 3])
def test_existing_reconstruction_reproduced(ctx, end):
    """v1 = historical full-run gene-end matrices restricted to the selected genes."""
    g = io.read_gff_sites(need(FULL_LEGACY / "metagene" / f"{ctx}.gff"))
    reg = ends.build_regions(ends.read_annotation(GENES), end, 5000, 6, 1500, legacy_last_locus=True)
    names, mat = ends.ends_profile({"chrom": g["chrom"].astype(str).to_numpy(object), "start": g["start"].to_numpy(),
                                    "end": g["end"].to_numpy(), "score": g["score"].to_numpy(float)},
                                   reg, end, 100, 5000)
    selected = [l.strip() for l in open(V1 / "selected_gene_ids.txt")]
    lines = ends.format_ends(names, mat, genes=selected)
    assert "".join(lines) == (V1 / "reconstructed" / f"{ctx}_{end}.ends.tsv").read_text()
    rows = [(l.split("\t")[0], l.rstrip("\n").split("\t")[1:]) for l in lines]
    assert "".join(average.average_lines(rows, 100, 100)) == \
        (V1 / "reconstructed" / f"{ctx}_{end}.average.tsv").read_text()
