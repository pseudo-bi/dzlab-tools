#!/usr/bin/env python3
"""Publication-specific validation: wild-type gene-end methylation profiles
(Zemach et al. 2013, Cell 153:193, Figure 6D).  Not part of the dzmeth package.

Figure definition (paper): genes with average CG methylation between 20% and 60%
aligned at the 5' or 3' end; average methylation of the cytosines in each
100-bp interval.  DZLab implementation of that definition (as in the existing
reconstruction): gene CG level = sum(C)/sum(C+T) over the gene (window_gff.pl
--gff), selection 0.2 <= level <= 0.6, gene-end profiles with ends_analysis.pl
(-b 100 -d 5000 -s 6 -k 1500, neighbours from the complete annotation, genes
selected afterwards), per-bin averages with average_ends_new.pl.

Profiles are computed for every combination of
    data:            published   GEO single-c files (GSM1014124)
                     pipeline    sites produced by `dzmeth run` (corrected) from the SRA reads
                     pipeline_legacy  sites of `dzmeth run --legacy` (= historical bs-seq.pl)
    implementation:  historical  ends_analysis.pl as published (last gene of every
                                 chromosome dropped, '%g'-rounded scores)
                     corrected   last gene kept, unrounded scores
and compared bin by bin.  Usage:

    validation/zemach2013_fig6d.py --project /mnt/SG24TB_Data/dzlab-tools \
        --pipeline-sites results/updated/dzmeth_full_corrected_v1/sites.tsv.gz \
        --pipeline-legacy-sites results/updated/dzmeth_full_legacy_v2/sites.tsv.gz \
        --out results/comparison/Zemach2013_Fig6D_v2
"""
import argparse
import math
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "python"))
from dzmeth import average, ends, io, loci  # noqa: E402

CONTEXTS = ("CG", "CHG", "CHH")
PARAMS = dict(bin_width=100, distance=5000, stop_flag=6, stop_distance=1500)


def published_records(project, ctx):
    g = io.read_gff_sites(project / f"data/Zemach2013/WT_roots/published/GSM1014124_wt_roots_bs-seq_{ctx}_single-c.gff.gz")
    return pd.DataFrame({"chrom": g["chrom"].astype(str).to_numpy(), "pos": g["start"].to_numpy(),
                         "c": g["c"].to_numpy(), "t": g["t"].to_numpy(), "file_score": g["score"].to_numpy()})


def pipeline_records(sites, ctx):
    s = sites[(sites["context"].astype(str) == ctx) & ((sites["c"] + sites["t"]) > 0)]
    return pd.DataFrame({"chrom": s["chrom"].astype(str).str.lower().to_numpy(), "pos": s["pos"].to_numpy(),
                         "c": s["c"].to_numpy(), "t": s["t"].to_numpy(), "file_score": np.nan})


def profile(rec, ann, end, genes, historical, data):
    if historical and data == "published":
        score = rec["file_score"].to_numpy(float)        # what ends_analysis.pl reads from the GEO files
    elif historical:
        score = io.legacy_scores(rec["c"], rec["t"])     # '%g' text of the pipeline's GFF files
    else:
        c, t = rec["c"].to_numpy(np.int64), rec["t"].to_numpy(np.int64)
        score = c / (c + t)
    reg = ends.build_regions(ann, end, PARAMS["distance"], PARAMS["stop_flag"], PARAMS["stop_distance"],
                             legacy_last_locus=historical)
    names, mat = ends.ends_profile({"chrom": rec["chrom"].to_numpy(object), "start": rec["pos"].to_numpy(),
                                    "end": rec["pos"].to_numpy(), "score": score},
                                   reg, end, PARAMS["bin_width"], PARAMS["distance"])
    lines = ends.format_ends(names, mat, genes=genes)
    rows = [(l.split("\t")[0], l.rstrip("\n").split("\t")[1:]) for l in lines]
    return lines, average.average_lines(rows, mat.shape[1], PARAMS["bin_width"])


def avg_table(lines):
    rows = [l.rstrip("\n").split("\t") for l in lines[1:]]
    return pd.DataFrame({"bin": [int(r[0]) for r in rows],
                         "mean": [float("nan") if r[1] == "NA" else float(r[1]) for r in rows],
                         "n": [int(r[5]) for r in rows]})


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--project", type=Path, required=True)
    ap.add_argument("--pipeline-sites", type=Path, required=True)
    ap.add_argument("--pipeline-legacy-sites", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    a = ap.parse_args()
    P, out = a.project, a.out
    v1 = P / "results/comparison/Zemach2013_Fig6D_v1"
    out.mkdir(parents=True, exist_ok=True)
    gene_gff = P / "data/reference/TAIR8/TAIR8_gene.gff"
    report = []

    # 1. gene selection from the published CG data
    pub_cg = published_records(P, "CG")
    gl = loci.compute_loci(pub_cg, loci.read_loci(gene_gff))
    (out / "gene_CG.gff").write_text("".join(loci.legacy_locus_lines(gl)))
    same_gene = (out / "gene_CG.gff").read_bytes() == (v1 / "gene_CG.gff").read_bytes()
    level = gl["c"] / (gl["c"] + gl["t"])
    # selection as printed in gene_CG.gff (score column, '%g'), inclusive bounds
    printed = io.legacy_scores(gl["c"], gl["t"])
    selected = sorted(gl["id"][(printed >= 0.2) & (printed <= 0.6)])
    (out / "selected_gene_ids.txt").write_text("".join(f"{g}\n" for g in selected))
    v1_sel = sorted(l.strip() for l in open(v1 / "selected_gene_ids.txt"))
    report.append(f"gene_CG.gff identical to v1: {same_gene}")
    report.append(f"selected genes: {len(selected)}; identical to v1 selection: {selected == v1_sel}")
    unrounded = sorted(gl["id"][(level >= 0.2) & (level <= 0.6)])
    report.append(f"selection with unrounded levels: {len(unrounded)} genes "
                  f"({len(set(unrounded) ^ set(selected))} differ from the '%g' selection)")

    ann = ends.read_annotation(gene_gff)
    sites = io.read_sites(a.pipeline_sites)
    legacy_sites = io.read_sites(a.pipeline_legacy_sites)
    summary = []
    for ctx in CONTEXTS:
        data = {"published": pub_cg if ctx == "CG" else published_records(P, ctx),
                "pipeline": pipeline_records(sites, ctx),
                "pipeline_legacy": pipeline_records(legacy_sites, ctx)}
        for end in (5, 3):
            avgs = {}
            for dname, rec in data.items():
                for impl in ("historical", "corrected"):
                    d = out / f"{dname}_{impl}"
                    d.mkdir(exist_ok=True)
                    lines, avg = profile(rec, ann, end, selected, impl == "historical", dname)
                    (d / f"{ctx}_{end}.ends.tsv").write_text("".join(lines))
                    (d / f"{ctx}_{end}.average.tsv").write_text("".join(avg))
                    avgs[(dname, impl)] = (lines, avg)
            v1_ends = (v1 / "reconstructed" / f"{ctx}_{end}.ends.tsv").read_text().splitlines(True)
            v1_avg = avg_table((v1 / "reconstructed" / f"{ctx}_{end}.average.tsv").read_text().splitlines(True))
            ref = avg_table(avgs[("published", "historical")][1])
            v1_avg_text = (v1 / "reconstructed" / f"{ctx}_{end}.average.tsv").read_text().splitlines(True)
            for key, (lines, avg) in avgs.items():
                t = avg_table(avg)
                if key == ("pipeline_legacy", "historical"):
                    report.append(f"{ctx} {end}': pipeline_legacy/historical identical to v1 reconstruction: "
                                  f"ends {lines == v1_ends}, averages {avg == v1_avg_text}")
                ndiff = sum(x != y for x, y in zip(lines, v1_ends)) + abs(len(lines) - len(v1_ends))
                summary.append({
                    "context": ctx, "end": end, "data": key[0], "implementation": key[1],
                    "genes": len(lines), "genes_v1": len(v1_ends), "gene_rows_differing_from_v1": ndiff,
                    "max_abs_diff_mean_vs_v1": float(np.nanmax(np.abs(t["mean"] - v1_avg["mean"]))),
                    "max_abs_diff_mean_vs_published_historical": float(np.nanmax(np.abs(t["mean"] - ref["mean"]))),
                    "pearson_vs_published_historical": float(np.corrcoef(t["mean"], ref["mean"])[0, 1]),
                    "mean_level": float(np.nanmean(t["mean"])),
                })
            print(f"{ctx} {end}' done", flush=True)
    pd.DataFrame(summary).to_csv(out / "summary.tsv", sep="\t", index=False, float_format="%.6g")
    (out / "README.txt").write_text(__doc__ + "\nResults\n" + "\n".join(report) + "\n")
    print("\n".join(report))


if __name__ == "__main__":
    main()
