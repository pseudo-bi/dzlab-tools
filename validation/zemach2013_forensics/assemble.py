#!/usr/bin/env python3
"""Assemble a reconstruction from per-run, per-chromosome countMethylation.pl
outputs the way the published files were demonstrably assembled, and decompose
the remaining differences.

Model (see report/TECHNICAL_NOTE.md, sections 1 and 3.4):
  published = sum over runs of per-run single-c counts, except that the
  SRR578936 CHH output for chr1 ends after TRUNC_POS (truncated file).

Inputs: subsets/<PREFIX>_chr<N>_run<R>_det and _rnd (deterministic reads and
randomly assigned reads, '*' sources of correlatePairedEnds.pl).

    assemble.py PREFIX OUTDIR [--no-truncation]

Writes OUTDIR/sites.tsv.gz (the assembled reconstruction), decomposition.tsv
(per chromosome x context) and summary.txt.
Decomposition per site, with D = deterministic model counts and R = random-read
counts of this reconstruction:
  det_exact            published == D + R and R == 0
  det_exact_rnd_free   published == D, R == 0           (subset of det_exact)
  pub_below_det        published C < D_C or T < D_T     (cannot be explained by
                                                          different random placement)
  pub_above_det_only   published >= D component-wise, R == 0, not equal
                                                         (extra reads in published at a
                                                          site we only cover deterministically)
  rnd_site             R > 0
"""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd

import common

B = common.PROJECT / "results/comparison/Zemach2013_published_forensics_v1"
TRUNC_CHROM, TRUNC_CTX, TRUNC_RUN, TRUNC_POS = 1, "CHH", 936, 24_376_078


def load(prefix, chrom, run, part):
    f = B / f"subsets/{prefix}_chr{chrom}_run{run}_{part}/sites.tsv.gz"
    s = pd.read_csv(f, sep="\t", dtype={"chrom": str, "context": str})
    s["chrom"] = chrom
    return s[["chrom", "pos", "strand", "context", "c", "t"]]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("prefix")
    ap.add_argument("out")
    ap.add_argument("--no-truncation", action="store_true")
    a = ap.parse_args()
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=False)
    parts = []
    for chrom in common.CHROMS:
        for run in (936, 937):
            for part in ("det", "rnd"):
                s = load(a.prefix, chrom, run, part)
                if not a.no_truncation and chrom == TRUNC_CHROM and run == TRUNC_RUN:
                    s = s[~((s.context == TRUNC_CTX) & (s.pos > TRUNC_POS))]
                s["part"] = part
                parts.append(s)
    allp = pd.concat(parts)
    det = allp[allp.part == "det"].groupby(["chrom", "pos", "strand", "context"], as_index=False)[["c", "t"]].sum()
    rnd = allp[allp.part == "rnd"].groupby(["chrom", "pos", "strand", "context"], as_index=False)[["c", "t"]].sum()
    model = det.merge(rnd, on=["chrom", "pos", "strand", "context"], how="outer", suffixes=("_d", "_r")).fillna(0)
    for k in ("c_d", "t_d", "c_r", "t_r"):
        model[k] = model[k].astype(np.int64)
    model["c"] = model.c_d + model.c_r
    model["t"] = model.t_d + model.t_r
    model = model.sort_values(["chrom", "pos"])
    s = model[(model.c + model.t) > 0].copy()
    s["chrom"] = "chr" + s.chrom.astype(str)
    s[["chrom", "pos", "strand", "context", "c", "t"]].to_csv(out / "sites.tsv.gz", sep="\t", index=False)

    rows = []
    for ctx in common.CONTEXTS:
        pub = common.published(ctx)
        mo = model[model.context == ctx]
        m = pub.merge(mo[["chrom", "pos", "c_d", "t_d", "c_r", "t_r", "c", "t"]], on=["chrom", "pos"],
                      how="outer", suffixes=("_p", "_m")).fillna(0)
        for k in ("c_p", "t_p", "c_m", "t_m", "c_d", "t_d", "c_r", "t_r"):
            m[k] = m[k].astype(np.int64)
        m = m[(m.c_p + m.t_p + m.c_m + m.t_m) > 0]
        rfree = (m.c_r + m.t_r) == 0
        exact = (m.c_p == m.c_m) & (m.t_p == m.t_m)
        below = (m.c_p < m.c_d) | (m.t_p < m.t_d)
        m["cls"] = np.select(
            [exact & rfree, exact & ~rfree, below, rfree], ["det_exact", "rnd_exact", "pub_below_det", "pub_above_det_only"],
            "rnd_site_differs")
        m.to_pickle(out / f"decomposition_{ctx}.pkl")
        for chrom, g in list(m.groupby("chrom")) + [("all", m)]:
            vc = g.cls.value_counts()
            r = {"context": ctx, "chrom": chrom, "sites_union": len(g), "exact": int((g.c_p == g.c_m).mul(g.t_p == g.t_m).sum())}
            for k in ("det_exact", "rnd_exact", "pub_below_det", "pub_above_det_only", "rnd_site_differs"):
                r[k] = int(vc.get(k, 0))
                r[f"{k}_dC"] = int((g.c_p - g.c_m)[g.cls == k].sum())
                r[f"{k}_dT"] = int((g.t_p - g.t_m)[g.cls == k].sum())
            r["rnd_free_sites"] = int(((g.c_r + g.t_r) == 0).sum())
            r["exact_frac"] = r["exact"] / r["sites_union"]
            r["exact_frac_rnd_free"] = r["det_exact"] / max(r["rnd_free_sites"], 1)
            r["C_pub"], r["C_model"] = int(g.c_p.sum()), int(g.c_m.sum())
            r["T_pub"], r["T_model"] = int(g.t_p.sum()), int(g.t_m.sum())
            rows.append(r)
    tab = pd.DataFrame(rows)
    tab.to_csv(out / "decomposition.tsv", sep="\t", index=False, float_format="%.6g")
    allr = tab[tab.chrom.astype(str) == "all"]
    with open(out / "summary.txt", "w") as fh:
        for _, r in allr.iterrows():
            fh.write(f"{r.context}: union {r.sites_union:,}; exact {r.exact:,} ({r.exact_frac:.4%}); "
                     f"random-free sites {r.rnd_free_sites:,}, exact there {r.exact_frac_rnd_free:.4%}\n"
                     f"   pub_below_det {r.pub_below_det:,} (dC {r.pub_below_det_dC:,} dT {r.pub_below_det_dT:,}); "
                     f"pub_above_det_only {r.pub_above_det_only:,} (dC {r.pub_above_det_only_dC:,} dT {r.pub_above_det_only_dT:,}); "
                     f"rnd sites differing {r.rnd_site_differs:,} (dC {r.rnd_site_differs_dC:,} dT {r.rnd_site_differs_dT:,})\n"
                     f"   totals C pub/model {r.C_pub:,}/{r.C_model:,}  T {r.T_pub:,}/{r.T_model:,}\n")
    print((out / "summary.txt").read_text())


if __name__ == "__main__":
    main()
