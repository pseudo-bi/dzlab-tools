#!/usr/bin/env python3
"""Which sequencing runs does each part of the published dataset contain?

For every chromosome x context, compare the published counts in 100-kb bins
with counts from SRR578936 only, SRR578937 only and both runs (per-run
countMethylation.pl outputs in subsets/<prefix>_chr<N>_run<R>/), and report the
best-matching combination, plus exact breakpoints where it changes.
Usage: run_segments.py SUBSET_PREFIX OUTDIR
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

import common

B = common.PROJECT / "results/comparison/Zemach2013_published_forensics_v1"


def run_sites(prefix, chrom, run):
    s = pd.read_csv(B / f"subsets/{prefix}_chr{chrom}_run{run}/sites.tsv.gz", sep="\t")
    return s


def main():
    prefix, out = sys.argv[1], Path(sys.argv[2])
    out.mkdir(parents=True, exist_ok=True)
    rows, segs = [], []
    for ctx in common.CONTEXTS:
        pub = common.published(ctx)
        for chrom in common.CHROMS:
            p = pub[pub.chrom == chrom][["pos", "c", "t"]]
            a = run_sites(prefix, chrom, 936)
            b = run_sites(prefix, chrom, 937)
            a = a[a.context == ctx][["pos", "c", "t"]].rename(columns={"c": "c6", "t": "t6"})
            b = b[b.context == ctx][["pos", "c", "t"]].rename(columns={"c": "c7", "t": "t7"})
            m = p.merge(a, on="pos", how="outer").merge(b, on="pos", how="outer").fillna(0)
            m = m.sort_values("pos")
            m["e_both"] = (m.c == m.c6 + m.c7) & (m.t == m.t6 + m.t7)
            m["e_936"] = (m.c == m.c6) & (m.t == m.t6)
            m["e_937"] = (m.c == m.c7) & (m.t == m.t7)
            m["bin"] = m.pos // 100_000
            g = m.groupby("bin")[["e_both", "e_936", "e_937"]].mean()
            # a site informative for run membership has reads from both runs
            inf = m[(m.c6 + m.t6 > 0) & (m.c7 + m.t7 > 0)]
            gi = inf.groupby("bin")[["e_both", "e_936", "e_937"]].mean().add_prefix("inf_")
            g = g.join(gi).join(inf.groupby("bin").size().rename("inf_sites"))
            g["best"] = gi.idxmax(axis=1).str.replace("inf_e_", "")
            g.insert(0, "chrom", chrom)
            g.insert(0, "context", ctx)
            rows.append(g.reset_index())
            # exact breakpoints on informative sites: where the matching set changes
            state = np.select([inf.e_both & ~inf.e_937 & ~inf.e_936, inf.e_937 & ~inf.e_both, inf.e_936 & ~inf.e_both],
                              ["both", "937", "936"], "ambiguous")
            st = pd.Series(state, index=inf.pos.to_numpy())
            st = st[st != "ambiguous"]
            # smooth: majority over runs of 25 informative sites
            if len(st):
                lab = st.to_numpy()
                win = 25
                codes = pd.Series(pd.Categorical(lab, categories=["both", "937", "936"]).codes)
                maj = codes.rolling(win, center=True, min_periods=1).apply(lambda v: np.bincount(v.astype(int), minlength=3).argmax(), raw=True)
                change = np.flatnonzero(np.diff(maj.to_numpy()) != 0)
                prev = 0
                for i in list(change) + [len(maj) - 1]:
                    segs.append({"context": ctx, "chrom": chrom, "start": int(st.index[prev]), "end": int(st.index[i]),
                                 "state": ["both", "937", "936"][int(maj.iloc[prev])], "informative_sites": int(i - prev + 1)})
                    prev = i + 1
    tab = pd.concat(rows)
    tab.to_csv(out / "run_membership_100kb.tsv", sep="\t", index=False, float_format="%.4f")
    sg = pd.DataFrame(segs)
    sg.to_csv(out / "run_membership_segments.tsv", sep="\t", index=False)
    print(sg[sg.informative_sites > 50].to_string(index=False))
    print(tab.groupby(["context", "chrom", "best"]).size().unstack(fill_value=0))


if __name__ == "__main__":
    main()
