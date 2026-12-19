#!/usr/bin/env python3
"""Exact site-level discrepancy inventory: published GSM1014124 single-c files vs
a reconstructed dzmeth sites table.

    inventory.py --sites results/updated/dzmeth_full_legacy_v3/sites.tsv.gz --tag legacy \
                 --out results/comparison/Zemach2013_published_forensics_v1/inventory_legacy

Writes
  by_chrom_context.tsv   totals, overlap, agreement and both methylation summaries
                         per chromosome x context (+ 'all' rows)
  classes.tsv            per-site discrepancy classes with sum(delta_C), sum(delta_T)
  accounting.tsv         decomposition of total delta C / delta T by class
  delta_hist.tsv         joint distribution of (delta_C, delta_T) on shared sites
Definitions: a site is "observed" when C+T > 0.  Coverage = C+T.  Weighted
methylation = sum C / sum (C+T).  Unweighted = mean of C/(C+T) over observed sites.
"""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd

import common


def summarize(m, cls):
    p, r = m[m.in_pub], m[m.in_rec]
    both = m[m.in_pub & m.in_rec]
    out = {
        "sites_pub": len(p), "sites_rec": len(r), "shared": len(both),
        "pub_only": int((m.in_pub & ~m.in_rec).sum()), "rec_only": int((~m.in_pub & m.in_rec).sum()),
        "C_pub": int(p.c_p.sum()), "C_rec": int(r.c_r.sum()),
        "T_pub": int(p.t_p.sum()), "T_rec": int(r.t_r.sum()),
    }
    out["cov_pub"] = out["C_pub"] + out["T_pub"]
    out["cov_rec"] = out["C_rec"] + out["T_rec"]
    out["wmeth_pub"] = out["C_pub"] / out["cov_pub"]
    out["wmeth_rec"] = out["C_rec"] / out["cov_rec"]
    out["umeth_pub"] = float((p.c_p / (p.c_p + p.t_p)).mean())
    out["umeth_rec"] = float((r.c_r / (r.c_r + r.t_r)).mean())
    # restricted to shared sites, so site sets and denominators are identical
    out["C_pub_shared"], out["C_rec_shared"] = int(both.c_p.sum()), int(both.c_r.sum())
    out["T_pub_shared"], out["T_rec_shared"] = int(both.t_p.sum()), int(both.t_r.sum())
    out["wmeth_pub_shared"] = out["C_pub_shared"] / (out["C_pub_shared"] + out["T_pub_shared"])
    out["wmeth_rec_shared"] = out["C_rec_shared"] / (out["C_rec_shared"] + out["T_rec_shared"])
    out["exact_CT_shared"] = int(((both.c_p == both.c_r) & (both.t_p == both.t_r)).sum())
    out["exact_cov_shared"] = int(((both.c_p + both.t_p) == (both.c_r + both.t_r)).sum())
    fp = both.c_p / (both.c_p + both.t_p)
    fr = both.c_r / (both.c_r + both.t_r)
    out["exact_frac_shared"] = int((both.c_p * (both.c_r + both.t_r) == both.c_r * (both.c_p + both.t_p)).sum())
    out["pearson_frac_shared"] = float(np.corrcoef(fp, fr)[0, 1]) if len(both) > 2 else np.nan
    out["exact_CT_frac"] = out["exact_CT_shared"] / max(out["shared"], 1)
    out["exact_CT_of_union"] = out["exact_CT_shared"] / max(len(m), 1)
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sites", required=True)
    ap.add_argument("--tag", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=False)
    rec_all = common.sites(a.sites, a.tag)
    rows, cls_rows, hist = [], [], []
    merged = {}
    for ctx in common.CONTEXTS:
        pub = common.published(ctx)
        rec = common.by_context(rec_all, ctx)
        m = common.merge(pub, rec)
        m["cls"] = common.classify(m)
        m["dC"] = m.c_p - m.c_r
        m["dT"] = m.t_p - m.t_r
        merged[ctx] = m
        for chrom, g in list(m.groupby("chrom")) + [("all", m)]:
            rows.append({"context": ctx, "chrom": chrom, **summarize(g, g.cls)})
        g = m.groupby("cls").agg(sites=("pos", "size"), dC=("dC", "sum"), dT=("dT", "sum"),
                                 C_pub=("c_p", "sum"), T_pub=("t_p", "sum"),
                                 C_rec=("c_r", "sum"), T_rec=("t_r", "sum")).reset_index()
        g.insert(0, "context", ctx)
        cls_rows.append(g)
        b = m[m.in_pub & m.in_rec]
        h = b.groupby([b.dC.clip(-5, 10), b.dT.clip(-5, 10)]).size().rename("sites").reset_index()
        h.insert(0, "context", ctx)
        hist.append(h)
        m.to_pickle(out / f"merged_{ctx}.pkl")
    tab = pd.DataFrame(rows)
    tab.to_csv(out / "by_chrom_context.tsv", sep="\t", index=False, float_format="%.6g")
    cls = pd.concat(cls_rows)
    tot = cls.groupby("context")[["dC", "dT"]].transform("sum")
    cls["share_of_total_dC"] = cls.dC / tot.dC
    cls["share_of_total_dT"] = cls.dT / tot.dT
    cls["share_of_sites"] = cls.sites / cls.groupby("context").sites.transform("sum")
    cls.to_csv(out / "classes.tsv", sep="\t", index=False, float_format="%.6g")
    pd.concat(hist).to_csv(out / "delta_hist.tsv", sep="\t", index=False)
    allrows = tab[tab.chrom == "all"].set_index("context")
    with open(out / "summary.txt", "w") as fh:
        for ctx, r in allrows.iterrows():
            fh.write(
                f"{ctx}: sites pub {r.sites_pub:,} rec {r.sites_rec:,} shared {r.shared:,} "
                f"pub_only {r.pub_only:,} rec_only {r.rec_only:,}\n"
                f"  C pub/rec {r.C_pub:,}/{r.C_rec:,} ({r.C_pub / r.C_rec - 1:+.2%})  "
                f"T {r.T_pub:,}/{r.T_rec:,} ({r.T_pub / r.T_rec - 1:+.2%})  "
                f"cov {r.cov_pub / r.cov_rec - 1:+.2%}\n"
                f"  weighted meth pub {r.wmeth_pub:.4f} rec {r.wmeth_rec:.4f}; "
                f"unweighted {r.umeth_pub:.4f} / {r.umeth_rec:.4f}; "
                f"shared-only weighted {r.wmeth_pub_shared:.4f} / {r.wmeth_rec_shared:.4f}\n"
                f"  exact C&T on shared {r.exact_CT_shared:,} ({r.exact_CT_frac:.2%}); of union {r.exact_CT_of_union:.2%}; "
                f"exact coverage {r.exact_cov_shared / r.shared:.2%}; exact fraction {r.exact_frac_shared / r.shared:.2%}\n")
    print((out / "summary.txt").read_text())


if __name__ == "__main__":
    main()
