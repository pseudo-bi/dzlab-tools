#!/usr/bin/env python3
"""Genomic distribution of the published-vs-reconstruction discrepancy (section 3.3 of report/TECHNICAL_NOTE.md).

Compares two reconstructions with the published single-c counts:
  historical  experiments/E00_upstream_rand0/inventory/merged_<ctx>.pkl  (c_p,t_p,c_r,t_r)
  best        assembled/E02_trunc/decomposition_<ctx>.pkl                (c_p,t_p,c_m,t_m)
Strata per site: chromosome arm region (TE-density proxy for pericentromere),
annotation (TE gene > gene > TE > intergenic, TAIR8 GFF), TE superfamily
(Alias prefix), strand, local GC (101-bp window), and whether randomly assigned
reads reach the site in the best reconstruction (multi-mapping proxy).
Outputs: strata.tsv, bins_100kb.tsv, te_families.tsv and figures/*.png.

    genomic.py OUTDIR
"""
import re
import sys
from pathlib import Path

import matplotlib
import numpy as np
import pandas as pd

import common

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

F = common.PROJECT / "results/comparison/Zemach2013_published_forensics_v1"
ANN = common.PROJECT / "data/reference/TAIR8"
BIN = 100_000
INK, INK2, GRID = "#191919", "#666666", "#e7e7e7"
S1, S2, S3 = "#257de0", "#f47230", "#00b894"


def gff(path):
    g = pd.read_csv(path, sep="\t", header=None, usecols=[0, 3, 4, 8], names=["chrom", "start", "end", "attr"])
    g = g[g.chrom.str.fullmatch(r"chr[1-5]")]
    g["chrom"] = g.chrom.str[3:].astype(int)
    return g


def te_family(attr):
    m = re.search(r"Alias=([^;]+)", attr)
    if not m:
        return "unknown"
    a = m.group(1).upper()
    for fam in ("ATHILA", "COPIA", "GYPSY", "ATENSPM", "VANDAL", "HELITRON", "ATREP", "MULE", "ATLINE",
                "ATHAT", "SADHU", "ATDNA", "TNAT", "BRODYAGA", "SIMPLEHAT", "ATIS112", "TA1", "ATSINE",
                "ATMU", "ATCOPIA", "ATGP", "ATENSP", "HAT", "ATN9", "ATTIR", "ATCLUST", "ARNOLD", "ATHPOGO"):
        if fam in a:
            return {"ATCOPIA": "COPIA", "ATGP": "GYPSY", "ATENSP": "ATENSPM", "ATREP": "HELITRON",
                    "ATMU": "MULE", "HAT": "ATHAT", "SIMPLEHAT": "ATHAT"}.get(fam, fam)
    return re.sub(r"[0-9_].*$", "", a) or "unknown"


def annotation(ref):
    lab, fam, region = {}, {}, {}
    genes, teg, tes = gff(ANN / "TAIR8_gene.gff"), gff(ANN / "TAIR8_transposable_element_gene.gff"), \
        gff(ANN / "TAIR8_transposable_element.gff")
    tes["fam"] = tes.attr.map(te_family)
    famcodes = {f: i + 1 for i, f in enumerate(sorted(tes.fam.unique()))}
    for c in common.CHROMS:
        L = len(ref[c])
        a = np.zeros(L + 2, np.int8)  # 0 intergenic, 1 TE, 2 gene, 3 TE gene
        f = np.zeros(L + 2, np.int16)
        for code, tab in ((1, tes), (2, genes), (3, teg)):
            for s, e in tab[tab.chrom == c][["start", "end"]].itertuples(index=False):
                a[s:e + 1] = code
        for s, e, fm in tes[tes.chrom == c][["start", "end", "fam"]].itertuples(index=False):
            f[s:e + 1] = famcodes[fm]
        # pericentromere proxy: 100-kb bins with TE coverage >= 30 %
        te = (a == 1) | (a == 3)
        nb = L // BIN + 1
        cov = np.array([te[i * BIN:(i + 1) * BIN].mean() for i in range(nb)])
        region[c] = cov
        lab[c], fam[c] = a, f
    return lab, fam, {v: k for k, v in famcodes.items()}, region


def gc_frac(seq, pos, w=50):
    s = np.frombuffer(seq, np.uint8)
    gc = np.concatenate([[0], np.cumsum((s == ord("G")) | (s == ord("C")))])
    lo = np.clip(pos - 1 - w, 0, len(s))
    hi = np.clip(pos + w, 0, len(s))
    return (gc[hi] - gc[lo]) / np.maximum(hi - lo, 1)


def load(ctx):
    h = pd.read_pickle(F / f"experiments/E00_upstream_rand0/inventory/merged_{ctx}.pkl")
    h = h.rename(columns={"c_r": "c_h", "t_r": "t_h"})[["chrom", "pos", "c_p", "t_p", "c_h", "t_h"]]
    b = pd.read_pickle(F / f"assembled/E02_trunc/decomposition_{ctx}.pkl")
    b = b.rename(columns={"c_m": "c_b", "t_m": "t_b"})[["chrom", "pos", "c_p", "t_p", "c_b", "t_b", "c_r", "t_r"]]
    m = h.merge(b, on=["chrom", "pos"], how="outer", suffixes=("", "_2"))
    for col in ("c_p", "t_p"):
        m[col] = m[col].fillna(m[col + "_2"])
    m = m.drop(columns=["c_p_2", "t_p_2"]).fillna(0)
    for col in m.columns[2:]:
        m[col] = m[col].astype(np.int64)
    m["chrom"] = m.chrom.astype(int)
    m["ctx"] = ctx
    return m


def summarize(g):
    out = {"sites": len(g)}
    for tag in ("h", "b"):
        out[f"exact_{tag}"] = ((g.c_p == g[f"c_{tag}"]) & (g.t_p == g[f"t_{tag}"])).mean()
        out[f"C_ratio_{tag}"] = g.c_p.sum() / max(g[f"c_{tag}"].sum(), 1)
        out[f"T_ratio_{tag}"] = g.t_p.sum() / max(g[f"t_{tag}"].sum(), 1)
        out[f"absdiff_{tag}"] = (abs(g.c_p - g[f"c_{tag}"]) + abs(g.t_p - g[f"t_{tag}"])).sum()
    out["wmeth_pub"] = g.c_p.sum() / max((g.c_p + g.t_p).sum(), 1)
    out["wmeth_h"] = g.c_h.sum() / max((g.c_h + g.t_h).sum(), 1)
    out["wmeth_b"] = g.c_b.sum() / max((g.c_b + g.t_b).sum(), 1)
    return pd.Series(out)


def main():
    out = Path(sys.argv[1])
    (out / "figures").mkdir(parents=True, exist_ok=True)
    ref = common.read_reference(common.REFERENCE)
    lab, fam, famnames, region = annotation(ref)
    parts = []
    for ctx in common.CONTEXTS:
        m = load(ctx)
        cols = {k: [] for k in ("ann", "fam", "peri", "strand", "gc")}
        m = m.sort_values(["chrom", "pos"]).reset_index(drop=True)
        for c in common.CHROMS:
            p = m.pos[m.chrom == c].to_numpy()
            cols["ann"].append(lab[c][p])
            cols["fam"].append(fam[c][p])
            cols["peri"].append(region[c][p // BIN] >= 0.30)
            s = np.frombuffer(ref[c], np.uint8)[p - 1]
            cols["strand"].append(np.where(s == ord("C"), "+", "-"))
            cols["gc"].append(gc_frac(ref[c], p))
        for k, v in cols.items():
            m[k] = np.concatenate(v)
        parts.append(m)
    m = pd.concat(parts, ignore_index=True)
    m["ann"] = m.ann.map({0: "intergenic", 1: "TE", 2: "gene", 3: "TE_gene"})
    m["region"] = np.where(m.peri, "TE-dense (>=30% TE, pericentromeric proxy)", "arm")
    m["gc_bin"] = pd.cut(m.gc, [0, .25, .3, .35, .4, .5, 1], include_lowest=True).astype(str)
    m["multimap"] = np.where((m.c_r + m.t_r) > 0, "random reads present (best)", "no random reads (best)")
    rows = []
    for key in ("chrom", "region", "ann", "strand", "gc_bin", "multimap"):
        for (ctx, val), g in m.groupby(["ctx", key]):
            rows.append(pd.concat([pd.Series({"stratum": key, "value": str(val), "ctx": ctx}), summarize(g)]))
    st = pd.DataFrame(rows)
    st.to_csv(out / "strata.tsv", sep="\t", index=False, float_format="%.5g")
    tf = m[m.fam > 0].copy()
    tf["family"] = tf.fam.map(famnames)
    fr = [pd.concat([pd.Series({"family": f, "ctx": ctx}), summarize(g)]) for (f, ctx), g in tf.groupby(["family", "ctx"])]
    pd.DataFrame(fr).sort_values(["ctx", "absdiff_h"], ascending=[True, False]).to_csv(
        out / "te_families.tsv", sep="\t", index=False, float_format="%.5g")
    m["bin"] = m.pos // BIN
    bins = m.groupby(["ctx", "chrom", "bin"]).apply(summarize, include_groups=False).reset_index()
    bins["te_frac"] = [region[c][b] for c, b in zip(bins.chrom, bins.bin)]
    bins.to_csv(out / "bins_100kb.tsv", sep="\t", index=False, float_format="%.5g")
    plot_bins(bins, out / "figures")
    print(st[st.ctx == "CG"].to_string())


def plot_bins(bins, outdir):
    plt.rcParams.update({"font.size": 8, "axes.edgecolor": "#c2c2c2", "axes.labelcolor": INK2,
                         "xtick.color": INK2, "ytick.color": INK2, "axes.titlecolor": INK})
    for ctx in common.CONTEXTS:
        b = bins[bins.ctx == ctx]
        fig, axes = plt.subplots(3, 5, figsize=(14, 6.5), sharey="row",
                                 gridspec_kw={"width_ratios": [b[b.chrom == c].bin.max() + 1 for c in common.CHROMS]})
        for j, c in enumerate(common.CHROMS):
            g = b[b.chrom == c]
            x = (g.bin + 0.5) * BIN / 1e6
            ax = axes[0, j]
            ax.plot(x, np.log2(g.C_ratio_h), color=S2, lw=1.2, label="historical reconstruction (E00)")
            ax.plot(x, np.log2(g.C_ratio_b), color=S1, lw=1.2, label="best reconstruction (E02 + truncation)")
            ax.axhline(0, color="#c2c2c2", lw=0.8)
            ax.set_ylim(-1.5, 2)
            ax = axes[1, j]
            ax.plot(x, g.exact_h, color=S2, lw=1.2)
            ax.plot(x, g.exact_b, color=S1, lw=1.2)
            ax.set_ylim(0, 1.02)
            ax = axes[2, j]
            ax.fill_between(x, 0, g.te_frac, color=S3, lw=0, step="mid")
            ax.set_ylim(0, 1)
            ax.set_xlabel(f"chr{c} position (Mb)")
            for ax in axes[:, j]:
                ax.grid(axis="y", color=GRID, lw=0.6)
                ax.spines[["top", "right"]].set_visible(False)
        axes[0, 0].set_ylabel("log2 C ratio\npublished / reconstruction")
        axes[1, 0].set_ylabel("share of sites with\nidentical C and T")
        axes[2, 0].set_ylabel("TE fraction\nof 100-kb bin")
        axes[0, 0].legend(loc="upper left", frameon=False, fontsize=7)
        fig.suptitle(f"{ctx}: published GSM1014124 vs reconstructions, 100-kb bins", color=INK, x=0.01, ha="left")
        fig.tight_layout()
        fig.savefig(outdir / f"genome_bins_{ctx}.png", dpi=150)
        plt.close(fig)


if __name__ == "__main__":
    main()
