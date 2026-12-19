#!/usr/bin/env python3
"""Write a sites table as single-c GFF files in the format of the published
GSM1014124 files, and check that format against the published files themselves.

Published format (determined from the files, not documented):
  chrN <TAB> dzlab <TAB> window <TAB> pos <TAB> pos <TAB> score <TAB><TAB><TAB> c=C;t=T <CR><LF>
  score = c/(c+t) as a single-precision float, printed to 7 decimal places, ties rounded away from zero, trailing zeros dropped and no
  leading zero ("1", "0", ".6666667", ".0714286").
Rows: only sites with c+t > 0 on chr1..chr5, sorted by chromosome and position.

    export_gff.py SITES.tsv.gz OUTDIR PREFIX     write PREFIX_<ctx>_single-c.gff.gz
    export_gff.py --check-published              regenerate each published file from its own
                                                 c and t values and compare byte for byte
"""
import gzip
from decimal import ROUND_HALF_UP, Decimal
import hashlib
import sys

import numpy as np
import pandas as pd

import common


Q7 = Decimal("1e-7")


def fmt_scores(c, t):
    out = []
    for x in (c / (c + t)).astype(np.float32).astype(np.float64):  # single precision
        v = format(Decimal(x).quantize(Q7, ROUND_HALF_UP), "f").rstrip("0").rstrip(".")  # ties away from zero
        out.append(v[1:] if v.startswith("0.") else v)
    return out


def lines(df):
    sc = fmt_scores(df.c.to_numpy(np.float64), df.t.to_numpy(np.float64))
    pos = df.pos.astype(str).to_numpy()
    chrom = ("chr" + df.chrom.astype(str)).to_numpy()
    body = [f"{ch}\tdzlab\twindow\t{p}\t{p}\t{s}\t\t\tc={c};t={t}\r\n"
            for ch, p, s, c, t in zip(chrom, pos, sc, df.c.to_numpy(), df.t.to_numpy())]
    return "".join(body).encode()


def check_published():
    ok = True
    for ctx in common.CONTEXTS:
        path = common.PUBLISHED / f"GSM1014124_wt_roots_bs-seq_{ctx}_single-c.gff.gz"
        raw = gzip.open(path).read()
        p = common.published(ctx).rename(columns={"c": "c", "t": "t"})
        mine = lines(p)
        same = mine == raw
        ok &= same
        print(ctx, "regenerated from published c/t:", "byte-identical" if same else "DIFFERENT",
              hashlib.md5(raw).hexdigest(), hashlib.md5(mine).hexdigest())
        if not same:
            a, b = raw.split(b"\n"), mine.split(b"\n")
            for i, (x, y) in enumerate(zip(a, b)):
                if x != y:
                    print("  first difference at line", i + 1, x, y)
                    break
    return ok


def main():
    if sys.argv[1:] == ["--check-published"]:
        sys.exit(0 if check_published() else 1)
    sites, outdir, prefix = sys.argv[1:4]
    s = pd.read_csv(sites, sep="\t")
    s = s[s.chrom.isin([f"chr{c}" for c in common.CHROMS]) & ((s.c + s.t) > 0)].copy()
    s["chrom"] = s.chrom.str[3:].astype(int)
    for ctx in common.CONTEXTS:
        d = s[s.context == ctx].groupby(["chrom", "pos"], as_index=False)[["c", "t"]].sum()
        d = d.sort_values(["chrom", "pos"])
        with gzip.open(f"{outdir}/{prefix}_{ctx}_single-c.gff.gz", "wb") as f:
            f.write(lines(d))
        print(ctx, len(d), "rows")


if __name__ == "__main__":
    main()
