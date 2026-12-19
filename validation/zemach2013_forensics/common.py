"""Shared loaders for the published-dataset forensic investigation (GSM1014124).

Publication-specific; not part of the dzmeth package.  Site tables are kept as
pandas DataFrames with columns chrom (int 1..5), pos (1-based), context
(CG/CHG/CHH), c, t and cached as .npz files next to the results so repeated
comparisons do not re-parse 37 M GFF lines.
"""
import gzip
import hashlib
import os
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd

# default: the directory containing the repository (<root>/repo/validation/zemach2013_forensics)
PROJECT = Path(os.environ.get("DZLAB_PROJECT", Path(__file__).resolve().parents[3]))
PUBLISHED = PROJECT / "data/Zemach2013/WT_roots/published"
REFERENCE = PROJECT / "data/reference/TAIR8/TAIR8_chr.fa"
CONTEXTS = ("CG", "CHG", "CHH")
CHROMS = (1, 2, 3, 4, 5)
CACHE = PROJECT / "results/comparison/Zemach2013_published_forensics_v1/cache"

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "python"))


def _awk_table(cmd):
    """Run a shell pipeline that prints 'chrom pos c t' and return a DataFrame."""
    p = subprocess.Popen(cmd, shell=True, stdout=subprocess.PIPE)
    df = pd.read_csv(p.stdout, sep="\t", header=None, names=["chrom", "pos", "c", "t"],
                     dtype={"chrom": np.int8, "pos": np.int64, "c": np.int64, "t": np.int64})
    if p.wait() != 0:
        raise RuntimeError(f"failed: {cmd}")
    return df


def _cached(name, build):
    CACHE.mkdir(parents=True, exist_ok=True)
    f = CACHE / f"{name}.pkl"
    if f.exists():
        return pd.read_pickle(f)
    df = build()
    df.to_pickle(f)
    return df


def published(ctx):
    """Published GEO single-c file of one context."""
    path = PUBLISHED / f"GSM1014124_wt_roots_bs-seq_{ctx}_single-c.gff.gz"

    def build():
        awk = r"""awk -F'\t' '{sub(/^chr/,"",$1); split($9,a,/[=;]/); print $1"\t"$4"\t"a[2]"\t"a[4]}'"""
        return _awk_table(f"gzip -dc {path} | {awk}")
    return _cached(f"published_{ctx}", build)


def sites(path, tag):
    """dzmeth sites.tsv(.gz) -> {ctx: DataFrame} restricted to covered sites."""
    def build():
        df = pd.read_csv(path, sep="\t", dtype={"chrom": str, "pos": np.int64, "strand": str,
                                                 "context": str, "c": np.int64, "t": np.int64})
        df = df[(df.c + df.t) > 0]
        name = df["chrom"].str.lower().str.replace("chr", "")
        df = df[name.isin([str(c) for c in CHROMS])].copy()   # published files hold chr1..5 only
        df["chrom"] = name[df.index].astype(np.int8)
        return df.reset_index(drop=True)
    return _cached(f"sites_{tag}", build)


def by_context(df, ctx):
    s = df[df.context == ctx]
    return s[["chrom", "pos", "strand", "c", "t"]].reset_index(drop=True)


def merge(pub, rec):
    """Outer join on (chrom, pos).  Missing counts are 0; 'in_pub'/'in_rec' flags."""
    m = pub.merge(rec, on=["chrom", "pos"], how="outer", suffixes=("_p", "_r"), indicator=True)
    m["in_pub"] = m["_merge"] != "right_only"
    m["in_rec"] = m["_merge"] != "left_only"
    for k in ("c_p", "t_p", "c_r", "t_r"):
        m[k] = m[k].fillna(0).astype(np.int64)
    return m.drop(columns="_merge")


def classify(m):
    """Per-site discrepancy class (see inventory.py)."""
    dc = m.c_p - m.c_r
    dt = m.t_p - m.t_r
    cls = np.full(len(m), "", dtype=object)
    only_p = m.in_pub & ~m.in_rec
    only_r = ~m.in_pub & m.in_rec
    both = m.in_pub & m.in_rec
    cls[only_p] = "published_only"
    cls[only_r] = "reconstructed_only"
    b = both.to_numpy()
    dcb, dtb = dc.to_numpy(), dt.to_numpy()
    conds = [
        (dcb == 0) & (dtb == 0), (dcb > 0) & (dtb == 0), (dcb == 0) & (dtb > 0),
        (dcb > 0) & (dtb > 0), (dcb < 0) & (dtb == 0), (dcb == 0) & (dtb < 0),
        (dcb < 0) & (dtb < 0), ((dcb > 0) & (dtb < 0)) | ((dcb < 0) & (dtb > 0)),
    ]
    names = ["identical", "extra_C_only", "extra_T_only", "extra_C_and_T", "missing_C_only",
             "missing_T_only", "missing_C_and_T", "opposing"]
    for c, n in zip(conds, names):
        cls[b & c] = n
    return pd.Series(cls, index=m.index, name="cls")


def read_reference(path=REFERENCE):
    """{chrom int: uppercase bytes} for chr1..chr5 (other sequences returned under their name)."""
    seqs, name, buf = {}, None, []
    with open(path, "rb") as fh:
        for line in fh:
            if line.startswith(b">"):
                if name is not None:
                    seqs[name] = b"".join(buf).upper()
                n = line[1:].split()[0].decode().lower()
                name = int(n[3:]) if n.startswith("chr") and n[3:].isdigit() else n
                buf = []
            else:
                buf.append(line.strip())
    if name is not None:
        seqs[name] = b"".join(buf).upper()
    return seqs


def md5(path, chunk=1 << 24):
    h = hashlib.md5()
    opener = open
    with opener(path, "rb") as fh:
        while b := fh.read(chunk):
            h.update(b)
    return h.hexdigest()
