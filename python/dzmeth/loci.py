"""Methylation summed over annotated loci (window_gff.pl --gff ANNOTATION, 'meth' scoring).

A locus is the set of annotation records sharing an identifier (attribute tag,
default ID).  For each locus: n = number of cytosines with data inside any of
its ranges, c and t = summed counts, methylation = c / (c + t).  Identical
ranges are counted once; distinct overlapping ranges of one locus are counted
separately, as in window_gff.pl.  Loci without data are omitted.

All ranges of a multi-range locus are used (window_gff.pl before the fix in
this repository missed all but the first range); single-range loci are
identical to the historical results.
"""
import re

import numpy as np
import pandas as pd

from .io import legacy_score_strings, open_text
from .windows import aggregate


def read_loci(path, tag="ID", feature=None):
    """Read a GFF annotation into {seqname(lower): {locus_id: [(start, end), ...]}}."""
    pat = re.compile(re.escape(tag) + r"[=\s]?([^;,]+)")
    loci = {}
    with open_text(path) as fh:
        for line in fh:
            if re.match(r"^\s*#", line) or not line.strip():
                continue
            f = line.rstrip("\r\n").split("\t")
            if len(f) < 9:
                raise ValueError(f"{path}: malformed GFF line: {line[:80]!r}")
            if feature and f[2] != feature:
                continue
            attr = f[8].replace("\r", "").replace("\n", "")
            m = pat.search(attr)
            if m:
                lid = re.sub(r'["\t\r\n]', "", m.group(1))
            else:
                lid = attr.split(";")[0] or "."
            start, end = int(f[3]), int(f[4])
            if end < start:
                raise ValueError(f"{path}: end < start in {line[:80]!r}")
            loci.setdefault(f[0].lower(), {}).setdefault(lid, []).append((start, end))
    for seq in loci.values():
        for lid, ranges in seq.items():
            seq[lid] = list(dict.fromkeys(ranges))      # unique ranges, first-seen order
    return loci


def locus_counts(pos, c, t, loci_for_seq):
    """Sum sorted 1-bp records over each locus; returns rows (id, start, end, n, c, t)."""
    ids = sorted(loci_for_seq)
    if not ids:
        return []
    flat_s, flat_e, owner = [], [], []
    for k, lid in enumerate(ids):
        for s, e in loci_for_seq[lid]:
            flat_s.append(s)
            flat_e.append(e)
            owner.append(k)
    n, cs, ts = aggregate(pos, c, t, np.array(flat_s, np.int64), np.array(flat_e, np.int64))
    owner = np.array(owner)
    N = np.bincount(owner, weights=n, minlength=len(ids)).astype(np.int64)
    C = np.bincount(owner, weights=cs, minlength=len(ids)).astype(np.int64)
    T = np.bincount(owner, weights=ts, minlength=len(ids)).astype(np.int64)
    rows = []
    for k, lid in enumerate(ids):
        r = loci_for_seq[lid]
        rows.append((lid, r[0][0], r[-1][1], int(N[k]), int(C[k]), int(T[k])))
    return rows


def compute_loci(records, loci):
    """records: DataFrame chrom, pos (sorted within chrom, 1-bp), c, t[, context].

    Returns DataFrame chrom, id, start, end, n, c, t for loci with data, ordered
    as window_gff.pl prints them (sequence name, then locus id).
    """
    out = []
    chroms = sorted(set(records["chrom"].astype(str).str.lower()))
    lower = records["chrom"].astype(str).str.lower()
    for chrom in chroms:
        sub = records[lower == chrom]
        pos = sub["pos"].to_numpy(np.int64)
        order = np.argsort(pos, kind="stable")
        pos = pos[order]
        c = sub["c"].to_numpy(np.int64)[order]
        t = sub["t"].to_numpy(np.int64)[order]
        for lid, s, e, n, cc, tt in locus_counts(pos, c, t, loci.get(chrom, {})):
            if n > 0 and (cc or tt):
                out.append((chrom, lid, s, e, n, cc, tt))
    return pd.DataFrame(out, columns=["chrom", "id", "start", "end", "n", "c", "t"])


def legacy_locus_lines(df):
    score = legacy_score_strings(df["c"], df["t"]) if len(df) else []
    return [f"{r.chrom}\tdzlab\tlocus\t{r.start}\t{r.end}\t{s}\t.\t.\tID={r.id}; c={r.c}; n={r.n}; t={r.t}\n"
            for r, s in zip(df.itertuples(index=False), score)]


def write_loci(df, path, legacy_gff=False, context=None):
    with open_text(path, "w") as fh:
        if legacy_gff:
            fh.writelines(legacy_locus_lines(df))
        else:
            d = df.copy()
            if context:
                d.insert(4, "context", context)
            d.to_csv(fh, sep="\t", index=False)
