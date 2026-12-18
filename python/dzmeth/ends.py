"""Gene-end profiles (ends_analysis.pl semantics).

Definitions (identical to ends_analysis.pl):

* Annotation records are keyed by (sequence, start); a later record with the
  same start replaces an earlier one.  The locus identifier is the last
  `<tag>=(\\w+)` match of the attribute (whole attribute if there is none).
* For every locus an analysis region is derived from the chosen end (5' = start
  of + strand / end of - strand loci; 3' the opposite) +- `distance`, limited
  by the neighbouring loci (sorted by start) according to the stop flag:
    0  no neighbour limit
    2  stop at the previous locus' end / next locus' start, and at the locus'
       own other end
    6  as 2, but stop `stop_distance` bp before the locus' other end
  Regions with start > end are dropped; regions are keyed by their start (a
  later locus with the same region start replaces an earlier one).
* Each data record (score not '.') is assigned to the region found by binary
  search over regions sorted by start (if regions overlap, the one the search
  meets first), binned as int((pos - anchor + half) / bin_width) with
  half = bin_width * int(distance / bin_width) and anchor the selected end; bins
  of '-' strand loci are reversed on output so that output bins always run
  upstream -> downstream of the end.  Bins outside [0, 2*int(distance/bin_width))
  are ignored.
* The value of a locus in a bin is the arithmetic mean of the record scores
  (score * overlap/record length; 1-bp sites have weight 1).  Missing bins are
  'na'.  Output: one line per locus with data, sorted by identifier.

Score of a site = c / (c + t).  `round_scores=True` uses the value as printed
in legacy GFF files ('%g'), which is what ends_analysis.pl received.

legacy_last_locus=True reproduces the historical exclusion of the last locus
of every sequence (trailing neighbour sentinel at position 0).
"""
import math
import re

import numpy as np

from .io import open_text

INF = float("inf")


def read_annotation(path, tag="ID"):
    """{seq: {start: (start, end, strand, id)}} as index_gff_annotation()."""
    pat = re.compile(r".*" + re.escape(tag) + r"=(\w+).*") if tag else None
    ann = {}
    with open_text(path) as fh:
        for line in fh:
            if re.match(r"^\s*#", line) or not line.strip():
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9:
                raise ValueError(f"{path}: malformed GFF line: {line[:80]!r}")
            attr = f[8].replace("\r", "").replace("\n", "")
            if pat:
                m = pat.search(attr)
                if m:
                    attr = attr[:m.start()] + m.group(1) + attr[m.end():]
            start, end = int(f[3]), int(f[4])
            ann.setdefault(f[0].lower(), {})[start] = (start, end, f[6], attr)
    return ann


def _min_max(cur, five, three, distance):
    rev = (five and cur[2] == "-") or (three and cur[2] == "+")
    anchor = cur[1] if rev else cur[0]
    lo, hi = anchor - distance, anchor + distance
    return (0 if lo < 0 else lo), hi, rev


def flag_region(flag, prev, cur, nxt, five, three, distance, stop_distance):
    lo, hi, rev = _min_max(cur, five, three, distance)
    if flag == 0:
        return lo, hi
    if flag == 2:
        if rev:
            return max(cur[0], prev[1], lo), min(nxt[0], hi)
        return max(prev[1], lo), min(cur[1], nxt[0], hi)
    if flag == 6:
        if not stop_distance:
            raise ValueError("stop flag 6 requires a stop distance")
        if rev:
            return max(cur[0] + stop_distance, prev[1], lo), min(nxt[0], hi)
        return max(prev[1], lo), min(cur[1] - stop_distance, nxt[0], hi)
    raise ValueError(f"stop flag {flag} is not implemented (as in ends_analysis.pl: 0, 2, 6)")


def build_regions(ann, end, distance, stop_flag, stop_distance, legacy_last_locus=False):
    """{seq: sorted arrays (rstart, rend, strand, id, gstart, gend)}."""
    five, three = end == 5, end == 3
    if not (five or three):
        raise ValueError("end must be 5 or 3")
    trailing = (0, 0, "+", "") if legacy_last_locus else (INF, INF, "+", "")
    out = {}
    for seq in sorted(ann):
        loci = [ann[seq][s] for s in sorted(ann[seq])]
        mem = [(0, 0, "+", "")] + loci + [trailing]
        regions = {}
        for i in range(1, len(mem) - 1):
            prev, cur, nxt = mem[i - 1], mem[i], mem[i + 1]
            fs, fe = flag_region(stop_flag, prev, cur, nxt, five, three, distance, stop_distance)
            if fs <= fe:
                regions[fs] = (fs, fe, cur[2], cur[3], cur[0], cur[1])
        keys = sorted(regions)
        r = [regions[k] for k in keys]
        out[seq] = {
            "rstart": np.array([x[0] for x in r], dtype=np.float64),
            "rend": np.array([x[1] for x in r], dtype=np.float64),
            "strand": np.array([x[2] for x in r], dtype=object),
            "id": np.array([x[3] for x in r], dtype=object),
            "gstart": np.array([x[4] for x in r], dtype=np.int64),
            "gend": np.array([x[5] for x in r], dtype=np.int64),
        }
    return out


def binary_search(rstart, rend, qstart, qend):
    """Vectorised emulation of ends_analysis.pl binary_range_search; -1 = none."""
    n = len(rstart)
    found = np.full(len(qstart), -1, dtype=np.int64)
    if n == 0 or len(qstart) == 0:
        return found
    low = np.zeros(len(qstart), dtype=np.int64)
    high = np.full(len(qstart), n - 1, dtype=np.int64)
    active = np.ones(len(qstart), dtype=bool)
    while True:
        idx = np.flatnonzero(active & (low <= high))
        if not len(idx):
            break
        tr = (low[idx] + high[idx]) // 2
        go_right = rend[tr] < qstart[idx]
        go_left = ~go_right & (rstart[tr] > qend[idx])
        hit = ~go_right & ~go_left
        low[idx[go_right]] = tr[go_right] + 1
        high[idx[go_left]] = tr[go_left] - 1
        found[idx[hit]] = tr[hit]
        active[idx[hit]] = False
    return found


def ends_profile(records, regions, end, bin_width, distance):
    """records: dict of arrays chrom (lower-case str), start, end, score; in input order.

    Returns (gene_ids sorted, matrix of means [genes x bins] with NaN = 'na').
    """
    nbins = 2 * int(distance / bin_width)
    half = bin_width * (nbins // 2)
    five = end == 5
    keys_all, w_all, g_all, strand_all = [], [], [], []
    gene_index = {}
    chrom = records["chrom"]
    for seq in list(dict.fromkeys(chrom)):
        sel = np.flatnonzero(chrom == seq)
        reg = regions.get(seq)
        if reg is None or not len(sel):
            continue
        qs = records["start"][sel].astype(np.float64)
        qe = records["end"][sel].astype(np.float64)
        sc = records["score"][sel]
        ok = ~np.isnan(sc)
        qs, qe, sc = qs[ok], qe[ok], sc[ok]
        hit = binary_search(reg["rstart"], reg["rend"], qs, qe)
        m = hit >= 0
        qs, qe, sc, hit = qs[m], qe[m], sc[m], hit[m]
        region_gene = np.array([gene_index.setdefault(g, len(gene_index)) for g in reg["id"]], dtype=np.int64)
        strand = reg["strand"][hit]
        rev = (strand == "-") if five else (strand == "+")
        anchor = np.where(rev, reg["gend"][hit], reg["gstart"][hit]).astype(np.int64)
        idx = np.trunc((qs.astype(np.int64) - anchor + half) / bin_width).astype(np.int64)
        lo = np.maximum(reg["rstart"][hit], qs)
        hi = np.minimum(reg["rend"][hit], qe)
        weight = (np.abs(hi - lo) + 1) / (qe - qs + 1)
        gidx = region_gene[hit]
        valid = (idx >= 0) & (idx < nbins)      # other bins are never printed
        keys_all.append(np.where(valid, gidx * nbins + idx, -1))
        w_all.append(sc * weight)
        g_all.append(gidx)
        strand_all.append(strand == "-")
    if not keys_all:
        return [], np.zeros((0, nbins))
    keys = np.concatenate(keys_all)
    w = np.concatenate(w_all)
    g = np.concatenate(g_all)
    minus_rec = np.concatenate(strand_all)
    ngenes = len(gene_index)
    # loci with at least one assigned record are reported; strand = that of the last record
    last = np.full(ngenes, -1, dtype=np.int64)
    np.maximum.at(last, g, np.arange(len(g)))
    present = last >= 0
    m = keys >= 0
    size = ngenes * nbins
    sums = np.bincount(keys[m], weights=w[m], minlength=size)      # sequential, input order
    counts = np.bincount(keys[m], minlength=size)
    with np.errstate(invalid="ignore", divide="ignore"):
        mean = np.where(counts > 0, sums / np.maximum(counts, 1), np.nan).reshape(ngenes, nbins)
    names = sorted(n for n, k in gene_index.items() if present[k])
    rows = np.array([gene_index[n] for n in names], dtype=np.int64)
    mat = mean[rows] if len(rows) else np.zeros((0, nbins))
    minus = minus_rec[last[rows]] if len(rows) else np.zeros(0, bool)
    mat[minus] = mat[minus][:, ::-1]
    return names, mat


def format_ends(names, mat, genes=None):
    keep = set(genes) if genes is not None else None
    lines = []
    for name, row in zip(names, mat):
        if keep is not None and name not in keep:
            continue
        vals = ["na" if math.isnan(v) else "%g" % v for v in row]
        lines.append(name + "\t" + "\t".join(vals) + "\n")
    return lines
