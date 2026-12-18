"""Small readers for the original DZLab Tools text formats (test helpers)."""
import gzip
import re
from collections import defaultdict

_CT = re.compile(r"c=(\d+).*t=(\d+)")


def opener(path):
    path = str(path)
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path)


def read_single_c(path, merge=True):
    """Read a countMethylation.pl single-c GFF.

    Returns {(chrom, pos, strand, context): [c, t]}.  Duplicate coordinates
    (emitted by countMethylation.pl across buffer flushes) are summed when
    `merge` is true, which is what window_gff.pl --width 1 does.
    """
    out = defaultdict(lambda: [0, 0]) if merge else []
    with opener(path) as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            f = line.rstrip("\n").split("\t")
            m = _CT.search(f[8])
            c, t = int(m.group(1)), int(m.group(2))
            key = (f[0], int(f[3]), f[6], f[2])
            if merge:
                out[key][0] += c
                out[key][1] += t
            else:
                out.append((key, c, t))
    return dict(out) if merge else out


def read_expected_tsv(path):
    """Read expected_single_c.tsv -> {(chrom, pos, strand, context): [c, t]}."""
    out = {}
    with open(path) as fh:
        next(fh)
        for line in fh:
            chrom, pos, strand, ctx, c, t = line.split()
            out[(chrom, int(pos), strand, ctx)] = [int(c), int(t)]
    return out


def read_window_gff(path):
    """Read window_gff.pl output -> list of (chrom, start, end, score, attrs-dict)."""
    rows = []
    with opener(path) as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            f = line.rstrip("\n").split("\t")
            attrs = {}
            if f[8] != ".":
                for kv in f[8].split(";"):
                    kv = kv.strip()
                    if "=" in kv:
                        k, v = kv.split("=", 1)
                        attrs[k] = v
            rows.append((f[0], int(f[3]), int(f[4]), f[5], attrs))
    return rows
