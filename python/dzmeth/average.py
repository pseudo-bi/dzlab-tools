"""Average gene-end matrices per bin (average_ends_new.pl semantics).

For each bin: mean, standard deviation and variance (n - 1 denominator),
standard error std/sqrt(n), number of loci with a value, and the values at
sorted positions int(n/4), int(n/2), int(3n/4) of the sorted data (the
original tool's quartile definition).  Locus values are taken as printed in
the ends file ('na' = missing).  Each locus contributes equally (mean of
locus means, not coverage weighted).

Arithmetic follows Statistics::Descriptive 3.08 exactly: sequential sums of
x and x**2, variance = (sumsq - n*mean**2)/(n - 1), clamped at 0.
Bins without any value are reported with n = 0 and NA statistics.
"""
import math


def read_ends(path):
    rows = []
    with open(path) as fh:
        for line in fh:
            line = line.replace("\r", "").replace("\n", "")
            if not line:
                continue
            f = line.split("\t")
            rows.append((f[0], f[1:]))
    return rows


def bin_stats(values):
    n = len(values)
    if n == 0:
        return None
    s = 0.0
    sq = 0.0
    for v in values:            # sequential accumulation (not compensated, not pairwise)
        s += v
        sq += v ** 2
    mean = s / n
    if n == 1:
        var = 0.0
    else:
        var = sq - n * mean ** 2
        var = 0.0 if var < 0 else var / (n - 1)
    std = math.sqrt(var)
    srt = sorted(values)
    return mean, std, var, std / math.sqrt(n), n, srt[n // 4], srt[n // 2], srt[(n * 3) // 4]


def average_lines(rows, nscores, bin_width):
    cols = [[] for _ in range(nscores)]
    for _, vals in rows:
        for k in range(min(nscores, len(vals))):
            if vals[k] != "na":
                cols[k].append(float(vals[k]))
    out = ["bin\tmean\tstd\tvar\tste\tnumscores\t25%\t50%\t75%\n"]
    for k in range(nscores):
        label = k * bin_width - (nscores // 2) * bin_width
        st = bin_stats(cols[k])
        if st is None:
            out.append(f"{label}\tNA\tNA\tNA\tNA\t0\tNA\tNA\tNA\t\n")
        else:
            mean, std, var, ste, n, q1, q2, q3 = st
            out.append("%d\t%f\t%f\t%f\t%f\t%d\t%f\t%f\t%f\t\n" % (label, mean, std, var, ste, n, q1, q2, q3))
    return out
