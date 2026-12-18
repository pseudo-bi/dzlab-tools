"""Fixed-width windows over per-cytosine counts (window_gff.pl --width/--step).

For each sequence and context the windows start at 1, 1+step, 1+2*step, ...
and cover [i, i+width-1] while i <= upper-width+1, followed by one partial
window [i, upper] where `upper` is the position of the last cytosine with data
(as in window_gff.pl).  Per window: n = number of cytosines with c+t > 0,
c and t = summed counts; methylation = c / (c + t).

Instead of window_gff.pl's binary search per window, counts are aggregated with
cumulative sums over the sorted positions (O(sites + windows)).

legacy_last_window=True reproduces the historical omission of a final 1-bp
window (when upper = step*k + 1).
"""
import numpy as np
import pandas as pd

from .io import legacy_score_strings, open_text, CONTEXTS


def window_bounds(upper, width, step, legacy_last_window=False):
    """Windows [1 + k*step, min(1 + k*step + width - 1, upper)] for all starts <= upper.

    legacy_last_window: drop a partial window that starts exactly at `upper`
    (window_gff.pl before the fix; it then lost the last position's data).
    """
    if upper < 1:
        return np.zeros(0, np.int64), np.zeros(0, np.int64)
    starts = 1 + step * np.arange((upper - 1) // step + 1, dtype=np.int64)
    ends = np.minimum(starts + width - 1, upper)
    if legacy_last_window:
        keep = ~((starts == upper) & (starts > upper - width + 1))
        starts, ends = starts[keep], ends[keep]
    return starts, ends


def aggregate(pos, c, t, starts, ends):
    """Sum counts of sorted 1-bp records at `pos` over [starts, ends] (inclusive)."""
    lo = np.searchsorted(pos, starts, side="left")
    hi = np.searchsorted(pos, ends, side="right")
    cc = np.concatenate([[0], np.cumsum(c, dtype=np.int64)])
    tc = np.concatenate([[0], np.cumsum(t, dtype=np.int64)])
    return hi - lo, cc[hi] - cc[lo], tc[hi] - tc[lo]


def compute_windows(sites, width, step=None, legacy_last_window=False):
    """Windows for every (chrom, context) present in `sites`.

    Returns a DataFrame chrom, context, start, end, n, c, t (all windows,
    including empty ones, in sequence order then position).
    """
    step = step or width
    if width < 1 or step < 1:
        raise ValueError("width and step must be positive")
    parts = []
    chrom_order = list(dict.fromkeys(sites["chrom"].astype(str)))
    for chrom in chrom_order:
        sub = sites[sites["chrom"].astype(str) == chrom]
        for ctx in CONTEXTS:
            s = sub[sub["context"].astype(str) == ctx]
            s = s[(s["c"] + s["t"]) > 0]
            if not len(s):
                continue
            pos = s["pos"].to_numpy(np.int64)
            if np.any(np.diff(pos) <= 0):
                raise ValueError(f"sites of {chrom}/{ctx} are not sorted and unique")
            starts, ends = window_bounds(int(pos[-1]), width, step, legacy_last_window)
            n, c, t = aggregate(pos, s["c"].to_numpy(np.int64), s["t"].to_numpy(np.int64), starts, ends)
            parts.append(pd.DataFrame({"chrom": chrom, "context": ctx, "start": starts, "end": ends,
                                       "n": n, "c": c, "t": t}))
    if not parts:
        return pd.DataFrame(columns=["chrom", "context", "start", "end", "n", "c", "t"])
    return pd.concat(parts, ignore_index=True)


def write_windows_tsv(win, path, include_empty=False):
    """Native output: chrom start end context n c t (non-empty windows unless include_empty)."""
    w = win if include_empty else win[win["n"] > 0]
    with open_text(path, "w") as fh:
        w[["chrom", "start", "end", "context", "n", "c", "t"]].to_csv(fh, sep="\t", index=False)


def legacy_window_lines(win_chrom_ctx, seqname, feature="window"):
    """window_gff.pl --no-skip GFF lines for one sequence and context."""
    w = win_chrom_ctx
    n = w["n"].to_numpy()
    c = w["c"].to_numpy()
    t = w["t"].to_numpy()
    start = w["start"].to_numpy()
    end = w["end"].to_numpy()
    has = (n > 0) & ((c + t) > 0)
    score = np.full(len(w), ".", dtype=object)
    if has.any():
        score[has] = legacy_score_strings(c[has], t[has])
    lines = []
    seqname = seqname.lower()
    for i in range(len(w)):
        if has[i]:
            lines.append(f"{seqname}\tdzlab\t{feature}\t{start[i]}\t{end[i]}\t{score[i]}\t.\t.\t"
                         f"c={c[i]}; n={n[i]}; t={t[i]}\n")
        else:
            lines.append(f"{seqname}\tdzlab\t{feature}\t{start[i]}\t{end[i]}\t.\t.\t.\t.\n")
    return lines


def write_legacy_window_gffs(win, out_dir, base_name, width):
    """Write <out_dir>/<base>-<chrom>.w<width>-<CTX>.gff exactly as bs-seq.pl does."""
    import os
    os.makedirs(out_dir, exist_ok=True)
    written = []
    for (chrom, ctx), w in win.groupby(["chrom", "context"], sort=False, observed=True):
        path = os.path.join(out_dir, f"{base_name}-{chrom.lower()}.w{width}-{ctx}.gff")
        with open(path, "w") as fh:
            fh.writelines(legacy_window_lines(w, chrom))
        written.append(path)
    return written
