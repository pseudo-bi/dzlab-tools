"""Reading and writing of methylation tables.

The native per-cytosine table (``sites.tsv.gz``) has one line per reference
cytosine with at least one informative read base::

    chrom  pos  strand  context  c  t

pos is 1-based; c and t are integer counts of reads showing C (methylated) and
T (unmethylated) at that cytosine.  Methylation fractions are derived, never
stored.

Legacy DZLab GFF files (single-c, .merged, published single-c) can be read as
well: start, end, score and the c=..;t=.. attribute are used.
"""
import gzip
import os
import shutil
import subprocess
from contextlib import contextmanager

import numpy as np
import pandas as pd

SITE_COLUMNS = ["chrom", "pos", "strand", "context", "c", "t"]
CONTEXTS = ("CG", "CHG", "CHH")


def _pigz():
    return shutil.which("pigz")


@contextmanager
def open_text(path, mode="r", threads=4):
    """Open a possibly gzip-compressed text file; uses pigz when available."""
    path = os.fspath(path)
    gz = path.endswith(".gz")
    if not gz:
        with open(path, mode) as fh:
            yield fh
        return
    pigz = _pigz()
    if pigz and mode.startswith("w"):
        with open(path, "wb") as raw:
            proc = subprocess.Popen([pigz, "-p", str(threads), "-c"], stdin=subprocess.PIPE, stdout=raw,
                                    text=True, bufsize=1 << 20)
            try:
                yield proc.stdin
            finally:
                proc.stdin.close()
                if proc.wait() != 0:
                    raise OSError(f"pigz failed writing {path}")
        return
    if pigz and mode.startswith("r"):
        proc = subprocess.Popen([pigz, "-dc", path], stdout=subprocess.PIPE, text=True, bufsize=1 << 20)
        try:
            yield proc.stdout
        finally:
            proc.stdout.close()
            rc = proc.wait()
            if rc not in (0, -13):          # -13: reader stopped early (SIGPIPE)
                raise OSError(f"pigz failed reading {path}")
        return
    with gzip.open(path, mode + ("t" if "t" not in mode else ""), compresslevel=6) as fh:
        yield fh


def read_sites(path):
    """Read a native sites table into a DataFrame (input order is preserved)."""
    dtypes = {"chrom": "category", "pos": np.int64, "strand": "category",
              "context": "category", "c": np.int64, "t": np.int64}
    with open_text(path) as fh:
        df = pd.read_csv(fh, sep="\t", dtype=dtypes, engine="c")
    missing = [c for c in SITE_COLUMNS if c not in df.columns]
    if missing:
        raise ValueError(f"{path}: not a sites table (missing columns {missing})")
    if len(df) and ((df["c"] < 0).any() or (df["t"] < 0).any()):
        raise ValueError(f"{path}: negative counts")
    return df


def write_sites(df, path):
    with open_text(path, "w") as fh:
        df[SITE_COLUMNS].to_csv(fh, sep="\t", index=False)


def read_gff_sites(path, context=None):
    """Read a legacy single-cytosine GFF (single-c, .merged or published).

    Returns a DataFrame with chrom (lower-cased, as the original tools do), start,
    end, score (float, NaN for '.'), c, t and, where present, strand/context
    (column 3 of single-c files).  Comment lines are skipped.
    """
    cols = ["chrom", "source", "feature", "start", "end", "score", "strand", "frame", "attribute"]
    with open_text(path) as fh:
        df = pd.read_csv(fh, sep="\t", header=None, names=cols, comment="#", dtype=str,
                         keep_default_na=False, engine="c")
    out = pd.DataFrame({
        "chrom": df["chrom"].str.lower().astype("category"),
        "start": df["start"].astype(np.int64),
        "end": df["end"].astype(np.int64),
    })
    out["score"] = pd.to_numeric(df["score"].where(df["score"] != "."), errors="coerce")
    ct = df["attribute"].str.extract(r"c=(\d+).*?t=(\d+)")
    out["c"] = pd.to_numeric(ct[0]).fillna(0).astype(np.int64)
    out["t"] = pd.to_numeric(ct[1]).fillna(0).astype(np.int64)
    out["feature"] = df["feature"]
    out["strand"] = df["strand"]
    if context is not None:
        out["context"] = context
    return out


def legacy_score_strings(c, t):
    """The score text countMethylation/window_gff print for c/(c+t): '%g'."""
    c = np.asarray(c, dtype=np.int64)
    t = np.asarray(t, dtype=np.int64)
    pairs = np.stack([c, t], axis=1)
    uniq, inverse = np.unique(pairs, axis=0, return_inverse=True)
    text = np.array(["%g" % (a / (a + b)) if a + b else "0" for a, b in uniq], dtype=object)
    return text[inverse.ravel()]


def legacy_scores(c, t):
    """c/(c+t) rounded exactly as the legacy GFF text representation ('%g')."""
    c = np.asarray(c, dtype=np.int64)
    t = np.asarray(t, dtype=np.int64)
    pairs = np.stack([c, t], axis=1)
    uniq, inverse = np.unique(pairs, axis=0, return_inverse=True)
    val = np.array([float("%g" % (a / (a + b))) if a + b else 0.0 for a, b in uniq])
    return val[inverse.ravel()]


def sequence_order(names):
    """Order of first appearance (used to keep FASTA/sites chromosome order)."""
    seen = {}
    for n in names:
        if n not in seen:
            seen[n] = len(seen)
    return list(seen)
