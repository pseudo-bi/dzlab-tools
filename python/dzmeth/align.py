"""Alignment and methylation calling for single-end bisulfite reads.

Same analytical method as bs-seq.pl in single-end mode:

1. reads are C->T converted; two fragments of every read (--left-splice and
   --right-splice, e.g. bases 1-45 and 46-76) are aligned separately with
   bowtie 1 (-v MISMATCHES --best [--strata -k K -m K] --norc) against the C->T
   converted forward and reverse-complement reference;
2. fragments are kept as correlatePairedEnds.pl does for single ends;
3. C and T read bases are counted at reference cytosines (countMethylation.pl).

Differences in execution, not in method: the reads are split round-robin into
chunks aligned by independent single-threaded bowtie processes (bowtie's output
per read does not depend on the other reads, so the merged result is identical
to one process; verified against the historical outputs), and steps 2-3 run in
the compiled helper dzmeth-bscall without intermediate files beyond the bowtie
output.  legacy=True reproduces the two historical errors (see dzmeth-bscall).
"""
import os
import re
import shlex
import shutil
import subprocess
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from . import tools


def bowtie_args(index, mismatches, trim5, trim3, max_hits):
    args = [index, "-f", "-B", "1", "-v", str(mismatches), "-5", str(trim5), "-3", str(trim3), "--best"]
    if max_hits:
        args += ["--strata", "-k", str(max_hits), "-m", str(max_hits)]
    return args + ["--norc", "--mm"]


_BT_PATTERNS = {
    "reads_processed": r"# reads processed: (\d+)",
    "reads_aligned": r"# reads with at least one reported alignment: (\d+)|# reads with at least one alignment: (\d+)",
    "reads_failed": r"# reads that failed to align: (\d+)",
    "reads_suppressed": r"# reads with alignments suppressed due to -m: (\d+)",
    "alignments": r"Reported (\d+) alignments",
}


def _parse_bowtie_log(text):
    out = {}
    for key, pat in _BT_PATTERNS.items():
        m = re.search(pat, text)
        if m:
            out[key] = int(next(g for g in m.groups() if g is not None))
    return out


def call_methylation(reads, reference, index, out_dir, *, read_size, left_splice, right_splice,
                     mismatches=2, max_hits=10, library_size=0, trust_dash_2=False, legacy=False,
                     threads=None, chunks=None, bowtie=None, temp_dir=None, keep_temp=False, log=print):
    """Align and call; writes <out_dir>/sites.tsv (uncompressed) and summaries.

    Returns dict with paths and timings.
    """
    threads = threads or os.cpu_count() or 1
    chunks = chunks or 2 * threads
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    tmp = Path(temp_dir) if temp_dir else out_dir / "tmp"
    tmp.mkdir(parents=True, exist_ok=True)
    bscall = tools.bscall()
    bowtie_cmd = shlex.split(bowtie or tools.bowtie())
    timings = {}

    t0 = time.time()
    subprocess.run([bscall, "prepare", "--chunks", str(chunks), "--out-prefix", str(tmp / "reads"),
                    *map(str, reads)], check=True, stdout=subprocess.DEVNULL)
    timings["prepare_s"] = time.time() - t0
    log(f"prepared {chunks} read chunks ({timings['prepare_s']:.1f} s)")

    trims = {
        "left": (left_splice[0] - 1, read_size - left_splice[1]),
        "right": (right_splice[0] - 1, read_size - right_splice[1]),
    }

    def job(side, k):
        t5, t3 = trims[side]
        cmd = bowtie_cmd + bowtie_args(index, mismatches, t5, t3, max_hits) + \
            [str(tmp / f"reads.{k}.fa"), str(tmp / f"{side}.{k}.out")]
        res = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
        if res.returncode != 0:
            raise RuntimeError(f"bowtie failed ({' '.join(cmd)}):\n{res.stderr[-2000:]}")
        return side, _parse_bowtie_log(res.stderr)

    t0 = time.time()
    bt = {"left": {}, "right": {}}
    with ThreadPoolExecutor(max_workers=threads) as pool:
        futures = [pool.submit(job, side, k) for side in ("right", "left") for k in range(chunks)]
        for f in futures:
            side, stats = f.result()
            for key, v in stats.items():
                bt[side][key] = bt[side].get(key, 0) + v
    timings["bowtie_s"] = time.time() - t0
    log(f"bowtie: {chunks} chunks x 2 fragments on {threads} workers ({timings['bowtie_s']:.1f} s)")

    t0 = time.time()
    sites = out_dir / "sites.tsv"
    cmd = [bscall, "call", "--reference", str(reference), "--chunks", str(chunks),
           "--left", str(tmp / "left"), "--right", str(tmp / "right"),
           "--read-size", str(read_size),
           "--left-splice", *map(str, left_splice), "--right-splice", *map(str, right_splice),
           "--max-hits", str(max_hits), "--library-size", str(library_size),
           "--sites", str(sites), "--summary", str(out_dir / "call_summary.tsv")]
    if trust_dash_2:
        cmd.append("--trust-dash-2")
    if legacy:
        cmd.append("--legacy")
    subprocess.run(cmd + [str(r) for r in reads], check=True)
    timings["call_s"] = time.time() - t0
    log(f"fragment selection and counting ({timings['call_s']:.1f} s)")

    with open(out_dir / "bowtie_summary.tsv", "w") as fh:
        fh.write("fragment\tkey\tvalue\n")
        for side in ("left", "right"):
            for key, v in sorted(bt[side].items()):
                fh.write(f"{side}\t{key}\t{v}\n")

    tmp_bytes = sum(p.stat().st_size for p in tmp.iterdir() if p.is_file())
    if not keep_temp:
        shutil.rmtree(tmp)
    return {"sites": sites, "timings": timings, "temp_bytes": tmp_bytes, "bowtie": bt}
