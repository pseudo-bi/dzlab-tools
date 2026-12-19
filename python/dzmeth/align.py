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
to one process; verified against the historical outputs).  Converted reads are
never written to disk: one `dzmeth-bscall prepare --select k` process per chunk
streams them through pipes to the two bowtie processes of that chunk, which
write only the columns used later (--suppress 5,6,7), gzip-compressed.  Steps 2-3 run in the
compiled helper dzmeth-bscall.  legacy=True reproduces the two historical
errors (see dzmeth-bscall).
"""
import os
import re
import shlex
import shutil
import subprocess
import tempfile
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from . import tools


def bowtie_args(index, mismatches, trim5, trim3, max_hits):
    args = [index, "-f", "-B", "1", "-v", str(mismatches), "-5", str(trim5), "-3", str(trim3), "--best"]
    if max_hits:
        args += ["--strata", "-k", str(max_hits), "-m", str(max_hits)]
    return args + ["--norc", "--mm", "--suppress", "5,6,7"]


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
    chunks = chunks or threads
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    # Temporary files live in a private directory created inside the requested
    # location (default: the output directory).  Only that private directory is
    # ever removed, so a --temp-dir that holds other files is never touched.
    tmp_base = Path(temp_dir) if temp_dir else out_dir
    tmp_base.mkdir(parents=True, exist_ok=True)
    tmp = Path(tempfile.mkdtemp(prefix="dzmeth-tmp-", dir=tmp_base))
    try:
        bscall = tools.bscall()
        bowtie_cmd = shlex.split(bowtie or tools.bowtie())
        compressor = [shutil.which("pigz"), "-1", "-p", "1", "-c"] if shutil.which("pigz") else ["gzip", "-1", "-c"]
        timings = {}
        trims = {
            "left": (left_splice[0] - 1, read_size - left_splice[1]),
            "right": (right_splice[0] - 1, read_size - right_splice[1]),
        }

        def job(k):
            """prepare --select k | (bowtie left, bowtie right), both via pipes."""
            fds = {side: os.pipe() for side in ("left", "right")}
            procs, errs = {}, {}
            try:
                for side in ("left", "right"):
                    t5, t3 = trims[side]
                    errs[side] = open(tmp / f"{side}.{k}.log", "w+")
                    cmd = bowtie_cmd + bowtie_args(index, mismatches, t5, t3, max_hits) + ["-"]
                    procs[side] = subprocess.Popen(cmd, stdin=fds[side][0], stdout=subprocess.PIPE,
                                                   stderr=errs[side])
                    os.close(fds[side][0])
                    # the output is gzip-compressed on the fly (dzmeth-bscall reads it through zlib)
                    with open(tmp / f"{side}.{k}.out", "wb") as fh:
                        procs[side + "_gz"] = subprocess.Popen(compressor, stdin=procs[side].stdout, stdout=fh)
                    procs[side].stdout.close()
                w = [fds["left"][1], fds["right"][1]]
                prep = subprocess.Popen([bscall, "prepare", "--chunks", str(chunks), "--select", str(k),
                                         "--read-size", str(read_size),
                                         "--fd", str(w[0]), "--fd", str(w[1]), *map(str, reads)],
                                        pass_fds=w, stdout=subprocess.DEVNULL, stderr=subprocess.PIPE, text=True)
                for fd in w:
                    os.close(fd)
                prep_err = prep.communicate()[1]
                if prep.returncode != 0:      # report the real cause (e.g. wrong read length) first
                    for p in procs.values():
                        if p.poll() is None:
                            p.kill()
                    raise RuntimeError(f"reading the reads failed:\n{prep_err[-2000:]}")
                stats = {}
                for side in ("left", "right"):
                    if procs[side + "_gz"].wait() != 0:
                        raise RuntimeError(f"compressing bowtie output ({side}, chunk {k}) failed")
                    rc = procs[side].wait()
                    errs[side].seek(0)
                    text = errs[side].read()
                    if rc != 0:
                        raise RuntimeError(f"bowtie ({side}, chunk {k}) failed:\n{text[-2000:]}")
                    stats[side] = _parse_bowtie_log(text)
                if prep.returncode != 0:
                    raise RuntimeError(f"reading the reads failed:\n{prep_err[-2000:]}")
                return stats
            finally:
                for p in procs.values():
                    if p.poll() is None:
                        p.kill()
                for f in errs.values():
                    f.close()

        t0 = time.time()
        bt = {"left": {}, "right": {}}
        # all chunks run at once: the slower right-fragment searches and the
        # faster left ones share the cores (more processes than cores is intended)
        with ThreadPoolExecutor(max_workers=chunks) as pool:
            for stats in pool.map(job, range(chunks)):
                for side in ("left", "right"):
                    for key, v in stats[side].items():
                        bt[side][key] = bt[side].get(key, 0) + v
        timings["bowtie_s"] = time.time() - t0
        log(f"reads streamed to bowtie: {chunks} chunks x 2 fragments ({timings['bowtie_s']:.1f} s)")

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
    finally:
        if keep_temp:
            log(f"temporary files kept in {tmp}")
        else:
            shutil.rmtree(tmp, ignore_errors=True)
    return {"sites": sites, "timings": timings, "temp_bytes": tmp_bytes, "bowtie": bt}
