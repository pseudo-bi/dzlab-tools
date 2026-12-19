"""dzmeth command-line interface."""
import argparse
import json
import os
import platform
import shutil
import subprocess
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

from . import __version__, align, average, ends, io, loci, reference, tools, windows


# ---------------------------------------------------------------------------
# input loading
# ---------------------------------------------------------------------------

def _is_sites_table(path):
    with io.open_text(path) as fh:
        first = fh.readline()
    return first.startswith("chrom\tpos\t")


def load_records(path, context=None):
    """Records with chrom (lower-case), start, end, c, t, score_text-derived score, context.

    Native sites tables are filtered to `context` if given.  Legacy GFF files are
    taken as one context (`context`, or the feature column of single-c files).
    """
    if _is_sites_table(path):
        df = io.read_sites(path)
        if context:
            df = df[df["context"].astype(str) == context]
        df = df[(df["c"] + df["t"]) > 0]
        return pd.DataFrame({
            "chrom_name": df["chrom"].astype(str).to_numpy(),
            "chrom": df["chrom"].astype(str).str.lower().to_numpy(),
            "start": df["pos"].to_numpy(np.int64), "end": df["pos"].to_numpy(np.int64),
            "c": df["c"].to_numpy(np.int64), "t": df["t"].to_numpy(np.int64),
            "context": df["context"].astype(str).to_numpy(), "gff_score": np.nan,
        }), "sites"
    g = io.read_gff_sites(path)
    if context is None:
        feats = set(g["feature"].unique())
        context = feats.pop() if len(feats) == 1 and feats <= {"CG", "CHG", "CHH"} else "."
    return pd.DataFrame({
        "chrom_name": g["chrom"].astype(str).to_numpy(),
        "chrom": g["chrom"].astype(str).to_numpy(),
        "start": g["start"].to_numpy(np.int64), "end": g["end"].to_numpy(np.int64),
        "c": g["c"].to_numpy(np.int64), "t": g["t"].to_numpy(np.int64),
        "context": context, "gff_score": g["score"].to_numpy(float),
    }), "gff"


def site_scores(rec, kind, rounded):
    if kind == "gff":
        return rec["gff_score"].to_numpy(float)
    c = rec["c"].to_numpy(np.int64)
    t = rec["t"].to_numpy(np.int64)
    if rounded:
        return io.legacy_scores(c, t)
    return c / (c + t)


# ---------------------------------------------------------------------------
# output safety: results are never replaced silently
# ---------------------------------------------------------------------------

def _refuse_existing(paths, overwrite):
    """Exit unless none of `paths` exists (or --overwrite was given).  Nothing is deleted."""
    if overwrite:
        return
    found = [str(p) for p in paths if p and os.path.lexists(p)]
    if found:
        shown = "\n  ".join(found[:8]) + (f"\n  ... and {len(found) - 8} more" if len(found) > 8 else "")
        raise SystemExit("dzmeth: refusing to overwrite existing output:\n  " + shown +
                         "\nUse a new output location, or add --overwrite to replace these files.")


def _refuse_nonempty_dir(path, overwrite):
    if path and not overwrite and os.path.isdir(path) and any(os.scandir(path)):
        raise SystemExit(f"dzmeth: output directory {path} is not empty; use a new directory "
                         "or add --overwrite to write into it (existing files of the same name are replaced).")


def _run_outputs(out, a):
    names = ["sites.tsv", "sites.tsv.gz", "call_summary.tsv", "bowtie_summary.tsv"]
    if a.command == "run":
        names += [f"windows_w{a.window}.tsv.gz", "run.json"]
        if a.annotation:
            names += [f"loci/loci_{c}.tsv" for c in io.CONTEXTS]
            names += [f"ends/{c}_{e}.{k}.tsv" for c in io.CONTEXTS for e in (5, 3) for k in ("ends", "average")]
        if a.legacy_gff:
            names += ["legacy_gff"]
    return [out / n for n in names]


def _warn_unmatched_annotation(annotation, chroms, log=None):
    """Warn when annotation sequence names do not occur among the methylation data (names are case-insensitive)."""
    names = set()
    with io.open_text(annotation) as fh:
        for line in fh:
            if line.strip() and not line.startswith("#"):
                names.add(line.split("\t", 1)[0].lower())
    data = {str(c).lower() for c in chroms}
    msg = None
    if names and not (names & data):
        msg = (f"none of the annotation sequence names ({', '.join(sorted(names)[:5])}...) occurs in the "
               f"methylation data ({', '.join(sorted(data)[:5])}...); the gene-level and metagene results will be empty. "
               "Use the same chromosome names in the reference and the annotation.")
    elif names - data:
        msg = (f"{len(names - data)} annotation sequence name(s) are absent from the methylation data "
               f"(e.g. {sorted(names - data)[0]}); their genes are ignored.")
    if msg:
        (log or (lambda m: print(m, file=sys.stderr)))("WARNING: " + msg)


# ---------------------------------------------------------------------------
# sub-commands
# ---------------------------------------------------------------------------

def _check_index_matches(prefix, ref, log):
    """An existing index must come from this reference (its sha256 is recorded at build time)."""
    recorded = reference.index_source(prefix)
    if recorded is None:
        log(f"WARNING: {prefix} has no record of its reference; cannot check that it matches {ref}")
    elif recorded != reference.file_sha256(ref):
        raise SystemExit(f"dzmeth: the index {prefix} was built from a different file than {ref}. "
                         "Use another --index-dir (or --index), or rebuild the index in a new directory.")


def cmd_index(a):
    prefix = os.path.join(a.out_dir, f"{os.path.basename(a.reference)}.c2t")
    if reference.index_exists(prefix) and not a.overwrite:
        _check_index_matches(prefix, a.reference, print)
        print(f"index already exists and matches the reference: {prefix}", file=sys.stderr)
        print(prefix)
        return
    prefix = reference.build_index(a.reference, a.out_dir, bowtie_build=a.bowtie_build or tools.bowtie_build())
    print(prefix)


def _resolve_index(a, out_dir, log):
    if a.index:
        if not reference.index_exists(a.index):
            raise SystemExit(f"dzmeth: bowtie index {a.index} not found")
        _check_index_matches(a.index, a.reference, log)
        return a.index, 0.0
    idx_dir = Path(a.index_dir or out_dir / "index")
    prefix = idx_dir / f"{Path(a.reference).name}.c2t"
    if reference.index_exists(str(prefix)):
        _check_index_matches(str(prefix), a.reference, log)
        log(f"using existing index {prefix}")
        return str(prefix), 0.0
    t0 = time.time()
    log(f"building bowtie index in {idx_dir}")
    reference.build_index(a.reference, idx_dir, bowtie_build=a.bowtie_build or tools.bowtie_build())
    return str(prefix), time.time() - t0


def cmd_call(a):
    out = Path(a.out_dir)
    _refuse_existing(_run_outputs(out, a), a.overwrite)
    out.mkdir(parents=True, exist_ok=True)
    index, _ = _resolve_index(a, out, print)
    res = align.call_methylation(
        a.reads, a.reference, index, out, read_size=a.read_size, left_splice=a.left_splice,
        right_splice=a.right_splice, mismatches=a.mismatches, max_hits=a.max_hits,
        library_size=a.library_size, trust_dash_2=a.trust_dash_2, legacy=a.legacy,
        threads=a.threads, chunks=a.chunks, bowtie=a.bowtie, temp_dir=a.temp_dir, keep_temp=a.keep_temp)
    _compress(res["sites"], out / "sites.tsv.gz", a.threads)


def _compress(src, dst, threads=None):
    pigz = shutil.which("pigz")
    with open(dst, "wb") as fh:
        if pigz:
            subprocess.run([pigz, "-p", str(threads or os.cpu_count()), "-c", str(src)], stdout=fh, check=True)
        else:
            subprocess.run(["gzip", "-c", str(src)], stdout=fh, check=True)
    os.unlink(src)


def cmd_windows(a):
    _refuse_existing([a.out], a.overwrite)
    _refuse_nonempty_dir(a.legacy_gff_dir, a.overwrite)
    df = io.read_sites(a.sites)
    win = windows.compute_windows(df, a.width, a.step, legacy_last_window=a.legacy)
    windows.write_windows_tsv(win, a.out, include_empty=a.include_empty)
    if a.legacy_gff_dir:
        windows.write_legacy_window_gffs(win, a.legacy_gff_dir, a.base_name, a.width)


def cmd_loci(a):
    _refuse_existing([a.out], a.overwrite)
    rec, _ = load_records(a.input, a.context)
    _warn_unmatched_annotation(a.annotation, rec["chrom"].unique())
    ann = loci.read_loci(a.annotation, tag=a.tag, feature=a.feature)
    res = loci.compute_loci(rec.rename(columns={"start": "pos"}), ann)
    loci.write_loci(res, a.out, legacy_gff=a.legacy_gff, context=a.context)


def run_ends(rec, kind, annotation, end, a, legacy):
    ann = ends.read_annotation(annotation, tag=a.tag)
    reg = ends.build_regions(ann, end, a.distance, a.stop_flag, a.stop_distance, legacy_last_locus=legacy)
    score = site_scores(rec, kind, rounded=legacy)
    names, mat = ends.ends_profile({"chrom": rec["chrom"].to_numpy(object), "start": rec["start"].to_numpy(),
                                    "end": rec["end"].to_numpy(), "score": score},
                                   reg, end, a.bin_width, a.distance)
    return names, mat


def _read_ids(path):
    if not path:
        return None
    with open(path) as fh:
        return [l.strip() for l in fh if l.strip()]


def cmd_ends(a):
    _refuse_existing([a.out, a.average], a.overwrite)
    rec, kind = load_records(a.input, a.context)
    _warn_unmatched_annotation(a.annotation, rec["chrom"].unique())
    names, mat = run_ends(rec, kind, a.annotation, a.end, a, a.legacy)
    lines = ends.format_ends(names, mat, genes=_read_ids(a.genes))
    with open(a.out, "w") as fh:
        fh.writelines(lines)
    if a.average:
        rows = [(l.split("\t")[0], l.rstrip("\n").split("\t")[1:]) for l in lines]
        with open(a.average, "w") as fh:
            fh.writelines(average.average_lines(rows, mat.shape[1], a.bin_width))


def cmd_average(a):
    if a.out != "-":
        _refuse_existing([a.out], a.overwrite)
    rows = average.read_ends(a.ends)
    n = a.scores or (len(rows[0][1]) if rows else 0)
    with open(a.out, "w") if a.out != "-" else sys.stdout as fh:
        fh.writelines(average.average_lines(rows, n, a.bin_width))


def export_legacy_single_c(df, out_dir, base_name):
    """single-c/<base>-<chrom>.single-c-<CTX>.gff.merged files as bs-seq.pl writes them."""
    os.makedirs(out_dir, exist_ok=True)
    for (chrom, ctx), s in df.groupby(["chrom", "context"], sort=False, observed=True):
        s = s[(s["c"] + s["t"]) > 0]
        score = io.legacy_score_strings(s["c"], s["t"])
        name = str(chrom).lower()
        with open(os.path.join(out_dir, f"{base_name}-{name}.single-c-{ctx}.gff.merged"), "w") as fh:
            fh.writelines(f"{name}\tdzlab\twindow\t{p}\t{p}\t{sc}\t.\t.\tc={c}; n=1; t={t}\n"
                          for p, sc, c, t in zip(s["pos"].to_numpy(), score, s["c"].to_numpy(), s["t"].to_numpy()))


def cmd_export_gff(a):
    _refuse_nonempty_dir(a.out_dir, a.overwrite)
    export_legacy_single_c(io.read_sites(a.sites), a.out_dir, a.base_name)


def cmd_run(a):
    out = Path(a.out_dir)
    _refuse_existing(_run_outputs(out, a), a.overwrite)
    out.mkdir(parents=True, exist_ok=True)
    t_start = time.time()
    log_fh = open(out / "dzmeth.log", "a")

    def log(msg):
        line = f"[{time.strftime('%H:%M:%S')}] {msg}"
        print(line, flush=True)
        log_fh.write(line + "\n")
        log_fh.flush()

    log(f"dzmeth {__version__} run {'(legacy mode)' if a.legacy else ''}")
    index, t_index = _resolve_index(a, out, log)
    timings = {"index_s": t_index}
    res = align.call_methylation(
        a.reads, a.reference, index, out, read_size=a.read_size, left_splice=a.left_splice,
        right_splice=a.right_splice, mismatches=a.mismatches, max_hits=a.max_hits,
        library_size=a.library_size, trust_dash_2=a.trust_dash_2, legacy=a.legacy,
        threads=a.threads, chunks=a.chunks, bowtie=a.bowtie, temp_dir=a.temp_dir,
        keep_temp=a.keep_temp, log=log)
    timings.update(res["timings"])

    t0 = time.time()
    sites = io.read_sites(res["sites"])
    log(f"loaded {len(sites)} cytosines ({time.time() - t0:.1f} s)")

    t0 = time.time()
    win = windows.compute_windows(sites, a.window, a.window, legacy_last_window=a.legacy)
    windows.write_windows_tsv(win, out / f"windows_w{a.window}.tsv.gz")
    if a.legacy_gff:
        windows.write_legacy_window_gffs(win, out / "legacy_gff" / "windows", a.base_name, a.window)
        export_legacy_single_c(sites, out / "legacy_gff" / "single-c", a.base_name)
    timings["windows_s"] = time.time() - t0
    log(f"windows ({timings['windows_s']:.1f} s)")

    if a.annotation:
        t0 = time.time()
        _warn_unmatched_annotation(a.annotation, sites["chrom"].astype(str).unique(), log)
        ann_loci = loci.read_loci(a.annotation, tag=a.tag)
        (out / "loci").mkdir(exist_ok=True)
        (out / "ends").mkdir(exist_ok=True)
        for ctx in io.CONTEXTS:
            s = sites[sites["context"].astype(str) == ctx]
            rec = pd.DataFrame({"chrom": s["chrom"].astype(str).str.lower().to_numpy(),
                                "pos": s["pos"].to_numpy(), "c": s["c"].to_numpy(), "t": s["t"].to_numpy()})
            loci.write_loci(loci.compute_loci(rec, ann_loci), out / "loci" / f"loci_{ctx}.tsv", context=ctx)
            recs = pd.DataFrame({"chrom": rec["chrom"], "start": rec["pos"], "end": rec["pos"],
                                 "c": rec["c"], "t": rec["t"], "gff_score": np.nan})
            for e in (5, 3):
                names, mat = run_ends(recs, "sites", a.annotation, e, a, a.legacy)
                lines = ends.format_ends(names, mat)
                with open(out / "ends" / f"{ctx}_{e}.ends.tsv", "w") as fh:
                    fh.writelines(lines)
                rows = [(l.split("\t")[0], l.rstrip("\n").split("\t")[1:]) for l in lines]
                with open(out / "ends" / f"{ctx}_{e}.average.tsv", "w") as fh:
                    fh.writelines(average.average_lines(rows, mat.shape[1], a.bin_width))
        timings["annotation_s"] = time.time() - t0
        log(f"loci and gene-end profiles ({timings['annotation_s']:.1f} s)")

    t0 = time.time()
    _compress(res["sites"], out / "sites.tsv.gz", a.threads)
    timings["compress_s"] = time.time() - t0
    timings["total_s"] = time.time() - t_start
    info = {
        "dzmeth": __version__, "python": platform.python_version(), "numpy": np.__version__,
        "pandas": pd.__version__, "command": sys.argv, "parameters": {k: v for k, v in vars(a).items()
                                                                       if k != "func"},
        "index": index, "timings": timings, "temp_bytes": res["temp_bytes"],
    }
    with open(out / "run.json", "w") as fh:
        json.dump(info, fh, indent=2, default=str)
    log(f"done in {timings['total_s']:.1f} s")


# ---------------------------------------------------------------------------

def _add_align_args(p):
    p.add_argument("--reads", nargs="+", required=True, help="single-end FASTQ file(s), optionally gzipped")
    p.add_argument("--reference", required=True, help="reference FASTA (unconverted)")
    p.add_argument("--index", help="existing bowtie index prefix of the converted reference")
    p.add_argument("--index-dir", help="where to build/find the index (default <out-dir>/index)")
    p.add_argument("--out-dir", required=True)
    p.add_argument("--read-size", type=int, default=76)
    p.add_argument("--left-splice", type=int, nargs=2, default=[1, 45], metavar=("START", "END"))
    p.add_argument("--right-splice", type=int, nargs=2, default=[46, 76], metavar=("START", "END"))
    p.add_argument("--mismatches", type=int, default=2)
    p.add_argument("--max-hits", type=int, default=10)
    p.add_argument("--library-size", type=int, default=0,
                   help="allowed distance tolerance between the two fragments (bs-seq.pl --library-size)")
    p.add_argument("--trust-dash-2", action="store_true", help="keep right fragments whose left fragment is unaligned")
    p.add_argument("--legacy", action="store_true",
                   help="reproduce historical outputs including the corrected errors (see docs)")
    p.add_argument("--threads", type=int, default=os.cpu_count())
    p.add_argument("--chunks", type=int, help="number of read chunks aligned at the same time (default: --threads); each runs two bowtie processes")
    p.add_argument("--bowtie", help="bowtie command line (default $DZMETH_BOWTIE or bowtie on PATH)")
    p.add_argument("--bowtie-build", help="bowtie-build command line")
    p.add_argument("--temp-dir", help="directory for temporary files (default: the output directory); dzmeth works in a "
                   "private dzmeth-tmp-* subdirectory and removes only that")
    p.add_argument("--keep-temp", action="store_true", help="do not remove the temporary files (their location is logged)")
    p.add_argument("--overwrite", action="store_true",
                   help="replace existing result files of the same name (by default dzmeth refuses)")


def _add_ends_args(p):
    p.add_argument("--bin-width", type=int, default=100)
    p.add_argument("--distance", type=int, default=5000)
    p.add_argument("--stop-flag", type=int, default=6, choices=[0, 2, 6])
    p.add_argument("--stop-distance", type=int, default=1500)
    p.add_argument("--tag", default="ID", help="annotation attribute holding the locus identifier")


def main(argv=None):
    ap = argparse.ArgumentParser(prog="dzmeth", description="Fast bisulfite-sequencing methylation analysis "
                                 "(successor of the DZLab Tools bs-seq workflow).")
    ap.add_argument("--version", action="version", version=f"dzmeth {__version__}")
    sub = ap.add_subparsers(dest="command", required=True)

    p = sub.add_parser("index", help="build the bisulfite bowtie index of a reference")
    p.add_argument("reference")
    p.add_argument("--out-dir", required=True)
    p.add_argument("--bowtie-build")
    p.add_argument("--overwrite", action="store_true", help="rebuild an index that already exists")
    p.set_defaults(func=cmd_index)

    p = sub.add_parser("call", help="align reads and count methylation per cytosine -> sites.tsv.gz")
    _add_align_args(p)
    p.set_defaults(func=cmd_call)

    p = sub.add_parser("windows", help="methylation in fixed windows")
    p.add_argument("sites")
    p.add_argument("--width", type=int, default=50)
    p.add_argument("--step", type=int)
    p.add_argument("--out", required=True)
    p.add_argument("--include-empty", action="store_true")
    p.add_argument("--legacy", action="store_true", help="drop a final 1-bp window as window_gff.pl did")
    p.add_argument("--legacy-gff-dir", help="also write bs-seq.pl-style window GFF files here")
    p.add_argument("--base-name", default="out")
    p.add_argument("--overwrite", action="store_true", help="replace existing output files")
    p.set_defaults(func=cmd_windows)

    p = sub.add_parser("loci", help="methylation summed over annotated loci (e.g. genes)")
    p.add_argument("input", help="sites table or single-cytosine GFF")
    p.add_argument("--annotation", required=True)
    p.add_argument("--context", choices=io.CONTEXTS)
    p.add_argument("--tag", default="ID")
    p.add_argument("--feature", help="only annotation records of this feature type")
    p.add_argument("--out", required=True)
    p.add_argument("--legacy-gff", action="store_true", help="window_gff.pl --gff output format")
    p.add_argument("--overwrite", action="store_true", help="replace existing output files")
    p.set_defaults(func=cmd_loci)

    p = sub.add_parser("ends", help="gene-end methylation profiles (ends_analysis.pl)")
    p.add_argument("input", help="sites table or single-cytosine GFF")
    p.add_argument("--annotation", required=True)
    p.add_argument("--context", choices=io.CONTEXTS)
    p.add_argument("--end", type=int, choices=[5, 3], required=True)
    _add_ends_args(p)
    p.add_argument("--genes", help="report only these locus identifiers (one per line); neighbour "
                   "limits still use the whole annotation")
    p.add_argument("--legacy", action="store_true",
                   help="drop the last locus of every sequence and use legacy-rounded site scores")
    p.add_argument("--out", required=True)
    p.add_argument("--average", help="also write the per-bin average table here")
    p.add_argument("--overwrite", action="store_true", help="replace existing output files")
    p.set_defaults(func=cmd_ends)

    p = sub.add_parser("average", help="average a gene-end matrix per bin (average_ends_new.pl)")
    p.add_argument("ends")
    p.add_argument("--bin-width", type=int, default=100)
    p.add_argument("--scores", type=int, help="number of bins (default: from the file)")
    p.add_argument("--out", default="-")
    p.add_argument("--overwrite", action="store_true", help="replace existing output files")
    p.set_defaults(func=cmd_average)

    p = sub.add_parser("export-gff", help="write bs-seq.pl-style merged single-c GFF files")
    p.add_argument("sites")
    p.add_argument("--out-dir", required=True)
    p.add_argument("--base-name", default="out")
    p.add_argument("--overwrite", action="store_true", help="replace existing output files")
    p.set_defaults(func=cmd_export_gff)

    p = sub.add_parser("run", help="complete workflow: FASTQ -> sites, windows, loci, gene-end profiles")
    _add_align_args(p)
    p.add_argument("--annotation", help="GFF annotation for locus and gene-end analyses")
    p.add_argument("--window", type=int, default=50)
    _add_ends_args(p)
    p.add_argument("--legacy-gff", action="store_true", help="also write bs-seq.pl-style GFF outputs")
    p.add_argument("--base-name", default="out")
    p.set_defaults(func=cmd_run)

    a = ap.parse_args(argv)
    try:
        a.func(a)
    except (FileNotFoundError, ValueError, RuntimeError, subprocess.CalledProcessError) as exc:
        print(f"dzmeth: error: {exc}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
