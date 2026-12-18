"""dzlab-tidy: report and (on explicit request) remove intermediate files left by
the original DZLab Tools bisulfite pipeline (bs-seq.pl).

Supported workflow
------------------
One bs-seq.pl output directory (``--out-directory``), containing::

    <R>.fa  <R>.c2t  [<R>.g2a]                 converted reads        (intermediate)
    <R>_<a>-<b>.eland3                          raw bowtie output      (intermediate)
    <R>_<a>-<b>.eland3.post                     parsed bowtie output   (intermediate)
    <B>.gff                                     whole-genome alignment (kept unless --include-alignment-gff)
    <B>-<seq>.gff                               per-sequence alignment (intermediate; split of <B>.gff)
    <B>.log  <B>.gff-all-alignment.table        alignment statistics   (kept)
    single-c/<B>-<seq>.single-c.gff  (+ .freq)  per-cytosine calls     (kept)
    single-c/<B>-<seq>.single-c-<CTX>.gff       context split          (intermediate; split of the above)
    single-c/<B>-<seq>.single-c-<CTX>.gff.merged  merged per-site calls (kept)
    windows/<B>-<seq>.w<N>-<CTX>.gff            windowed methylation   (kept)

<R> is the reads file name and <B> the --base-name.  Everything else (e.g. a
metagene/ directory, input FASTQ files, notes) is reported as unknown and kept.

Safety
------
* Dry run by default; nothing is deleted without ``--delete``.
* Deletion is refused unless the analysis is recognised unambiguously and is
  complete (all final outputs present), and no file is younger than
  ``--min-age`` minutes (the pipeline may still be running).
* Symbolic links are never followed and never deleted; a candidate whose real
  path is not inside the analysis directory is refused.
* Deleted files are recorded in TIDY_LOG.tsv inside the analysis directory.
  Running the tool again is safe: already removed files are simply absent.
"""
import argparse
import os
import re
import sys
import time
from dataclasses import dataclass, field

KEEP, DELETE, UNKNOWN = "keep", "delete", "unknown"
TIDY_LOG = "TIDY_LOG.tsv"

# (category, description) for removable files
CAT_READS = ("converted-reads", "FASTA/bisulfite-converted copies of the input reads")
CAT_BOWTIE = ("bowtie-output", "raw and parsed bowtie alignments (.eland3, .eland3.post)")
CAT_SPLIT = ("split-alignments", "per-sequence copies of the whole-genome alignment GFF")
CAT_CTX = ("context-split", "unmerged per-context copies of single-c files")
CAT_ALIGN = ("alignment-gff", "whole-genome alignment GFF (only with --include-alignment-gff)")


class TidyError(Exception):
    """The directory cannot be tidied safely."""


@dataclass
class Entry:
    rel: str
    size: int
    action: str
    category: str = ""
    note: str = ""


@dataclass
class Plan:
    root: str
    base: str = ""
    reads: list = field(default_factory=list)
    sequences: list = field(default_factory=list)
    contexts: list = field(default_factory=list)
    entries: list = field(default_factory=list)
    problems: list = field(default_factory=list)     # reasons the analysis is incomplete

    def deletable(self):
        return [e for e in self.entries if e.action == DELETE]


def _walk(root):
    """Yield (relative path, lstat) of every non-directory entry, without following links."""
    for dirpath, dirnames, filenames in os.walk(root, followlinks=False):
        # do not descend into symlinked directories (os.walk lists them in dirnames)
        for d in list(dirnames):
            if os.path.islink(os.path.join(dirpath, d)):
                dirnames.remove(d)
                filenames.append(d)
        for name in filenames:
            path = os.path.join(dirpath, name)
            yield os.path.relpath(path, root), os.lstat(path)


def _find_base(files, base):
    """Determine the bs-seq base name from <B>.gff + <B>.log pairs."""
    top = {f for f in files if "/" not in f}
    if base:
        if f"{base}.log" not in top:
            raise TidyError(f"no {base}.log in directory: not a completed bs-seq.pl output for base '{base}'")
        return base
    candidates = sorted(f[:-4] for f in top if f.endswith(".log") and
                        (f"{f[:-4]}.gff" in top or any(x.startswith(f"single-c/{f[:-4]}-") for x in files)))
    if not candidates:
        raise TidyError("not recognised as a bs-seq.pl output directory (no <base>.log with matching outputs)")
    if len(candidates) > 1:
        raise TidyError(f"ambiguous base name {candidates}; use --base-name")
    return candidates[0]


def _reads_names(root, files, base):
    """Reads file names <R>, from .eland3 files present and from the statistics log."""
    names = set()
    pat = re.compile(r"^(.+)_\d+-\d+\.eland3(\.post)?$")
    for f in files:
        if "/" not in f:
            m = pat.match(f)
            if m:
                names.add(m.group(1))
    try:
        with open(os.path.join(root, f"{base}.log"), errors="replace") as fh:
            for line in fh:
                m = pat.match(os.path.basename(line.strip()))
                if m:
                    names.add(m.group(1))
    except OSError:
        pass
    return sorted(names)


def make_plan(root, base=None, include_alignment_gff=False):
    if not os.path.isdir(root) or os.path.islink(root):
        raise TidyError(f"{root} is not a directory (symbolic links are not accepted)")
    root = os.path.realpath(root)
    stats = dict(_walk(root))
    files = set(stats)
    plan = Plan(root=root)
    plan.base = B = _find_base(files, base)
    plan.reads = _reads_names(root, files, B)

    esc = re.escape(B)
    single = re.compile(rf"^single-c/{esc}-(.+)\.single-c\.gff$")
    ctxfile = re.compile(rf"^single-c/{esc}-(.+)\.single-c-([A-Za-z.]+)\.gff$")
    merged = re.compile(rf"^single-c/{esc}-(.+)\.single-c-([A-Za-z.]+)\.gff\.merged$")
    windows = re.compile(rf"^windows/{esc}-(.+)\.w(\d+)-([A-Za-z.]+)\.gff$")

    seqs = sorted({single.match(f).group(1) for f in files if single.match(f)})
    ctxs = sorted({m.group(2) for f in files for m in [ctxfile.match(f) or merged.match(f)] if m})
    plan.sequences, plan.contexts = seqs, ctxs

    # ---- completeness of the final outputs ------------------------------------
    def present(rel, nonempty=True):
        if rel not in stats:
            plan.problems.append(f"missing {rel}")
        elif nonempty and stats[rel].st_size == 0:
            plan.problems.append(f"empty {rel}")

    present(f"{B}.log")
    if not seqs:
        plan.problems.append("no single-c/<base>-<sequence>.single-c.gff files")
    if not ctxs:
        plan.problems.append("no per-context single-c files")
    wwidths = sorted({m.group(2) for f in files for m in [windows.match(f)] if m})
    if not wwidths:
        plan.problems.append("no windows/ outputs")
    for s in seqs:
        present(f"single-c/{B}-{s}.single-c.gff")
        present(f"single-c/{B}-{s}.single-c.gff.freq")
        for c in ctxs:
            present(f"single-c/{B}-{s}.single-c-{c}.gff.merged", nonempty=False)
            for w in wwidths:
                present(f"windows/{B}-{s}.w{w}-{c}.gff", nonempty=False)

    # ---- classify every entry ------------------------------------------------
    removable = {}
    for r in plan.reads:
        for ext in (".fa", ".c2t", ".g2a"):
            removable[f"{r}{ext}"] = CAT_READS
    for f in files:
        if "/" not in f and re.match(r"^(.+)_\d+-\d+\.eland3(\.post)?$", f) and \
                re.match(r"^(.+)_\d+-\d+", f).group(1) in plan.reads:
            removable[f] = CAT_BOWTIE
    for s in seqs:
        removable[f"{B}-{s}.gff"] = CAT_SPLIT
        for c in ctxs:
            removable[f"single-c/{B}-{s}.single-c-{c}.gff"] = CAT_CTX
    if include_alignment_gff:
        removable[f"{B}.gff"] = CAT_ALIGN

    known_keep = {f"{B}.gff", f"{B}.log", f"{B}.gff-all-alignment.table", TIDY_LOG}
    for rel in sorted(files):
        st = stats[rel]
        path = os.path.join(root, rel)
        if os.path.islink(path):
            plan.entries.append(Entry(rel, st.st_size, KEEP, note="symbolic link (never followed or removed)"))
            continue
        if rel in removable:
            cat = removable[rel]
            real = os.path.realpath(path)
            if os.path.commonpath([real, root]) != root:
                plan.entries.append(Entry(rel, st.st_size, KEEP, cat[0], "resolves outside the analysis directory"))
            elif not os.path.isfile(path):
                plan.entries.append(Entry(rel, st.st_size, KEEP, cat[0], "not a regular file"))
            else:
                plan.entries.append(Entry(rel, st.st_size, DELETE, cat[0]))
            continue
        if (rel in known_keep or single.match(rel) or merged.match(rel) or windows.match(rel)
                or re.match(rf"^single-c/{esc}-.+\.single-c\.gff\.freq$", rel)):
            plan.entries.append(Entry(rel, st.st_size, KEEP, "final"))
        else:
            plan.entries.append(Entry(rel, st.st_size, UNKNOWN, note="not produced by bs-seq.pl; kept"))
    return plan


def _young(plan, min_age_minutes):
    limit = time.time() - 60 * min_age_minutes
    young = []
    for e in plan.entries:
        p = os.path.join(plan.root, e.rel)
        if e.rel == TIDY_LOG or os.path.islink(p):   # our own record; links are never touched
            continue
        try:
            if os.lstat(p).st_mtime > limit:
                young.append(e.rel)
        except FileNotFoundError:
            pass
    return young


def human(n):
    for unit in ("B", "KiB", "MiB", "GiB", "TiB"):
        if n < 1024 or unit == "TiB":
            return f"{n:.1f} {unit}" if unit != "B" else f"{n} B"
        n /= 1024


def report(plan, out=None):
    out = out or sys.stdout
    p = lambda *a: print(*a, file=out)
    p(f"analysis directory : {plan.root}")
    p(f"workflow           : bs-seq.pl, base name '{plan.base}'")
    p(f"reads              : {', '.join(plan.reads) or '(not identified)'}")
    p(f"sequences          : {', '.join(plan.sequences)}")
    p(f"contexts           : {', '.join(plan.contexts)}")
    p(f"status             : {'COMPLETE' if not plan.problems else 'INCOMPLETE'}")
    for prob in plan.problems[:20]:
        p(f"  - {prob}")
    if len(plan.problems) > 20:
        p(f"  ... {len(plan.problems) - 20} more")
    by = {}
    for e in plan.entries:
        key = (e.action, e.category)
        n, s = by.get(key, (0, 0))
        by[key] = (n + 1, s + e.size)
    p("")
    p(f"{'action':8} {'category':18} {'files':>6} {'size':>12}")
    for (action, cat), (n, s) in sorted(by.items()):
        p(f"{action:8} {cat or '-':18} {n:6d} {human(s):>12}")
    for e in plan.entries:
        if e.action == DELETE:
            p(f"  delete  {human(e.size):>10}  {e.rel}")
    for e in plan.entries:
        if e.action != DELETE and e.note:
            p(f"  {e.action:7} {human(e.size):>10}  {e.rel}  ({e.note})")
    total = sum(e.size for e in plan.deletable())
    p("")
    p(f"recoverable space  : {human(total)} in {len(plan.deletable())} files")


def execute(plan, out=None):
    """Delete the planned files, re-checking each one immediately before removal."""
    out = out or sys.stdout
    removed = 0
    log_path = os.path.join(plan.root, TIDY_LOG)
    new_log = not os.path.exists(log_path)
    with open(log_path, "a") as log:
        if new_log:
            log.write("time\tfile\tbytes\tcategory\n")
        for e in plan.deletable():
            path = os.path.join(plan.root, e.rel)
            if os.path.islink(path) or not os.path.isfile(path):
                print(f"skipped (changed since planning): {e.rel}", file=out)
                continue
            if os.path.commonpath([os.path.realpath(path), plan.root]) != plan.root:
                print(f"skipped (outside analysis directory): {e.rel}", file=out)
                continue
            os.unlink(path)
            removed += e.size
            log.write(f"{time.strftime('%Y-%m-%dT%H:%M:%S')}\t{e.rel}\t{e.size}\t{e.category}\n")
    print(f"removed {human(removed)}; record appended to {log_path}", file=out)
    return removed


def main(argv=None):
    ap = argparse.ArgumentParser(
        prog="dzlab-tidy",
        description="Report, and on explicit request remove, intermediate files of a completed "
                    "bs-seq.pl analysis directory. Dry run unless --delete is given.")
    ap.add_argument("directory", help="bs-seq.pl output directory (--out-directory)")
    ap.add_argument("--base-name", help="bs-seq.pl --base-name, if it cannot be inferred")
    ap.add_argument("--include-alignment-gff", action="store_true",
                    help="also remove the whole-genome alignment GFF <base>.gff")
    ap.add_argument("--min-age", type=float, default=60.0, metavar="MINUTES",
                    help="refuse deletion if any file was modified more recently (default 60)")
    ap.add_argument("--delete", action="store_true", help="actually delete the listed files")
    ap.add_argument("--yes", action="store_true", help="do not ask for interactive confirmation")
    args = ap.parse_args(argv)

    try:
        plan = make_plan(args.directory, args.base_name, args.include_alignment_gff)
    except TidyError as exc:
        print(f"dzlab-tidy: refusing: {exc}", file=sys.stderr)
        return 2
    report(plan)
    if not args.delete:
        print("\ndry run: nothing deleted (use --delete to remove the files listed above)")
        return 0
    if plan.problems:
        print("dzlab-tidy: refusing to delete: the analysis is incomplete or failed", file=sys.stderr)
        return 3
    young = _young(plan, args.min_age)
    if young:
        print(f"dzlab-tidy: refusing to delete: {len(young)} file(s) modified within the last "
              f"{args.min_age:g} minutes (e.g. {young[0]}); is the pipeline still running?", file=sys.stderr)
        return 3
    if not plan.deletable():
        print("nothing to delete")
        return 0
    if not args.yes:
        if not sys.stdin.isatty():
            print("dzlab-tidy: refusing to delete without confirmation (use --yes)", file=sys.stderr)
            return 3
        answer = input(f"delete {len(plan.deletable())} files ({human(sum(e.size for e in plan.deletable()))})? "
                       "type 'yes' to confirm: ")
        if answer.strip() != "yes":
            print("aborted; nothing deleted")
            return 1
    execute(plan)
    return 0


if __name__ == "__main__":
    sys.exit(main())
