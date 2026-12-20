"""Helpers for dzmeth tests: environment for bowtie, random bisulfite data sets."""
import gzip
import os
import random
import shutil
import subprocess
import sys
from pathlib import Path

from conftest import LEGACY_SIF, PROJECT, REPO, have_apptainer

COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def revcomp(s):
    return s.translate(COMP)[::-1]


def bowtie_env():
    """Environment in which dzmeth finds bowtie 1 and dzmeth-bscall.

    DZMETH_BOWTIE and DZMETH_BOWTIE_BUILD take precedence, then bowtie on the PATH,
    then the bowtie in the legacy image.  Without any of them the test fails.
    """
    env = dict(os.environ)
    if "DZMETH_BOWTIE" not in env and shutil.which("bowtie") is None:
        if not have_apptainer():
            raise AssertionError("bowtie 1 not found: install it, or set DZMETH_BOWTIE and DZMETH_BOWTIE_BUILD")
        binds = " ".join(f"--bind {b}:{b}" for b in (PROJECT, REPO, "/tmp") if Path(b).exists())
        env["DZMETH_BOWTIE"] = f"apptainer exec {binds} {LEGACY_SIF} bowtie"
        env["DZMETH_BOWTIE_BUILD"] = f"apptainer exec {binds} {LEGACY_SIF} bowtie-build"
    return env


def ensure_bscall():
    subprocess.run(["make", "-s", "-C", str(REPO / "csrc")], check=True)
    return REPO / "build" / "dzmeth-bscall"


def dzmeth(*args, check=True):
    ensure_bscall()
    cmd = [sys.executable, "-m", "dzmeth.cli", *map(str, args)]
    env = bowtie_env()
    env["PYTHONPATH"] = str(REPO / "python") + os.pathsep + env.get("PYTHONPATH", "")
    res = subprocess.run(cmd, env=env, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
    if check and res.returncode != 0:
        raise AssertionError(f"dzmeth {' '.join(map(str, args))} failed:\n{res.stdout}\n{res.stderr}")
    return res


def read_sites_tsv(path):
    """{(chrom, pos, strand, context): [c, t]} from a sites table."""
    out = {}
    op = gzip.open if str(path).endswith(".gz") else open
    with op(path, "rt") as fh:
        header = fh.readline().split()
        assert header == ["chrom", "pos", "strand", "context", "c", "t"]
        for line in fh:
            ch, pos, st, ctx, c, t = line.split()
            out[(ch, int(pos), st, ctx)] = [int(c), int(t)]
    return out


def make_bisulfite_dataset(root, seed=1, nreads=600, read_len=76):
    """A random genome with repeats and bisulfite reads from both strands.

    Returns paths (reference, fastq).  Repeats: a 300-bp segment of chr1 occurs
    again in chr2, and a 120-bp segment of chr2 twice within chr2, so that read
    fragments have unique, repeated and unresolvable placements.  Some lines of
    the reference start with IUPAC codes (exercises the c2t line rule) and the
    reference contains Ns.
    """
    rng = random.Random(seed)
    root = Path(root)
    root.mkdir(parents=True, exist_ok=True)

    def rand(n):
        return "".join(rng.choice("ACGT") for _ in range(n))

    chr1 = rand(2500)
    seg = chr1[800:1100]
    rep = rand(120)
    chr2 = rand(300) + seg + rand(400) + rep + rand(250) + rep + rand(300) + "N" * 20 + rand(200)
    chr1 = chr1[:2000] + "W" + chr1[2001:]
    seqs = {"chr1": chr1, "chr2": chr2}
    with open(root / "reference.fa", "w") as fh:
        for name, s in seqs.items():
            fh.write(f">{name} test sequence\n")
            lines = [s[i:i + 60] for i in range(0, len(s), 60)]
            lines[5] = "Y" + lines[5][1:]                        # a line starting with IUPAC
            fh.write("\n".join(lines) + "\n")
    # re-read the sequences as written (with the IUPAC substitutions)
    from dzmeth.reference import read_fasta
    seqs = {k: v.decode() for k, v in read_fasta(root / "reference.fa").items()}

    reads = []
    for i in range(nreads):
        kind = rng.random()
        if kind < 0.05:
            seq = rand(read_len)                                  # unalignable
        else:
            name = rng.choice(list(seqs))
            s = seqs[name]
            if kind < 0.25:                                       # from a repeat
                start = (len(chr1[:800]) + rng.randrange(0, 300 - read_len)) if name == "chr1" else \
                    rng.choice([300 + 300 + 400, 300 + 300 + 400 + 120 + 250]) + rng.randrange(0, 120 - read_len)
            else:
                start = rng.randrange(0, len(s) - read_len)
            frag = s[start:start + read_len]
            if rng.random() < 0.5:
                frag = revcomp(frag)
            meth = rng.random()
            frag = "".join(("C" if rng.random() < meth else "T") if b == "C" else b for b in frag)
            frag = "".join(b if b in "ACGT" else rng.choice("ACGT") for b in frag)
            frag = list(frag)
            for _ in range(rng.choice([0, 0, 0, 1, 2, 3])):     # sequencing errors
                p = rng.randrange(read_len)
                frag[p] = rng.choice("ACGT")
            seq = "".join(frag)
        reads.append(f"@r{i:05d}/1\n{seq}\n+\n{'I' * read_len}\n")
    with open(root / "reads.fastq", "w") as fh:
        fh.writelines(reads)
    return root / "reference.fa", root / "reads.fastq"
