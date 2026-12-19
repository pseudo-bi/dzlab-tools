"""Bisulfite reference index (bs-seq.pl: rcfas.pl + convert.pl c2t + bowtie-build).

The converted reference contains every sequence twice: the forward strand and
its reverse complement (named RC_<name>), both with C converted to T.  The
conversion reproduces the original scripts exactly, including their line-based
rule (a line is converted only if it starts with one of ACGTN, any case), so the
resulting bowtie index is the one the original pipeline used.
"""
import hashlib
import json
import os
import shlex
import subprocess

_COMP = bytes.maketrans(b"ACGTacgt", b"TGCAtgca")
_C2T = bytes.maketrans(b"Cc", b"Tt")
_CONVERTIBLE = set(b"ACGTNacgtn")


def rcfas(data: bytes) -> bytes:
    """Byte-exact emulation of rcfas.pl."""
    lines = data.splitlines(keepends=True)
    idx, dsc = [], []
    for i, line in enumerate(lines):
        if line.startswith(b">"):
            h = line.replace(b"\n", b"").replace(b"\r", b"")
            h = h.split()[0] if h.split() else h          # (split '\s', ...)[0]
            lines[i] = h + b"\n"
            idx.append(i)
            dsc.append(b">RC_" + h[1:] + b"\n")
    out = []
    for j, start in enumerate(idx):
        if j > 0:
            out.append(b"\n")
        out.append(dsc[j])
        stop = idx[j + 1] if j + 1 < len(idx) else len(lines)
        seq = b"".join(lines[start + 1:stop]).replace(b"\n", b"").replace(b"\r", b"")
        rc = seq.translate(_COMP)[::-1]
        L = len(rc)
        for k in range(0, L, 80):
            out.append(rc[k:k + 80] + (b"\n" if k + 80 <= L else b""))
    return b"".join(lines) + b"".join(out)


def c2t(data: bytes) -> bytes:
    """Byte-exact emulation of convert.pl c2t."""
    out = []
    for line in data.splitlines(keepends=True):
        if line and line[0] in _CONVERTIBLE:
            line = line.translate(_C2T)
        out.append(line)
    return b"".join(out)


def file_sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(1 << 24), b""):
            h.update(block)
    return h.hexdigest()


def index_source(prefix):
    """sha256 of the reference an index was built from (None for indexes without a record)."""
    try:
        with open(prefix + ".dzmeth.json") as fh:
            return json.load(fh).get("reference_sha256")
    except (OSError, ValueError):
        return None


def build_index(reference, out_dir, bowtie_build="bowtie-build", log=None):
    """Write <out_dir>/<basename>.c2t and its bowtie index; return the index prefix.

    The sha256 of the reference is recorded in <prefix>.dzmeth.json so that a later
    run can refuse to reuse an index built from a different file of the same name.
    """
    os.makedirs(out_dir, exist_ok=True)
    name = os.path.basename(reference)
    prefix = os.path.join(out_dir, f"{name}.c2t")
    with open(reference, "rb") as fh:
        converted = c2t(rcfas(fh.read()))
    tmp = prefix + ".tmp"
    with open(tmp, "wb") as fh:
        fh.write(converted)
    os.replace(tmp, prefix)
    cmd = shlex.split(bowtie_build) + [prefix, prefix]
    subprocess.run(cmd, check=True, stdout=log or subprocess.DEVNULL, stderr=subprocess.STDOUT)
    with open(prefix + ".dzmeth.json", "w") as fh:
        json.dump({"reference": os.path.abspath(reference), "reference_sha256": file_sha256(reference)}, fh)
    return prefix


def index_exists(prefix):
    return all(os.path.exists(f"{prefix}.{k}.ebwt") for k in (1, 2, 3, 4)) and \
        all(os.path.exists(f"{prefix}.rev.{k}.ebwt") for k in (1, 2))


def read_fasta(path):
    """{name: sequence bytes} keeping file order; name = first header token."""
    seqs, name, parts = {}, None, []
    with open(path, "rb") as fh:
        for line in fh:
            if line.startswith(b">"):
                if name is not None:
                    seqs[name] = b"".join(parts)
                toks = line[1:].split()
                name = toks[0].decode() if toks else ""
                parts = []
            else:
                parts.append(line.rstrip(b"\r\n"))
    if name is not None:
        seqs[name] = b"".join(parts)
    return seqs
