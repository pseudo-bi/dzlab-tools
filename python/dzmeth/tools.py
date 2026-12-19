"""Locating external programs.

* dzmeth-bscall: $DZMETH_BSCALL, else on PATH, else <repository>/build/dzmeth-bscall
  (build it with `make -C csrc`).
* bowtie / bowtie-build: $DZMETH_BOWTIE / $DZMETH_BOWTIE_BUILD (a command line,
  e.g. "apptainer exec --bind /data:/data legacy_v1.sif bowtie"), else on PATH.
"""
import os
import shutil
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]


def bscall():
    env = os.environ.get("DZMETH_BSCALL")
    if env:
        return env
    found = shutil.which("dzmeth-bscall")
    if found:
        return found
    local = REPO / "build" / "dzmeth-bscall"
    if local.exists():
        return str(local)
    raise FileNotFoundError("dzmeth-bscall not found: run `make -C csrc` or set DZMETH_BSCALL")


def _cmd(env, name):
    val = os.environ.get(env)
    if val:
        return val
    found = shutil.which(name)
    if found:
        return found
    raise FileNotFoundError(f"{name} not found: put it on PATH or set {env} (see the Installation section of README.md)")


def bowtie():
    return _cmd("DZMETH_BOWTIE", "bowtie")


def bowtie_build():
    return _cmd("DZMETH_BOWTIE_BUILD", "bowtie-build")
