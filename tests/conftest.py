"""Shared pytest fixtures.

Locations of the (read-only) validation assets are taken from the environment
variable DZLAB_PROJECT_ROOT (default: the directory that contains this
repository, laid out as <root>/repo, <root>/data, <root>/environments and
<root>/results).  Tests that
need assets which are not present are skipped, never failed silently.
"""
import os
import shutil
import subprocess
import tarfile
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[1]
PROJECT = Path(os.environ.get("DZLAB_PROJECT_ROOT", REPO.parent))
LEGACY_SIF = PROJECT / "environments" / "legacy_v1.sif"
UPSTREAM_REF = "upstream-8ea06f1"   # tag on 8ea06f1e46426708ee3ca29f5e786a3fcec0aca0

SYNTH_DATA = PROJECT / "data" / "synthetic_v1"
SYNTH_LEGACY = PROJECT / "results" / "legacy" / "synthetic_v1"
PILOT_LEGACY = PROJECT / "results" / "legacy" / "Zemach2013_WT_roots_pilot100k"
FULL_LEGACY = PROJECT / "results" / "legacy" / "Zemach2013_WT_roots_full"
TAIR8 = PROJECT / "data" / "reference" / "TAIR8"


def have_apptainer():
    return shutil.which("apptainer") is not None and LEGACY_SIF.exists()


def run_legacy(script_dir, args, cwd, stdout=None, check=True):
    """Run a Perl script from `script_dir` inside the legacy Apptainer image."""
    script_dir = Path(script_dir).resolve()
    cwd = Path(cwd).resolve()
    binds = {str(PROJECT), str(script_dir), str(cwd)}
    cmd = ["apptainer", "exec", "--cleanenv"]
    for b in sorted(binds):
        cmd += ["--bind", f"{b}:{b}"]
    cmd += ["--pwd", str(cwd), str(LEGACY_SIF), "env",
            f"PATH={script_dir}:/usr/local/bin:/usr/bin:/bin",
            "perl", "-S"] + [str(a) for a in args]
    res = subprocess.run(cmd, cwd=cwd, stdout=stdout or subprocess.PIPE,
                         stderr=subprocess.PIPE, text=True)
    if check and res.returncode != 0:
        raise AssertionError(f"legacy command failed: {' '.join(map(str, args))}\n{res.stderr[-4000:]}")
    return res


def export_tree(ref, dest):
    """Export the repository at git `ref` (a commit or tag) into `dest`."""
    dest.mkdir(parents=True, exist_ok=True)
    archive = dest.parent / f"{dest.name}.tar"
    subprocess.run(["git", "-C", str(REPO), "archive", "--format=tar", "-o", str(archive), ref], check=True)
    with tarfile.open(archive) as tf:
        tf.extractall(dest, filter="data")
    archive.unlink()
    return dest


@pytest.fixture(scope="session")
def upstream_tree(tmp_path_factory):
    """The original upstream scripts (immutable historical reference)."""
    if not have_apptainer():
        pytest.skip("legacy Apptainer image not available")
    return export_tree(UPSTREAM_REF, tmp_path_factory.mktemp("upstream") / "tree")


@pytest.fixture(scope="session")
def working_tree():
    """The original Perl tools as patched on this branch (the working tree)."""
    if not have_apptainer():
        pytest.skip("legacy Apptainer image not available")
    return REPO / "legacy"


def need(path):
    if not Path(path).exists():
        pytest.skip(f"validation asset missing: {path}")
    return Path(path)
