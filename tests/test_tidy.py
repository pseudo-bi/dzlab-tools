"""Safety tests for dzlab-tidy, on disposable directories only."""
import hashlib
import io
import os
import shutil
from pathlib import Path

import pytest

from dzlab_tidy import cli

B, R = "WT", "reads.fastq"
SEQS, CTXS = ("chr1", "chr2"), ("CG", "CHG", "CHH")

INTERMEDIATE = (
    [f"{R}.fa", f"{R}.c2t", f"{R}_1-45.eland3", f"{R}_46-76.eland3",
     f"{R}_1-45.eland3.post", f"{R}_46-76.eland3.post"]
    + [f"{B}-{s}.gff" for s in SEQS]
    + [f"single-c/{B}-{s}.single-c-{c}.gff" for s in SEQS for c in CTXS]
)
FINAL = (
    [f"{B}.gff", f"{B}.log", f"{B}.gff-all-alignment.table"]
    + [f"single-c/{B}-{s}.single-c.gff" for s in SEQS]
    + [f"single-c/{B}-{s}.single-c.gff.freq" for s in SEQS]
    + [f"single-c/{B}-{s}.single-c-{c}.gff.merged" for s in SEQS for c in CTXS]
    + [f"windows/{B}-{s}.w50-{c}.gff" for s in SEQS for c in CTXS]
)
OTHER = ["metagene/CG_5.ends.tsv", "notes.txt", R]   # unknown files, including an input FASTQ


def make_analysis(root):
    root.mkdir(parents=True, exist_ok=True)
    for rel in INTERMEDIATE + FINAL + OTHER:
        p = root / rel
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_text(f"content of {rel}\n" * 3)
    (root / f"{B}.log").write_text(f"=====\n/some/where/{R}_1-45.eland3.post\nNo. total reads:\t8\n")
    age(root)
    return root


def age(root, seconds=7200):
    old = os.path.getmtime(root) - seconds
    for dirpath, _, files in os.walk(root):
        for f in files:
            p = os.path.join(dirpath, f)
            if not os.path.islink(p):
                os.utime(p, (old, old))


def snapshot(root):
    out = {}
    for dirpath, _, files in os.walk(root):
        for f in files:
            p = Path(dirpath) / f
            if not p.is_symlink():
                out[str(p.relative_to(root))] = hashlib.sha256(p.read_bytes()).hexdigest()
    return out


def run(*argv):
    out = io.StringIO()
    import contextlib
    with contextlib.redirect_stdout(out), contextlib.redirect_stderr(out):
        code = cli.main([str(a) for a in argv])
    return code, out.getvalue()


def test_dry_run_is_default_and_deletes_nothing(tmp_path):
    root = make_analysis(tmp_path / "a")
    before = snapshot(root)
    code, out = run(root)
    assert code == 0
    assert "dry run" in out and "COMPLETE" in out
    assert snapshot(root) == before
    plan = cli.make_plan(str(root))
    assert sorted(e.rel for e in plan.deletable()) == sorted(INTERMEDIATE)


def test_delete_removes_only_intermediates(tmp_path):
    root = make_analysis(tmp_path / "a")
    before = snapshot(root)
    code, out = run(root, "--delete", "--yes")
    assert code == 0, out
    after = snapshot(root)
    assert set(after) == (set(before) - set(INTERMEDIATE)) | {cli.TIDY_LOG}
    for rel in FINAL + OTHER:                       # finals, inputs, unknown files intact
        assert after[rel] == before[rel]
    log = (root / cli.TIDY_LOG).read_text().splitlines()
    assert len(log) == 1 + len(INTERMEDIATE)


def test_repeated_execution_is_safe(tmp_path):
    root = make_analysis(tmp_path / "a")
    assert run(root, "--delete", "--yes")[0] == 0
    first = snapshot(root)
    code, out = run(root, "--delete", "--yes")
    assert code == 0 and "nothing to delete" in out
    assert snapshot(root) == first


def test_alignment_gff_only_on_request(tmp_path):
    root = make_analysis(tmp_path / "a")
    plan = cli.make_plan(str(root), include_alignment_gff=True)
    assert f"{B}.gff" in {e.rel for e in plan.deletable()}
    assert f"{B}.gff" not in {e.rel for e in cli.make_plan(str(root)).deletable()}


@pytest.mark.parametrize("damage", ["missing-window", "empty-single-c", "missing-log-only-gff", "missing-freq"])
def test_incomplete_analysis_is_refused(tmp_path, damage):
    root = make_analysis(tmp_path / "a")
    if damage == "missing-window":
        (root / f"windows/{B}-chr2.w50-CHH.gff").unlink()
    elif damage == "empty-single-c":
        (root / f"single-c/{B}-chr1.single-c.gff").write_text("")
        age(root)
    elif damage == "missing-log-only-gff":
        (root / f"{B}.log").write_text("")
        age(root)
    elif damage == "missing-freq":
        (root / f"single-c/{B}-chr1.single-c.gff.freq").unlink()
    before = snapshot(root)
    code, out = run(root, "--delete", "--yes")
    assert code == 3 and "INCOMPLETE" in out
    assert snapshot(root) == before


def test_recently_modified_files_are_refused(tmp_path):
    root = make_analysis(tmp_path / "a")
    (root / f"windows/{B}-chr1.w50-CG.gff").touch()
    before = snapshot(root)
    code, out = run(root, "--delete", "--yes")
    assert code == 3 and "still running" in out
    assert snapshot(root) == before


def test_no_confirmation_no_deletion(tmp_path, monkeypatch):
    root = make_analysis(tmp_path / "a")
    before = snapshot(root)
    monkeypatch.setattr("sys.stdin", io.StringIO(""))
    code, out = run(root, "--delete")
    assert code == 3 and "confirmation" in out
    assert snapshot(root) == before


def test_symlinks_are_never_followed_or_removed(tmp_path):
    outside = tmp_path / "outside"
    outside.mkdir()
    victim = outside / "precious.c2t"
    victim.write_text("do not delete\n")
    other_dir = outside / "dir"
    other_dir.mkdir()
    (other_dir / f"{B}-chr9.gff").write_text("outside\n")

    root = make_analysis(tmp_path / "a")
    (root / f"{R}.c2t").unlink()
    os.symlink(victim, root / f"{R}.c2t")            # intermediate name, but a link to outside
    os.symlink(other_dir, root / "linked_dir")        # directory link must not be traversed
    code, out = run(root, "--delete", "--yes")
    assert code == 0, out
    assert victim.read_text() == "do not delete\n"
    assert (root / f"{R}.c2t").is_symlink()
    assert (other_dir / f"{B}-chr9.gff").exists()
    assert "symbolic link" in out


def test_symlinked_analysis_directory_is_refused(tmp_path):
    root = make_analysis(tmp_path / "a")
    os.symlink(root, tmp_path / "link")
    code, out = run(tmp_path / "link", "--delete", "--yes")
    assert code == 2 and "symbolic links are not accepted" in out


def test_hardlinked_or_special_paths_stay_inside(tmp_path):
    """A planned file replaced by a link to outside after planning is skipped."""
    outside = tmp_path / "victim"
    outside.write_text("keep\n")
    root = make_analysis(tmp_path / "a")
    plan = cli.make_plan(str(root))
    target = root / f"{R}.fa"
    target.unlink()
    os.symlink(outside, target)                       # race: changed between plan and delete
    cli.execute(plan, out=io.StringIO())
    assert outside.read_text() == "keep\n"
    assert target.is_symlink()


def test_unrecognised_directory_is_refused(tmp_path):
    d = tmp_path / "random"
    d.mkdir()
    (d / "data.fa").write_text(">x\nACGT\n")
    (d / "something.gff").write_text("x\n")
    code, out = run(d, "--delete", "--yes")
    assert code == 2 and "not recognised" in out
    assert (d / "data.fa").exists() and (d / "something.gff").exists()


def test_ambiguous_base_name_is_refused(tmp_path):
    root = make_analysis(tmp_path / "a")
    (root / "other.log").write_text("x\n")
    (root / "other.gff").write_text("x\n")
    code, out = run(root)
    assert code == 2 and "ambiguous" in out
    code, out = run(root, "--base-name", B)
    assert code == 0 and "COMPLETE" in out


@pytest.mark.legacy
def test_tidy_on_real_synthetic_pipeline_output(upstream_tree, tmp_path):
    """Run the original pipeline on the synthetic data, then tidy it."""
    from test_legacy_synthetic import run_pipeline
    out = run_pipeline(upstream_tree, tmp_path / "run")
    age(out)
    before = snapshot(out)
    code, text = run(out, "--delete", "--yes")
    assert code == 0, text
    after = snapshot(out)
    removed = set(before) - set(after)
    assert removed == {
        "reads.fastq.fa", "reads.fastq.c2t",
        "reads.fastq_1-45.eland3", "reads.fastq_46-76.eland3",
        "reads.fastq_1-45.eland3.post", "reads.fastq_46-76.eland3.post",
        "synthetic-chr1.gff",
        "single-c/synthetic-chr1.single-c-CG.gff", "single-c/synthetic-chr1.single-c-CHG.gff",
        "single-c/synthetic-chr1.single-c-CHH.gff",
    }
    for rel in after:
        if rel != cli.TIDY_LOG:
            assert after[rel] == before[rel]
    # the reference genome and its index next to the input data were never touched
    assert (tmp_path / "run" / "data" / "synthetic_v1" / "reference.fa.c2t.1.ebwt").exists()
