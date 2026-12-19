#!/usr/bin/env python3
"""Run every ```bash block of README.md and docs/tutorial.md, in order, in a clean results directory.

    python3 scripts/verify_documentation.py [REPO_DIR]

Run it in a fresh clone after installation (make -C csrc; uv sync) with the environment active
(`source .venv/bin/activate`) and bowtie available.  Blocks marked ```bash perl-env need the
legacy Perl image and are run only if LEGACY_SIF points to it.  Blocks marked ```text are
not run.  The commands write below REPO_DIR/results, which must not exist yet.
"""
import os
import re
import subprocess
import sys
from pathlib import Path

repo = Path(sys.argv[1] if len(sys.argv) > 1 else ".").resolve()
if (repo / "results").exists():
    sys.exit(f"{repo}/results exists; the documented commands refuse to overwrite results. Remove it first.")

fence = re.compile(r"^```bash([^\n]*)\n(.*?)^```", re.S | re.M)
failed = 0
for doc in ("README.md", "docs/tutorial.md"):
    text = (repo / doc).read_text()
    blocks = [(m.group(1).strip(), m.group(2)) for m in fence.finditer(text)]
    for n, (flag, body) in enumerate(blocks, 1):
        if flag == "perl-env" and not os.environ.get("LEGACY_SIF"):
            print(f"SKIP {doc} block {n} (needs LEGACY_SIF)")
            continue
        res = subprocess.run(["bash", "-eo", "pipefail", "-c", body], cwd=repo, capture_output=True, text=True)
        status = "ok  " if res.returncode == 0 else "FAIL"
        print(f"{status} {doc} block {n}: {body.strip().splitlines()[0][:70]}")
        if res.returncode:
            failed += 1
            print(res.stdout[-1500:], res.stderr[-1500:], sep="\n")
sys.exit(1 if failed else 0)
