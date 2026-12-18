"""The read-only validation assets must remain byte-identical to the baseline manifest."""
import hashlib
from pathlib import Path

import pytest

from conftest import PROJECT

pytestmark = [pytest.mark.realdata, pytest.mark.slow]
MANIFEST = Path(__file__).parent / "baseline" / "validation_assets.sha256"


def _sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(1 << 22), b""):
            h.update(block)
    return h.hexdigest()


def test_validation_assets_unchanged():
    if not (PROJECT / "results" / "legacy").exists():
        pytest.skip("validation assets not present")
    bad = []
    for line in MANIFEST.read_text().splitlines():
        digest, rel = line.split("  ", 1)
        p = PROJECT / rel
        if not p.exists():
            bad.append(f"missing: {rel}")
        elif _sha256(p) != digest:
            bad.append(f"changed: {rel}")
    assert bad == []
