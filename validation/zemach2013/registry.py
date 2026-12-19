#!/usr/bin/env python3
"""Machine-readable registry of reconstruction experiments (experiments.tsv).

    registry.py add --id E10 --align A02 ... --dir EXPERIMENT_DIR
    registry.py show

Each row records inputs (with checksums), software, parameters, runtimes,
alignment statistics and the site-level comparison against the published files.
"""
import argparse
import json
import re
import subprocess
from pathlib import Path

import pandas as pd

import common

REG = common.PROJECT / "results/comparison/Zemach2013_published_forensics_v1/experiments.tsv"
_md5_cache = common.CACHE / "md5.json"


def md5(path):
    common.CACHE.mkdir(parents=True, exist_ok=True)
    cache = json.loads(_md5_cache.read_text()) if _md5_cache.exists() else {}
    p = Path(path).resolve()
    key = f"{p}:{p.stat().st_size}:{int(p.stat().st_mtime)}"
    if key not in cache:
        cache[key] = common.md5(p)
        _md5_cache.write_text(json.dumps(cache, indent=1))
    return cache[key]


def bowtie_stats(adir):
    out = {}
    for side in ("left", "right"):
        f = Path(adir) / f"bowtie_{side}.log"
        if not f.exists():
            continue
        txt = f.read_text()
        for key, pat in [("processed", r"reads processed: (\d+)"), ("aligned", r"at least one alignment: (\d+)"),
                         ("failed", r"failed to align: (\d+)"), ("suppressed", r"suppressed due to -m: (\d+)"),
                         ("alignments", r"Reported (\d+) alignments")]:
            out[f"{side}_{key}"] = sum(int(x) for x in re.findall(pat, txt))
    return out


def add(a):
    d = Path(a.dir)
    inv = pd.read_csv(d / "inventory" / "by_chrom_context.tsv", sep="\t")
    inv = inv[inv.chrom.astype(str) == "all"].set_index("context")
    adir = Path(a.dir).parent.parent / "alignments" / a.align
    params = (adir / "params.txt").read_text() if (adir / "params.txt").exists() else ""
    bowtie_version = next((l for l in params.splitlines() if "version" in l), "")
    row = {
        "id": a.id, "align_id": a.align, "reference": a.reference, "reference_md5": md5(a.reference),
        "index": a.index, "index_1ebwt_md5": md5(str(a.index) + ".1.ebwt"),
        "reads": a.reads, "reads_md5": md5(a.reads), "max_hits": a.max_hits, "random_assign": a.random_assign,
        "seed": a.seed, "tree": a.tree, "bowtie": bowtie_version.strip(),
        "align_seconds": a.align_seconds, "downstream_seconds": a.downstream_seconds, "dir": a.dir,
        **bowtie_stats(adir),
    }
    for ctx, r in inv.iterrows():
        for k in ("sites_rec", "shared", "pub_only", "rec_only", "C_rec", "T_rec", "wmeth_rec", "umeth_rec",
                  "exact_CT_shared", "exact_CT_frac", "exact_CT_of_union"):
            row[f"{ctx}_{k}"] = r[k]
        row[f"{ctx}_C_ratio"] = r.C_pub / r.C_rec
        row[f"{ctx}_T_ratio"] = r.T_pub / r.T_rec
        row[f"{ctx}_wmeth_pub"] = r.wmeth_pub
    reg = pd.read_csv(REG, sep="\t") if REG.exists() else pd.DataFrame()
    if len(reg) and a.id in set(reg.id):
        reg = reg[reg.id != a.id]
    reg = pd.concat([reg, pd.DataFrame([row])], ignore_index=True)
    reg.to_csv(REG, sep="\t", index=False, float_format="%.6g")
    show()


def show():
    reg = pd.read_csv(REG, sep="\t")
    cols = ["id", "max_hits", "random_assign", "seed"]
    for ctx in common.CONTEXTS:
        cols += [f"{ctx}_exact_CT_of_union", f"{ctx}_C_ratio", f"{ctx}_T_ratio", f"{ctx}_pub_only", f"{ctx}_rec_only"]
    with pd.option_context("display.width", 250, "display.max_columns", 40):
        print(reg[cols].to_string(index=False, float_format=lambda x: f"{x:.4f}"))


def main():
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="cmd", required=True)
    s = sub.add_parser("add")
    for k in ("id", "align", "index", "reference", "reads", "max-hits", "random-assign", "seed", "tree",
              "align-seconds", "downstream-seconds", "dir"):
        s.add_argument(f"--{k}", required=True)
    sub.add_parser("show")
    a = ap.parse_args()
    add(a) if a.cmd == "add" else show()


if __name__ == "__main__":
    main()
