#!/usr/bin/env python3
"""Infer, from the published counts, which candidate placement the original run
chose for randomly assigned reads ("observations" for the seed search).

Residual = published - deterministic model (assembled/<A>/decomposition_*.pkl:
c_p - c_d, t_p - t_d).  For each rand() call and each candidate placement the
read's left fragment would add C or T calls at the reference cytosines it
covers (countMethylation.pl rules: bases 1..44 of the 45-nt fragment, the last
base is never examined; plus-strand C / minus-strand G sites).  A candidate is
supported when every such call is present in the residual.

Observation rules (per call):
  * exactly one nuclear candidate is fully supported (>= MIN_CALLS calls), every
    other nuclear candidate has support <= 0.5          -> chosen = that candidate
  * no nuclear candidate has any supported call, all nuclear candidates have
    >= MIN_CALLS calls, and exactly one candidate is organellar -> chosen = organelle
Writes call, n, chosen, rule, support summary for the first --max-calls calls per run.

    observe.py CALLS.tsv.gz ASSEMBLED_DIR OUT_PREFIX [--max-calls N] [--min-calls 3]
"""
import argparse

import numpy as np
import pandas as pd

import common

REF_CM = common.PROJECT / "data/reference/TAIR8_with_organelles/TAIR8_chr_CM.fa"


def residual_arrays(adir, lengths, self_test=False, add_back=None):
    rc = {c: np.zeros(lengths[c] + 2, np.int32) for c in common.CHROMS}
    rt = {c: np.zeros(lengths[c] + 2, np.int32) for c in common.CHROMS}
    for ctx in common.CONTEXTS:
        m = pd.read_pickle(adir / f"decomposition_{ctx}.pkl")
        for c, g in m.groupby("chrom"):
            p = g.pos.to_numpy()
            cp, tp = (g.c_m, g.t_m) if self_test else (g.c_p, g.t_p)
            rc[c][p] = (cp - g.c_d).to_numpy()
            rt[c][p] = (tp - g.t_d).to_numpy()
    if add_back is not None:
        # put back counts of reads whose placement is itself being observed
        # (they are part of the deterministic model D)
        ab = pd.read_csv(add_back, sep="\t")
        ab = ab[ab.chrom.isin([f"chr{c}" for c in common.CHROMS])]
        for c, g in ab.groupby("chrom"):
            c = int(c[3:])
            np.add.at(rc[c], g.pos.to_numpy(), g.c.to_numpy())
            np.add.at(rt[c], g.pos.to_numpy(), g.t.to_numpy())
    return rc, rt


def candidate_calls(ref, lengths, cand, seq):
    """(chrom int or None, positions array, is_c array) of the calls a placement would add."""
    name, coord = cand.rsplit(":", 1)
    coord = int(coord)
    rcflag = name.upper().startswith("RC_")
    chrom = name[3:] if rcflag else name
    key = chrom.lower().replace("chr", "")
    if not key.isdigit():
        return None, None, None
    c = int(key)
    s = ref[c]
    L = lengths[c]
    j = np.arange(44)
    read = np.frombuffer(seq[:44].encode(), dtype=np.uint8)
    if not rcflag:
        pos = coord + j
        ok = pos <= L
        base = np.frombuffer(s, dtype=np.uint8)[np.minimum(pos, L) - 1]
        site = ok & (base == ord("C"))
    else:
        q = coord + j
        pos = L - q + 1
        ok = (pos >= 1) & (q <= L)
        base = np.frombuffer(s, dtype=np.uint8)[np.clip(pos, 1, L) - 1]
        site = ok & (base == ord("G"))
    callc = read == ord("C")
    callt = read == ord("T")
    keep = site & (callc | callt)
    return c, pos[keep], callc[keep]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("calls")
    ap.add_argument("assembled")
    ap.add_argument("out")
    ap.add_argument("--max-calls", type=int, default=200000)
    ap.add_argument("--min-calls", type=int, default=3)
    ap.add_argument("--add-back", help="sites table of reads to remove from the deterministic model")
    ap.add_argument("--other-calls", nargs="*", default=[],
                    help="further call lists whose candidate windows count for exclusivity")
    ap.add_argument("--self-test", action="store_true",
                    help="use the reconstruction's own counts instead of the published ones (control)")
    a = ap.parse_args()
    ref = common.read_reference(REF_CM)
    lengths = {c: len(ref[c]) for c in common.CHROMS}
    rc, rt = residual_arrays(common.Path(a.assembled), lengths, a.self_test, a.add_back)
    calls = pd.read_csv(a.calls, sep="\t")
    # candidate windows of every random call (all runs): forward-coordinate intervals
    allc = pd.concat([calls[["call", "run", "cands"]].assign(src=0)]
                     + [pd.read_csv(o, sep="\t", usecols=["call", "run", "cands"]).assign(src=i + 1)
                        for i, o in enumerate(a.other_calls)], ignore_index=True)
    cc = allc.assign(cand=allc.cands.str.split(",")).explode("cand")
    nm = cc.cand.str.rsplit(":", n=1, expand=True)
    cc["rc"] = nm[0].str.upper().str.startswith("RC_")
    cc["chrom"] = nm[0].str.replace("RC_", "", case=False).str.lower().str.replace("chr", "")
    cc["coord"] = nm[1].astype(np.int64)
    cc = cc[cc.chrom.str.isdigit()].copy()
    cc["chrom"] = cc.chrom.astype(int)
    L = cc.chrom.map(lengths)
    cc["lo"] = np.where(cc.rc, L - cc.coord - 43 + 1, cc.coord)
    cc["hi"] = cc.lo + 43
    # coverage of candidate windows; a window is exclusive when it overlaps no other candidate window
    nonexcl_prefix = {}
    for c in common.CHROMS:
        g = cc[cc.chrom == c]
        d = np.zeros(lengths[c] + 3, np.int32)
        np.add.at(d, np.clip(g.lo.to_numpy(), 1, lengths[c] + 1), 1)
        np.add.at(d, np.clip(g.hi.to_numpy() + 1, 1, lengths[c] + 2), -1)
        cov = np.cumsum(d)
        nonexcl_prefix[c] = np.concatenate([[0], np.cumsum(cov > 1)])
    def exclusive(c, lo, hi):
        lo, hi = max(lo, 1), min(hi, lengths[c])
        return nonexcl_prefix[c][hi + 1] - nonexcl_prefix[c][lo] == 0
    ex = np.array([exclusive(c, lo, hi) for c, lo, hi in zip(cc.chrom, cc.lo, cc.hi)])
    probe_calls = set(zip(cc.run[ex & (cc.src == 0)], cc.call[ex & (cc.src == 0)]))
    calls = calls[calls.call < a.max_calls]
    calls = calls[[(r, k) in probe_calls for r, k in zip(calls.run, calls.call)]]
    rows = []
    for r in calls.itertuples(index=False):
        cands = r.cands.split(",")
        sup, tot, probe = [], [], []
        for cand in cands:
            c, pos, isc = candidate_calls(ref, lengths, cand, r.seq)
            if c is None:
                sup.append(np.nan); tot.append(0); probe.append(False)
                continue
            name, coord = cand.rsplit(":", 1)
            coord = int(coord)
            lo = lengths[c] - coord - 43 + 1 if name.upper().startswith("RC_") else coord
            have = np.where(isc, rc[c][pos] > 0, rt[c][pos] > 0)
            sup.append(have.sum()); tot.append(len(pos))
            probe.append(len(pos) >= a.min_calls and exclusive(c, lo, lo + 43))
        sup = np.array(sup, float); tot = np.array(tot); probe = np.array(probe)
        frac = np.where(tot > 0, sup / np.maximum(tot, 1), np.nan)
        chosen, rule = -1, ""
        hit = probe & (frac == 1.0)
        miss = probe & (sup == 0)
        if hit.sum() == 1 and (probe & ~hit & ~miss).sum() == 0:
            chosen, rule = int(np.flatnonzero(hit)[0]), "exclusive_support"
        elif hit.sum() == 0 and miss.sum() == probe.sum() and probe.sum() == len(cands) - 1:
            chosen, rule = int(np.flatnonzero(~probe)[0]), "exclusive_absence"
        rows.append((r.call, r.run, r.read, r.n, chosen, rule, r.chosen,
                     ";".join(f"{int(s) if s == s else -1}/{t}{'x' if p else ''}" for s, t, p in zip(sup, tot, probe))))
    out = pd.DataFrame(rows, columns=["call", "run", "read", "n", "observed", "rule", "this_run_choice", "support"])
    out.to_csv(a.out + ".tsv.gz", sep="\t", index=False)
    for run, g in out.groupby("run"):
        o = g[g.observed >= 0]
        o[["call", "n", "observed"]].to_csv(f"{a.out}.{run}.obs", sep=" ", index=False, header=False)
        print(run, "calls", len(g), "observed", len(o), dict(o.rule.value_counts()),
              "agree with this run's own choice", f"{(o.observed == o.this_run_choice).mean():.3f}")


if __name__ == "__main__":
    main()
