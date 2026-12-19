#!/usr/bin/env python3
"""List the R/R placements of correlatePairedEnds.pl (single-end mode) with their
tied candidates, in hit-list order.

For a read whose left and right fragments both have several hits, the script
keeps, for each left hit i in list order, the best right hit (check_mult_match:
same orientation, score = |lcoord - rcoord| - left length, -1 if beyond
offset + distance) and then the first left hit with the lowest score (strict <).
A read is placed deterministically (source R/R, no '*') when that score is
within [offset, offset + distance]; the result depends on the hit-list order
whenever several left hits share the lowest score.  This writes, per such read:

  call  run  read  n  chosen  cands  seq
  (cands = all left hits sharing the lowest score, in list order; chosen = 0,
   the one the script takes; call = running index per run)

    rr_calls.py LEFT.eland3.post RIGHT.eland3.post OUT.tsv.gz [--offset 0] [--distance 0]
"""
import argparse
import gzip

from random_calls import RUN_OF


def hits(field):
    if field in ("", "-"):
        return []
    out = []
    for h in sorted(field.split(","), key=lambda h: int(h[-1])):  # parseEland3Line sort
        chrom, coord = h.split(":")
        out.append((chrom, int(coord[:-2])))
    return out


def score(lchr, rchr, lc, rc, llen, lo, hi):
    lrc, rrc = lchr.upper().startswith("RC_"), rchr.upper().startswith("RC_")
    if lrc != rrc:
        return -1
    d = abs(lc - rc) - llen
    return -1 if d > lo + hi else d


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("left")
    ap.add_argument("right")
    ap.add_argument("out")
    ap.add_argument("--offset", type=int, default=0)
    ap.add_argument("--distance", type=int, default=0)
    a = ap.parse_args()
    calls = {}
    tied = 0
    with open(a.left) as L, open(a.right) as R, gzip.open(a.out, "wt") as out:
        out.write("call\trun\tread\tn\tchosen\tcands\tseq\n")
        for ll, rl in zip(L, R):
            lf = ll.rstrip("\n").split("\t")
            rf = rl.rstrip("\n").split("\t")
            if ":" not in lf[2] or ":" not in rf[2]:
                continue  # not multi-hit on both sides (multi-hit lines carry rank codes a:b:c)
            lh, rh = hits(lf[3]), hits(rf[3])
            if len(lh) < 2 or len(rh) < 2:
                continue
            llen = len(lf[1])
            best = []
            for lchr, lc in lh:
                s = 10**8
                for rchr, rc in rh:
                    t = score(lchr, rchr, lc, rc, llen, a.offset, a.distance)
                    if t != -1 and t < s:
                        s = t
                best.append(s)
            m = min(best)
            if not (a.offset <= m <= a.offset + a.distance):
                continue
            cands = [lh[i] for i in range(len(lh)) if best[i] == m]
            run = RUN_OF.get(lf[0].split(":")[0], lf[0].split("_")[0])
            k = calls.get(run, 0)
            calls[run] = k + 1
            tied += len(cands) > 1
            out.write(f"{k}\t{run}\t{lf[0]}\t{len(cands)}\t0\t"
                      + ",".join(f"{c}:{p}" for c, p in cands) + f"\t{lf[1]}\n")
    print("R/R deterministic reads", calls, "with tied candidates", tied)


if __name__ == "__main__":
    main()
