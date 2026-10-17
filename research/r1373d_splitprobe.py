# -*- coding: utf-8 -*-
"""
R1373d -- refined split probes for the six-count inequality.

Using: F(h)=merge-type (w.r.t. e), Gamma(h)=plain type.
swap psi(h,H)=(H,h).
  S2x := {p in S2 : Gamma(h)=ab, ux(H)=1}  -- psi maps injectively into A'
  S2y := S2 \ S2x
  S1x := {p in S1 : F(H)=ab}               -- psi maps injectively into A
  S1y := S1 \ S1x
Probe sub-inequalities:
  (i)  |S2x| <= |A'|
  (ii) |S1x| <= |A|
  (iii) |S1y| + |S2y| <= |S3| + (|A|-|S1x|) + (|A'|-|S2x|)  [trivial? test]
  (iv) |S1y| + |S2y| <= |S3|
  (v)  |S1y| <= |S3|, (vi) |S2y| <= |S3|
Report patterns & violations over exhaustive n=6, |H|<=5.

Usage: python research/r1373d_splitprobe.py [maxH]
"""
import sys
import itertools

sys.path.insert(0, ".")
sys.path.insert(0, "..")
from r1371_case1_kernel import build_case1, ftype_of, gtype_of


def main(maxH=5):
    n = 6
    g, a, b, y1, y2, x = 5, 0, 1, 2, 3, 4
    npairs = list(itertools.combinations(range(5), 2))
    star = [(g, y1), (g, y2)]
    v = dict(buckets=0, i=0, ii=0, iii=0, iv=0, v=0, vi=0)
    worst = dict(iv=None, v=None, vi=None)
    for maskH in range(1 << len(npairs)):
        if bin(maskH).count("1") > maxH:
            continue
        H = [npairs[i] for i in range(len(npairs)) if maskH >> i & 1]
        N_edges = set(H) | set(star)
        cands = [p for p in itertools.combinations(range(n), 2)
                 if p not in N_edges]
        for e in cands:
            u, vv = e
            entries, edges, m = build_case1(n, H, g, a, b, y1, y2, e)
            bynu = {}
            for (nuH, mf, mg, V) in entries:
                bynu.setdefault(nuH, []).append((mf, mg, V))
            for nu, items in bynu.items():
                S1x = S1y = S2x = S2y = s3 = A = Ap = 0
                for (mf, mg, V) in items:
                    Ft = ftype_of(n, edges, mf, u, vv, g, a, b)
                    Gm = gtype_of(n, edges, mf, g, a, b)
                    Gt = gtype_of(n, edges, mg, g, a, b)
                    Fm = ftype_of(n, edges, mg, u, vv, g, a, b)
                    if Ft == "ab":
                        A += 1
                    if Ft != "ux" and Gt == "ab":
                        Ap += 1
                    if Ft in ("ab", "sep") and Gt == "gab":
                        if Fm == "ab":
                            S1x += 1
                        else:
                            S1y += 1
                    if Ft == "gab" and Gt in ("ab", "sep"):
                        if Gm == "ab" and Fm != "ux":
                            S2x += 1
                        else:
                            S2y += 1
                    if ((Ft == "ga" and Gt == "gb")
                            or (Ft == "gb" and Gt == "ga")):
                        s3 += 1
                v["buckets"] += 1
                if S1x > A:
                    v["ii"] += 1
                if S2x > Ap:
                    v["i"] += 1
                if S1y + S2y > s3 + (A - S1x) + (Ap - S2x):
                    v["iii"] += 1
                if S1y + S2y > s3:
                    v["iv"] += 1
                    if worst["iv"] is None:
                        worst["iv"] = (H, e, nu, S1x, S1y, S2x, S2y, s3,
                                       A, Ap)
                if S1y > s3:
                    v["v"] += 1
                    if worst["v"] is None:
                        worst["v"] = (H, e, nu, S1x, S1y, S2x, S2y, s3,
                                      A, Ap)
                if S2y > s3:
                    v["vi"] += 1
                    if worst["vi"] is None:
                        worst["vi"] = (H, e, nu, S1x, S1y, S2x, S2y, s3,
                                       A, Ap)
    print("probe violations:", v)
    for k, w in worst.items():
        if w:
            print(f"worst[{k}]:", w)


if __name__ == "__main__":
    mh = int(sys.argv[1]) if len(sys.argv) > 1 else 5
    main(mh)
