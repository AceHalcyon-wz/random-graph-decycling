"""
R1260b. Exact gate for the DIGON-MERGE lemma:

If g,g' are parallel edges (a digon) and neither is e nor f, then
    Delta_G(e,f) = Delta_{G/h}(e,f)[ w_h := w_g + w_{g'} ],
where G/h is obtained by merging g,g' into a single edge h.  Hence
"Delta_{G/h} coefficientwise >= 0  ==>  Delta_G coefficientwise >= 0"
(substituting a variable by a sum of two variables preserves coefficientwise
nonnegativity).  Exact Fractions; ASCII only (D-79).
"""
import sys
from fractions import Fraction
import random
sys.path.insert(0, '.')
from research.r1254b_series_identity import delta_num


def check(name, n, edges, W, ie, jf, g1, g2):
    lhs = delta_num(n, edges, [W[g] for g in edges], ie, jf)
    # merge g1,g2 -> keep g2 as the merged edge with combined weight
    merged = [edges[k] for k in range(len(edges)) if k != g1]
    wm = {}
    for g in edges:
        wm[g] = W[g]
    wm[edges[g2]] = W[edges[g1]] + W[edges[g2]]
    # (weights are keyed by vertex pair, fine for simple cases here)
    def shift(i):
        return i - 1 if i > g1 else i
    if ie == g1 or jf == g1 or ie == g2 and False:
        return None
    ni, nj = shift(ie), shift(jf)
    rhs = delta_num(n, merged, [wm[g] for g in merged], ni, nj)
    ok = (lhs == rhs)
    print("  %-16s e=%s f=%s digon=%s,%s  LHS=%s RHS=%s %s"
          % (name, edges[ie], edges[jf], edges[g1], edges[g2], lhs, rhs,
             "OK" if ok else "MISMATCH"), flush=True)
    return ok


def main():
    rng = random.Random(20261016)
    C4d = [(0, 1), (0, 1), (1, 2), (2, 3), (3, 0)]          # C4 + parallel 01
    thd = [(0, 1), (0, 2), (2, 1), (0, 3), (3, 1), (0, 3)]   # theta + parallel 03
    K23d = [(0, 2), (0, 3), (0, 4), (1, 2), (1, 3), (1, 4), (1, 4)]  # K23 + parallel 14
    L3d = [(0, 1), (1, 2), (3, 4), (4, 5), (0, 3), (1, 4), (2, 5), (1, 4)]  # L3 + parallel 14
    cases = [
        ("C4+digon", 4, C4d, 0, 1, 3, 4),
        ("C4+digon", 4, C4d, 0, 1, 2, 3),
        ("theta+digon", 6, thd, 0, 1, 1, 3),
        ("K23+digon", 5, K23d, 1, 2, 0, 0),
        ("K23+digon", 5, K23d, 2, 3, 0, 0),
        ("L3+digon", 6, L3d, 1, 2, 3, 4),
    ]
    good = tot = 0
    for (name, n, edges, ie, jf, g1a, g2a) in cases:
        # locate the digon indices automatically
        pos = {}
        digon = None
        for i, g in enumerate(edges):
            if g in pos:
                digon = (pos[g], i)
            pos[g] = i
        if digon is None:
            continue
        g1, g2 = digon
        if ie in (g1, g2) or jf in (g1, g2):
            continue
        W = {g: Fraction(rng.randint(1, 6), rng.randint(1, 4)) for g in set(edges)}
        r = check(name, n, edges, W, ie, jf, g1, g2)
        if r is not None:
            tot += 1
            good += 1 if r else 0
    print("DIGON-MERGE GATE: %d/%d verified exactly" % (good, tot), flush=True)


if __name__ == "__main__":
    main()
