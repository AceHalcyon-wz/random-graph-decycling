# -*- coding: utf-8 -*-
"""
R1407 -- path-segment transfer on full-split cells.

Object: B_11 = sum over legal cells (f, G) (f = copy holding ghost e,
G = other copy; star edges complementary) of V(f,G), regrouped as a
full-split family by R1380: sum over 2-forest splits A of T(phi_A, gam_{W\\A}).

Negative cells are exactly (ft, gt) in {(gab, sep), (sep, gab)}  [T = -1].

Proposed mechanism ("path-segment transfer"): for a negative cell, take the
a-b path in f + ghost e (ft = gab) or in G (gt = gab), and move its
H-edge pieces between copies (never touching star edges, never moving e).
Check: legality (both copies stay forests), landing type pair and T value.

Variants:
  A : whole path (H-edges only)
  B : a-side half (up to the ghost edge)
  C : b-side half
Dual variants A'/B'/C' for (sep, gab) cells.

Usage: python research/r1407_pathmove.py [maxH] [n]
"""
import sys
import itertools
from collections import deque, Counter

sys.path.insert(0, ".")
sys.path.insert(0, "..")
from r1371_case1_kernel import build_case1, ftype_of, gtype_of
from r1341b_level3_lowerbound import forests
from r1375_splitpos import TAB


def Tval(ft, gt):
    """Kernel value; 'ux' cells (f has u~v before merge) contribute V=0."""
    if ft == "ux":
        return 0
    return TAB[(ft, gt)]

GHOST = -1  # index for the ghost edge e in path reconstruction


def find_path(n, edges, mask, ext_edge, x, y):
    """BFS path x->y in (n, edges, mask) plus ext_edge (always traversable).

    Returns list of edge indices; the ghost edge is reported as GHOST,
    or None if disconnected.  Star edges are ordinary edges here.
    """
    adj = {}
    for i, (u, v) in enumerate(edges):
        if (mask >> i) & 1:
            adj.setdefault(u, []).append((v, i))
            adj.setdefault(v, []).append((u, i))
    if ext_edge is not None:
        u, v = ext_edge
        adj.setdefault(u, []).append((v, GHOST))
        adj.setdefault(v, []).append((u, GHOST))
    if x == y:
        return []
    prev = {x: None}
    dq = deque([x])
    while dq:
        c = dq.popleft()
        for (w, i) in adj.get(c, []):
            if w not in prev:
                prev[w] = (c, i)
                dq.append(w)
    if y not in prev:
        return None
    path = []
    c = y
    while prev[c] is not None:
        p, i = prev[c]
        path.append(i)
        c = p
    return path[::-1]


def main(maxH=4, n=6):
    g, a, b, y1, y2, x = 5, 0, 1, 2, 3, 4
    npairs = list(itertools.combinations(range(5), 2))
    star = [(g, y1), (g, y2)]
    stat = Counter()
    land_dist = Counter()      # per variant landing T distribution
    variant_cov = Counter()    # per variant: def, skip_star, illegal, landed
    neg_total = 0
    move_ok = 0
    conf_tot = 0
    worst = -10 ** 9
    deficit = []
    for maskH in range(1 << len(npairs)):
        if bin(maskH).count("1") > maxH:
            continue
        H = [npairs[i] for i in range(len(npairs)) if maskH >> i & 1]
        Nedges = set(H) | set(star)
        cands = [p for p in itertools.combinations(range(n), 2)
                 if p not in Nedges]
        for e in cands:
            u, vv = e
            entries, edges, m = build_case1(n, H, g, a, b, y1, y2, e)
            fs = set(forests(n, edges))
            Hbits = (1 << (m - 2)) - 1
            Hb = {i: i for i in range(m - 2)}          # H-edge indices
            conf_neg = 0
            conf_T1 = 0
            conf_T2 = 0
            conf_T0 = 0
            for (nuH, mf, mg, V) in entries:
                if ((mf ^ mg) & Hbits) != Hbits:
                    continue                            # full-split only
                ft = ftype_of(n, edges, mf, u, vv, g, a, b)
                gt = gtype_of(n, edges, mg, g, a, b)
                stat[("cell", ft, gt)] += 1
                Tc = Tval(ft, gt)
                if Tc == 1:
                    conf_T1 += 1
                elif Tc == 2:
                    conf_T2 += 1
                elif Tc == 0:
                    conf_T0 += 1
                if (ft, gt) not in (("gab", "sep"), ("sep", "gab")):
                    continue
                stat[("neg", ft, gt)] += 1
                neg_total += 1
                conf_neg += 1
                # ---- build variants -------------------------------------------------
                # variant families:
                #   A  : whole a-b path (H-edges only)
                #   B  : a-side segment up to first vertex g (if g on path)
                #   C  : g-side to b segment
                variants = []
                if ft == "gab":
                    P = find_path(n, edges, mf, e, a, b)   # in f + ghost
                    if P is None:
                        stat["path_missing_ft"] += 1
                        continue
                    # vertex sequence of the path
                    vseq = [a]
                    for i in P:
                        uu, vvv = (e if i == GHOST else edges[i])
                        nxt = vvv if uu == vseq[-1] else uu
                        vseq.append(nxt)
                    gin = g in vseq
                    stat[("gin", "gab", gin)] += 1
                    variants.append(("A", [i for i in P if i >= 0]))
                    if gin:
                        gp = vseq.index(g)
                        # edges before g on the walk (indices 0..gp-1)
                        segB = [i for i in P[:gp] if i >= 0]
                        segC = [i for i in P[gp:] if i >= 0]
                        variants.append(("B", segB))
                        variants.append(("C", segC))
                    direction = "out"                     # f -> G
                else:
                    P = find_path(n, edges, mg, None, a, b)  # in G
                    if P is None:
                        stat["path_missing_gt"] += 1
                        continue
                    vseq = [a]
                    for i in P:
                        uu, vvv = edges[i]
                        nxt = vvv if uu == vseq[-1] else uu
                        vseq.append(nxt)
                    gin = g in vseq
                    stat[("gin", "sep", gin)] += 1
                    variants.append(("A'", list(P)))
                    if gin:
                        gp = vseq.index(g)
                        segB = P[:gp]
                        segC = P[gp:]
                        variants.append(("B'", segB))
                        variants.append(("C'", segC))
                    direction = "in"                      # G -> f
                # ---- try variants ----------------------------------------------------
                for (tag, seg) in variants:
                    key = ("var", tag)
                    if not seg:
                        variant_cov[(tag, "empty")] += 1
                        continue
                    if any(i >= m - 2 for i in seg):
                        variant_cov[(tag, "skip_star")] += 1
                        seg = [i for i in seg if i < m - 2]
                        if not seg:
                            variant_cov[(tag, "skip_star_only")] += 1
                            continue
                    variant_cov[(tag, "def")] += 1
                    mm = 0
                    for i in seg:
                        mm |= (1 << i)
                    if mm & ~mf if direction == "out" else mm & ~mg:
                        variant_cov[(tag, "not_subset")] += 1
                        continue
                    if direction == "out":
                        nf, ng = mf ^ mm, mg | mm
                    else:
                        nf, ng = mf | mm, mg ^ mm
                    # star bits must remain complementary (they were never touched)
                    if (nf >> (m - 2) & 1) + (ng >> (m - 2) & 1) != 1 or \
                       (nf >> (m - 1) & 1) + (ng >> (m - 1) & 1) != 1:
                        variant_cov[(tag, "star_broken")] += 1
                        continue
                    if nf not in fs or ng not in fs:
                        variant_cov[(tag, "illegal")] += 1
                        continue
                    ft2 = ftype_of(n, edges, nf, u, vv, g, a, b)
                    gt2 = gtype_of(n, edges, ng, g, a, b)
                    Tv = Tval(ft2, gt2)
                    variant_cov[(tag, "legal")] += 1
                    land_dist[(tag, Tv)] += 1
                    if Tv >= 0:
                        variant_cov[(tag, "nonneg")] += 1
                    if Tv >= 1:
                        variant_cov[(tag, "positive")] += 1
            # ---------- per-config accounting (inside e-loop) --------------------
            res = conf_T1 + 2 * conf_T2
            conf_tot += 1
            if conf_neg > res:
                deficit.append((maskH, e, conf_neg, conf_T1, conf_T2, conf_T0))
            worst = max(worst, conf_neg - res)
    # ---------------- output ----------------------------------------------------
    print("== per-config accounting ==")
    print("  configs =", conf_tot, " total neg =", neg_total)
    print("  worst (neg - (T1+2*T2)) =", worst)
    print("  deficient configs (neg > T1+2T2) =", len(deficit))
    for row in deficit[:20]:
        print("   deficit:", row)
    print("== negative cells ==")
    for k, c in sorted(stat.items(), key=lambda it: -it[1]):
        if k[0] in ("neg",):
            print("  ", k, c)
    print("neg_total =", neg_total)
    print("== cell type census (top) ==")
    for k, c in sorted(stat.items(), key=lambda it: -it[1])[:12]:
        print("  ", k, c)
    print("== variant coverage ==")
    tags = sorted({k[1] for k in variant_cov})
    for tag in sorted({k[0] for k in variant_cov}):
        row = {c: variant_cov[(tag, c)] for c in
               ("def", "skip_star", "illegal", "legal", "nonneg", "positive")}
        print("  ", tag, row)
    print("== landing T distribution ==")
    for tag in sorted({k[0] for k in land_dist}):
        row = {T: land_dist[(tag, T)] for T in (-1, 0, 1, 2)}
        print("  ", tag, row)


if __name__ == "__main__":
    mh = int(sys.argv[1]) if len(sys.argv) > 1 else 4
    nn = int(sys.argv[2]) if len(sys.argv) > 2 else 6
    main(mh, nn)
