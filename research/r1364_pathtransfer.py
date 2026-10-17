# -*- coding: utf-8 -*-
"""
R1364 -- prefix-path transfer pairing for X_a negative entries.

Negative entry (f, F'): f in s1 (F = f+e 4-point separated), F' has the
unique g-b path P = (e_1, ..., e_k) (edges in F' order from g to b).
For j = 1..k, try moving the prefix P_{<=j} from F' to f:
    f* = f + P_{<=j},   F'* = F' - P_{<=j}.
Guards:
  (g1) prefix edges disjoint from f  (multiset nu preserved: a_e 0->1, b_e 1->0)
  (g2) f* is a forest
  (g3) F'* is a forest (auto: subset of forest)
Success = f* in a1 \\ s1  (then K(f*,F'*) = +1 since F'* has g !~ b: P broken)

This subsumes R1361 (single-edge moves; j-th edge only) and adds prefix
moves.  Report coverage.

Usage: python research/r1364_pathtransfer.py [trials] [seed]
"""
import sys
import itertools
import random
from collections import deque

sys.path.insert(0, ".")
sys.path.insert(0, "..")
from r1341b_level3_lowerbound import forests, comps, monom


def is_forest(n, edges, mask):
    par = list(range(n))

    def find(x):
        while par[x] != x:
            x = par[x]
        return x
    for i, (u, v) in enumerate(edges):
        if mask >> i & 1:
            ru, rv = find(u), find(v)
            if ru == rv:
                return False
            par[ru] = rv
    return True


def path_edges(n, edges, mask, s, t):
    adj = {}
    for i, (u, v) in enumerate(edges):
        if mask >> i & 1:
            adj.setdefault(u, []).append((v, i))
            adj.setdefault(v, []).append((u, i))
    par = {s: None}
    q = deque([s])
    while q:
        u = q.popleft()
        if u == t:
            break
        for (w, i) in adj.get(u, []):
            if w not in par:
                par[w] = (u, i)
                q.append(w)
    if t not in par:
        return None
    out = []
    cur = t
    while par[cur] is not None:
        u, i = par[cur]
        out.append(i)
        cur = u
    return out[::-1]


def main(trials=8, seed=1364):
    rnd = random.Random(seed)
    n = 7
    g = 6
    a, b, y1, y2 = 0, 1, 2, 3
    tot = {"neg": 0, "ok": 0, "fail": 0}
    failex = []
    for trial in range(trials):
        x = rnd.choice([4, 5])
        e = (a, x)
        universe = [p for p in itertools.combinations(range(n), 2)
                    if g not in p and p != e]
        H = sorted(rnd.sample(universe, rnd.randint(3, 5)))
        star = [(g, y1), (g, y2)]
        edges = H + star
        m = len(edges)
        Fmul = []
        for mask_f in forests(n, edges):
            ff = comps(n, edges, mask_f)
            if ff(a) == ff(x):
                continue
            fa3 = (ff(g) != ff(a)) and (ff(g) != ff(x))
            fa4 = fa3 and (ff(g) != ff(b)) and (ff(a) != ff(b)) and \
                (ff(x) != ff(b))
            Fmul.append((mask_f, fa3, fa4))
        Gmul = []
        for mask_g in forests(n, edges):
            fg = comps(n, edges, mask_g)
            if fg(g) != fg(b):
                continue
            Gmul.append((mask_g, None))
        for (mask_f, fa3, fa4) in Fmul:
            if not fa4:
                continue
            for (mask_g, _) in Gmul:
                # star-complementarity (convolution constraint, (1,1))
                if (mask_f >> (m - 2) & 1) + (mask_g >> (m - 2) & 1) != 1:
                    continue
                if (mask_f >> (m - 1) & 1) + (mask_g >> (m - 1) & 1) != 1:
                    continue
                tot["neg"] += 1
                P = path_edges(n, edges, mask_g, g, b)
                ok = False
                okrule = None
                # rule set 1: single-edge move (any j)
                for j in range(len(P)):
                    pref = [P[j]]
                    if any(mask_f >> i & 1 for i in pref):
                        continue
                    fm2 = mask_f | (1 << P[j])
                    if not is_forest(n, edges, fm2):
                        continue
                    ff2 = comps(n, edges, fm2)
                    fa3n = (ff2(g) != ff2(a)) and (ff2(g) != ff2(x))
                    fa4n = fa3n and (ff2(g) != ff2(b)) and \
                        (ff2(a) != ff2(b)) and (ff2(x) != ff2(b))
                    if fa3n and not fa4n:
                        ok = True
                        okrule = "single"
                        break
                # rule set 2: arbitrary-subset move of P (includes segments)
                if not ok:
                    k_ = len(P)
                    for sub in range(1, 1 << k_):
                        seg = [P[t] for t in range(k_) if sub >> t & 1]
                        if any(mask_f >> i & 1 for i in seg):
                            continue
                        fm2 = mask_f
                        for i in seg:
                            fm2 |= (1 << i)
                        if not is_forest(n, edges, fm2):
                            continue
                        ff2 = comps(n, edges, fm2)
                        fa3n = (ff2(g) != ff2(a)) and \
                            (ff2(g) != ff2(x))
                        fa4n = fa3n and (ff2(g) != ff2(b)) and \
                            (ff2(a) != ff2(b)) and \
                            (ff2(x) != ff2(b))
                        if fa3n and not fa4n:
                            ok = True
                            okrule = "subset"
                            break
                # rule set 3: star exchange involution
                if not ok:
                    starmask = (1 << (m - 2)) | (1 << (m - 1))
                    xor = (mask_f ^ mask_g) & starmask
                    f2, g2 = mask_f ^ xor, mask_g ^ xor
                    if is_forest(n, edges, f2) and \
                            is_forest(n, edges, g2):
                        ff2 = comps(n, edges, f2)
                        fg2 = comps(n, edges, g2)
                        fa3n = (ff2(g) != ff2(a)) and (ff2(g) != ff2(x))
                        fa4n = fa3n and (ff2(g) != ff2(b)) and \
                            (ff2(a) != ff2(b)) and (ff2(x) != ff2(b))
                        A2n = 0 if (fg2(g) == fg2(b)) else 1
                        K2 = (1 if fa3n else 0) * A2n - \
                            (1 if fa4n else 0)
                        if K2 == 1:
                            ok = True
                            okrule = "starex"
                if ok:
                    tot["ok"] += 1
                    tot["ok_" + okrule] = tot.get("ok_" + okrule, 0) + 1
                else:
                    tot["fail"] += 1
                    if len(failex) < 5:
                        failex.append((H, x, bin(mask_f), bin(mask_g)))
    print("== R1364 prefix-path transfer ==", tot)
    for t in failex:
        print("FAIL:", t)


if __name__ == "__main__":
    tr = int(sys.argv[1]) if len(sys.argv) > 1 else 8
    sd = int(sys.argv[2]) if len(sys.argv) > 2 else 1364
    main(tr, sd)
