# -*- coding: utf-8 -*-
"""
R1414 -- consolidated verification of the deg>=3 star resolutions for lemma (II).

Two pillars established (2026-10-15):
  [Identity-D3]  for a free vertex z (z not in {g,a,b,u,v}), neighbours p,q,r,
                 the three neighbour pairs non-parallel to E1 = E' - star(z):
     S0(E') = S0(E1+pq) + S0(E1+pr) + S0(E1+qr) + W^A + W^B
     where W^A + W^B = sum of the |S| in {0,3} coloring classes of the 8-coloring
     decomposition of the star at z.
  (K3)  exists a pair {x,y} of neighbours with  W + S0(E1+xy) >= 0,
        equivalently S0(E') >= S0(E1+xz') + S0(E1+yz')  (z' the third neighbour).

Degree >= 4 (empirical, n=10 random machine):
  (D2) d=4: exists a pairing Phi with S0(E') >= sum of the other two pairings;
  (X1) d=5: exists a 3-edge forest F on N(z) with S0(E1+F) <= S0(E');
  (DEL) d>=4: exists z-edge e' with S0(E'-e') <= S0(E').

Modes:
  n7census [maxH]  full n=7 machine, all supports, deg-3 z: identity + K3 + corollary
  n10rand [trials] [seed]  random n=10 machine: K3 (d3), D2 (d4), X1 (d5), DEL

Usage: python research/r1414_star_resolution.py n7census 4
       python research/r1414_star_resolution.py n10rand 400 1414
"""
import sys
import itertools
import random
from collections import Counter

sys.path.insert(0, ".")
sys.path.insert(0, "..")

import importlib.util


def load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


m13 = load("r1413", "research/r1413_deg3_elimination.py")
m12 = load("r1412", "research/r1412_n5_dissect.py")


def n7census(maxH=4):
    """Full n=7 machine: every support (contains both stars), every deg-3 free z."""
    S0 = m13.S0
    n = 7
    g, a, b, y1, y2 = 6, 0, 1, 2, 3
    pairs = list(itertools.combinations(range(6), 2))
    star = [(g, y1), (g, y2)]
    stat = Counter()
    bad = []
    for maskH in range(1 << len(pairs)):
        if bin(maskH).count("1") > maxH:
            continue
        H = [pairs[i] for i in range(len(pairs)) if maskH >> i & 1]
        Nedges = set(H) | set(star)
        cands = [p for p in itertools.combinations(range(n), 2)
                 if p not in Nedges]
        for e in cands:
            allE = list(H) + list(star)
            mm = len(allE)
            star_mask = 3 << (mm - 2)
            for em in range(1 << mm):
                if (em & star_mask) != star_mask:
                    continue
                E = [allE[i] for i in range(mm) if em >> i & 1]
                deg = Counter()
                for (uu, vv) in E:
                    deg[uu] += 1
                    deg[vv] += 1
                for z in (4, 5):
                    if z in (e[0], e[1]) or deg[z] != 3:
                        continue
                    D = [ee for ee in E if z in ee]
                    nbrs = [q for ee in D for q in ee if q != z]
                    if len(set(nbrs)) != 3:
                        continue
                    E1 = [ee for ee in E if z not in ee]
                    A3 = ((nbrs[0], nbrs[1]), (nbrs[0], nbrs[2]),
                          (nbrs[1], nbrs[2]))
                    if any(xy in E1 or xy[::-1] in E1 for xy in A3):
                        stat["parallel_skip"] += 1
                        continue
                    s0 = S0(E, e, n, g, a, b)
                    if s0 is None:
                        continue
                    sv = []
                    for xy in A3:
                        sv.append(S0(E1 + [xy], e, n, g, a, b))
                    if None in sv:
                        stat["none_rhs"] += 1
                        continue
                    W = s0 - sum(sv)
                    stat["cases"] += 1
                    # identity check via fiber decomposition
                    res, Dx, E1x = m12.fiber_dissect(E, e, n, g, a, b, z)
                    Wd = 0
                    for key, (base, fsum, fibers, t0) in res.items():
                        for (S, ft, gt, v) in fibers:
                            if bin(S).count("1") in (0, 3):
                                Wd += v
                    if Wd != W:
                        stat["identity_FAIL"] += 1
                        if len(bad) < 5:
                            bad.append(("ID", tuple(E), e, z, s0, sv, W, Wd))
                    else:
                        stat["identity_ok"] += 1
                    # K3
                    if W + max(sv) >= 0:
                        stat["K3_ok"] += 1
                    else:
                        stat["K3_FAIL"] += 1
                        if len(bad) < 5:
                            bad.append(("K3", tuple(E), e, z, s0, sv, W))
                    # corollary: s0 >= sum of two non-max pairs
                    sp = sorted(sv)
                    if s0 >= sp[0] + sp[1]:
                        stat["cor2_ok"] += 1
                    else:
                        stat["cor2_FAIL"] += 1
    print("== R1414 n7census (maxH=%d) ==" % maxH)
    for k in sorted(stat):
        print("   ", k, stat[k])
    for q in bad:
        print("   BAD:", q)
    return stat


def n10rand(trials=400, seed=1414):
    m10 = load("r1410", "research/r1410_verify_reduction.py")
    S0 = m10.S0
    n = 10
    g, a, b, y1, y2 = 9, 0, 1, 2, 3
    star = [(g, y1), (g, y2)]
    rnd = random.Random(seed)
    stat = Counter()
    bad = []
    for t in range(trials):
        z = rnd.choice([4, 5, 6, 7, 8])
        d = rnd.choice([3, 4, 5])
        pool = [v for v in range(9) if v != z]
        nbrs = rnd.sample(pool, d)
        D = [tuple(sorted((z, v))) for v in nbrs]
        used = set(D) | set(star)
        cand = [p for p in itertools.combinations(range(9), 2)
                if z not in p and p not in used]
        extra = rnd.sample(cand, min(rnd.randint(0, 3), len(cand)))
        E = D + extra + star
        cand_e = [p for p in itertools.combinations(range(n), 2)
                  if p not in set(E)]
        e = rnd.choice(cand_e)
        if z in e:
            stat["z_in_e_skip"] += 1
            continue
        E1 = [ee for ee in E if z not in ee]
        s0 = S0(E, e, n, g, a, b)
        if s0 is None:
            stat["nosplit"] += 1
            continue
        if d == 3:
            A3 = tuple(tuple(sorted(x)) for x in itertools.combinations(nbrs, 2))
            if any(xy in E1 or xy[::-1] in E1 for xy in A3):
                stat["d3_par"] += 1
                continue
            sv = [S0(E1 + [xy], e, n, g, a, b) for xy in A3]
            if None in sv:
                stat["d3_none"] += 1
                continue
            W = s0 - sum(sv)
            stat["d3_cases"] += 1
            if W + max(sv) >= 0:
                stat["d3_K3_ok"] += 1
            else:
                stat["d3_K3_FAIL"] += 1
                if len(bad) < 5:
                    bad.append(("K3", tuple(E), e, z, s0, sv, W))
        elif d == 4:
            q1, q2, q3, q4 = nbrs
            pairings = [((q1, q2), (q3, q4)), ((q1, q3), (q2, q4)),
                        ((q1, q4), (q2, q3))]
            pv = []
            ok = True
            for (A, B) in pairings:
                seg = [tuple(sorted(A)), tuple(sorted(B))]
                if any(xy in E1 or xy[::-1] in E1 for xy in seg):
                    ok = False
                    break
                v = S0(E1 + seg, e, n, g, a, b)
                if v is None:
                    ok = False
                    break
                pv.append(v)
            if not ok:
                stat["d4_par"] += 1
                continue
            sp = sorted(pv)
            stat["d4_cases"] += 1
            if s0 >= sp[0] + sp[1]:
                stat["d4_D2_ok"] += 1
            else:
                stat["d4_D2_FAIL"] += 1
                if len(bad) < 5:
                    bad.append(("D2", tuple(E), e, z, s0, pv))
        else:
            P = list(itertools.combinations(nbrs, 2))
            vals = []
            for F in itertools.combinations(P, 3):
                tri = (len(set(F[0]) & set(F[1])) > 0
                       and len(set(F[1]) & set(F[2])) > 0
                       and len(set(F[0]) & set(F[2])) > 0)
                if tri:
                    continue
                seg = [tuple(sorted(x)) for x in F]
                if any(xy in E1 or xy[::-1] in E1 for xy in seg):
                    continue
                v = S0(E1 + seg, e, n, g, a, b)
                if v is not None:
                    vals.append(v)
            if not vals:
                stat["d5_par"] += 1
                continue
            stat["d5_cases"] += 1
            if min(vals) <= s0:
                stat["d5_X1_ok"] += 1
            else:
                stat["d5_X1_FAIL"] += 1
                if len(bad) < 5:
                    bad.append(("X1", tuple(E), e, z, s0, vals))
            # single-edge deletion
            okd = False
            for ee in D:
                sdel = S0([x for x in E if x != ee], e, n, g, a, b)
                if sdel is not None and sdel <= s0:
                    okd = True
                    break
            if okd:
                stat["d5_del_ok"] += 1
            else:
                stat["d5_del_FAIL"] += 1
    print("== R1414 n10rand (trials=%d seed=%d) ==" % (trials, seed))
    for k in sorted(stat):
        print("   ", k, stat[k])
    for q in bad:
        print("   BAD:", q)
    return stat


if __name__ == "__main__":
    mode = sys.argv[1] if len(sys.argv) > 1 else "n7census"
    if mode == "n7census":
        mh = int(sys.argv[2]) if len(sys.argv) > 2 else 4
        n7census(mh)
    else:
        tr = int(sys.argv[2]) if len(sys.argv) > 2 else 400
        sd = int(sys.argv[3]) if len(sys.argv) > 3 else 1414
        n10rand(tr, sd)
