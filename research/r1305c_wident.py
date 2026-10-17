# -*- coding: utf-8 -*-
"""R1305c: universality test of the three W-identities behind C_5 == 0.

The 8 activatable m=5 class-pairs reduce (exponent-by-exponent) to:

 (I)   W(0012;1)*[W(0102;0)+W(0112;0)+W(0122;0)] = W(0123;0)*[W(0001;1)+W(0011;1)]
 (II)  W(0012;1)*W(0122;0) = W(0011;1)*W(0123;0)
 (III) W(0012;1)*[W(0120;0)+W(0121;0)+W(0122;0)] = W(0123;0)*[W(0010;1)+W(0011;1)]

Notation: W(s1;eps) = sum of omega over forests F with eps(F)=eps and projection
partition sigma(F) = given 4-tuple (slots u,v,a,b); pairs like (0012) mean
canonical partitions. eps=1 partitions listed must have u~v (they do).

Test over 40+ graphs of varied structure; any failure is a counterexample
(and would sink the "C_5 == 0 for all graphs" claim).

Landed: finiten/r1305c_wident.json
"""
import json
import random
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
sys.path.insert(0, str(Path(__file__).resolve().parent))
from decycling.paths import out  # noqa: E402
from r1303d_classdecomp import _find, canon_partition, PARTS, PIDX  # noqa: E402


def Wtab(nv, E):
    W = {}
    for mask in range(1 << len(E)):
        par = list(range(nv))
        ok = True
        w = 1
        for i in range(len(E)):
            if mask >> i & 1:
                u, v, ww = E[i]
                ru, rv = _find(par, u), _find(par, v)
                if ru == rv:
                    ok = False
                    break
                par[ru] = rv
                w *= ww
        if not ok:
            continue
        eps = (mask >> 0) & 1
        lab = canon_partition((_find(par, 0), _find(par, 2),
                               _find(par, 1), _find(par, 3)))
        W[(lab, eps)] = W.get((lab, eps), 0) + w
    return W


def getW(W, lab, eps):
    return W.get((lab, eps), 0)


def main():
    rng = random.Random(13053)
    tests = []
    EN0 = [(0, 2), (0, 4), (1, 4), (2, 4), (3, 4), (0, 5), (1, 5), (2, 5), (3, 5)]
    tests.append(("K42e0-u", 6, EN0, [1] * 9))
    tests.append(("K42e0-w", 6, EN0, [1, 2, 3, 5, 8, 2, 3, 1, 5]))
    EN1 = [(0, 2)] + [(i, 4 + h) for h in range(3) for i in range(4)]
    tests.append(("K43e0-u", 7, EN1, [1] * 13))
    tests.append(("counter-g", 6, [(0, 2), (1, 4), (2, 5), (3, 4), (0, 4), (1, 2)],
                  [3, 1, 3, 3, 3, 2]))
    # K5-based, C5-based, path-based small structures on vertices {0..3}+extra
    tests.append(("K4+e04", 5, [(0, 2), (0, 4), (1, 4), (2, 4), (3, 4)], [1] * 5))
    tests.append(("C6-a", 6, [(0, 2), (2, 3), (3, 4), (4, 5), (5, 1), (1, 0)], [1] * 6))
    tests.append(("double-K4", 7, [(0, 2), (0, 4), (1, 4), (2, 4), (3, 4),
                                   (0, 5), (1, 5), (2, 5), (3, 5), (4, 6), (5, 6)],
                  [1] * 11))
    for rep in range(40):
        nv = rng.choice([5, 6, 6, 7, 7, 8, 9])
        EN = [(0, 2)]
        pool = [(u, v) for u in range(4) for v in range(4, nv)]
        rng.shuffle(pool)
        EN += pool[:rng.randint(2, min(8, len(pool)))]
        EN += [(a, b) for (a, b) in [(0, 1), (1, 2), (2, 3), (0, 3), (1, 3), (0, 2)]
               if (a, b) not in EN and rng.random() < 0.35]
        wts = [rng.choice([1, 2, 3, 5, 8]) for _ in EN]
        tests.append(("rnd%d_%d" % (nv, rep), nv, EN, wts))

    fails = {"I": [], "II": [], "III": []}
    npos = {"I": 0, "II": 0, "III": 0}
    ntot = 0
    for (name, nv, EN, wts) in tests:
        E = [(u, v, w) for (u, v), w in zip(EN, wts)]
        W = Wtab(nv, E)
        W0012_1 = getW(W, (0, 0, 1, 2), 1)
        W0011_1 = getW(W, (0, 0, 1, 1), 1)
        W0001_1 = getW(W, (0, 0, 0, 1), 1)
        W0010_1 = getW(W, (0, 0, 1, 0), 1)
        W0123_0 = getW(W, (0, 1, 2, 3), 0)
        W0122_0 = getW(W, (0, 1, 2, 2), 0)
        W0102_0 = getW(W, (0, 1, 0, 2), 0)
        W0112_0 = getW(W, (0, 1, 1, 2), 0)
        W0120_0 = getW(W, (0, 1, 2, 0), 0)
        W0121_0 = getW(W, (0, 1, 2, 1), 0)
        ntot += 1
        I_l = W0012_1 * (W0102_0 + W0112_0 + W0122_0)
        I_r = W0123_0 * (W0001_1 + W0011_1)
        II_l = W0012_1 * W0122_0
        II_r = W0011_1 * W0123_0
        III_l = W0012_1 * (W0120_0 + W0121_0 + W0122_0)
        III_r = W0123_0 * (W0010_1 + W0011_1)
        if I_l != I_r:
            fails["I"].append({"name": name, "l": I_l, "r": I_r, "EN": EN, "wts": wts})
        if II_l != II_r:
            fails["II"].append({"name": name, "l": II_l, "r": II_r, "EN": EN, "wts": wts})
        if III_l != III_r:
            fails["III"].append({"name": name, "l": III_l, "r": III_r, "EN": EN, "wts": wts})
    print("graphs tested:", ntot, flush=True)
    for k in ("I", "II", "III"):
        print("identity %s: failures %d" % (k, len(fails[k])), flush=True)
        for f in fails[k][:3]:
            print("   FAIL:", json.dumps(f, default=str)[:300], flush=True)
    fn = out("finiten", "r1305c_wident.json")
    with open(fn, "w", encoding="utf-8") as fh:
        json.dump({"ntot": ntot, "fails": {k: v[:10] for k, v in fails.items()}},
                  fh, ensure_ascii=False, indent=1, default=str)
    print("saved:", fn, flush=True)


if __name__ == "__main__":
    main()
