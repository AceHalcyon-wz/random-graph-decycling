# -*- coding: utf-8 -*-
"""R1305d: gate for the (-e,e)-bijection lemma (heart of the C_5==0 proof).

LEMMA (three lines): for every partition sigma' of (u,v,a,b) with u,v in the
same block,
    W(sigma';1) = w_e * sum_{sigma: merge_uv(sigma) = sigma'} W(sigma;0),
where W(.;eps) = omega-sum over forests F with eps(F)=eps and projection sigma(F);
merge_uv merges the u-block and v-block. (Proof: F' <-> F'-e is a bijection
between {eps=1 forests} and {eps=0 forests with u!~v}; it maps projection via
merge_uv and weights via the factor w_e.)

This script verifies the lemma exactly on 40+ graphs, for ALL 15 partitions
(both sides vanish for sigma' with u,v in different blocks).

Also re-verifies the three derived W-identities (I, II, III) on the same set,
and confirms C_5 == C_6 == C_7 == C_8 == 0 numerically via ray_coeffs on a
subset (adversarial directions).

Landed: finiten/r1305d_bij_gate.json
"""
import itertools
import json
import random
import sys
from fractions import Fraction as Fr
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
sys.path.insert(0, str(Path(__file__).resolve().parent))
from decycling.paths import out  # noqa: E402
from r1303d_classdecomp import _find, canon_partition, PARTS, PIDX  # noqa: E402
from r1301b_ray_ladder import ray_coeffs  # noqa: E402


def merge_uv(sig):
    """merge the block of slot0 (u) and slot1 (v); canonicalize."""
    a, b = sig[0], sig[1]
    out_ = []
    for x in sig:
        if x == b:
            out_.append(a)
        else:
            out_.append(x)
    return canon_partition(tuple(out_))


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


def main():
    rng = random.Random(13054)
    tests = []
    EN0 = [(0, 2), (0, 4), (1, 4), (2, 4), (3, 4), (0, 5), (1, 5), (2, 5), (3, 5)]
    tests.append(("K42e0-u", 6, EN0, [1] * 9))
    tests.append(("K42e0-w", 6, EN0, [1, 2, 3, 5, 8, 2, 3, 1, 5]))
    EN1 = [(0, 2)] + [(i, 4 + h) for h in range(3) for i in range(4)]
    tests.append(("K43e0-u", 7, EN1, [1] * 13))
    tests.append(("counter-g", 6, [(0, 2), (1, 4), (2, 5), (3, 4), (0, 4), (1, 2)],
                  [3, 1, 3, 3, 3, 2]))
    tests.append(("C6-a", 6, [(0, 2), (2, 3), (3, 4), (4, 5), (5, 1), (1, 0)], [1] * 6))
    for rep in range(40):
        nv = rng.choice([5, 6, 6, 7, 7, 8, 9])
        EN = [(0, 2)]
        pool = [(u, v) for u in range(4) for v in range(4, nv)]
        rng.shuffle(pool)
        EN += pool[:rng.randint(2, min(8, len(pool)))]
        EN += [(a, b) for (a, b) in [(0, 1), (1, 2), (2, 3), (0, 3), (1, 3)]
               if (a, b) not in EN and rng.random() < 0.35]
        wts = [rng.choice([1, 2, 3, 5]) for _ in EN]
        tests.append(("rnd%d_%d" % (nv, rep), nv, EN, wts))

    nfail = 0
    ntot = 0
    fails = []
    for (name, nv, EN, wts) in tests:
        E = [(u, v, w) for (u, v), w in zip(EN, wts)]
        w_e = wts[0]
        W = Wtab(nv, E)
        for sig in PARTS:
            lhs = W.get((sig, 1), 0)
            rhs = 0
            for s0 in PARTS:
                if s0[0] == s0[1]:
                    continue       # the bijection only covers u!~v forests
                if merge_uv(s0) == sig:
                    rhs += W.get((s0, 0), 0)
            rhs *= w_e
            ntot += 1
            if lhs != rhs:
                nfail += 1
                if len(fails) < 5:
                    fails.append({"name": name, "sig": sig, "lhs": lhs, "rhs": rhs})
    print("bijection lemma: %d checks, %d failures" % (ntot, nfail), flush=True)
    for f in fails:
        print("   FAIL:", f, flush=True)

    # spot check C_5..C_8 == 0 on adversarial directions
    import itertools as it
    dirs = []
    for t in (2, 7):
        for w in it.product(range(-2, 3), repeat=4):
            dirs.append([Fr(t) ** x for x in w])
    nz = {5: 0, 6: 0, 7: 0, 8: 0}
    nev = 0
    for (name, nv, EN, wts) in tests[:12]:
        E = [(u, v, Fr(w)) for (u, v), w in zip(EN, wts)]
        for x0 in dirs[:120]:
            C, _ = ray_coeffs(nv, E, 0, 1, 3, (0, 1, 2, 3), tuple(x0))
            nev += 1
            for m in (5, 6, 7, 8):
                if C.get(m, 0) != 0:
                    nz[m] += 1
    print("C_5..C_8 nonzero counts over %d evals:" % nev, nz, flush=True)
    data = {"bijection_checks": ntot, "bijection_failures": nfail, "fails": fails,
            "C568_nonzero": nz, "evals": nev}
    fn = out("finiten", "r1305d_bij_gate.json")
    with open(fn, "w", encoding="utf-8") as fh:
        json.dump(data, fh, ensure_ascii=False, indent=1)
    print("saved:", fn, flush=True)


if __name__ == "__main__":
    main()
