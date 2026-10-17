# -*- coding: utf-8 -*-
"""R1304: adversarial x0 scan for the t-coefficients C_m (m=1..4, four-point T).

Question (decisive): does there exist (graph, weights, direction x0) with
C_m(x0) > 0 for m = 3 or 4?  (If yes: R1297-A' as stated -- C_m <= 0 for all
directions -- is FALSE for m>=3.)

C_m(x0) = [t^m] X(N + z-star_{uvab}(t*x0)) computed exactly (r1301b ray_coeffs).

Scan: K_{4,2}+e0, K_{4,3}+e0, random n=6..7 nets; many weight families;
directions x0 include random (log-uniform), integer, and ADVERSARIAL extreme
families: x0 = (t^{w_u}, t^{w_v}, t^{w_a}, t^{w_b}) with t in {2,10,100} and
w in {-3..3}^4 (all 2401 combos on a subset), plus two-heavy-direction grids.

Landed: finiten/r1304_c3_scan.json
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
from r1301b_ray_ladder import ray_coeffs  # noqa: E402


def main():
    rng = random.Random(13040)
    tests = []
    EN0 = [(0, 2), (0, 4), (1, 4), (2, 4), (3, 4), (0, 5), (1, 5), (2, 5), (3, 5)]
    tests.append((6, EN0, [1] * len(EN0)))
    tests.append((6, EN0, [1, 2, 3, 5, 8, 2, 3, 1, 5]))
    EN1 = [(0, 2)] + [(i, 4 + h) for h in range(3) for i in range(4)]
    tests.append((7, EN1, [1] * len(EN1)))
    for rep in range(4):
        nv = rng.choice([6, 7])
        EN = [(0, 2)]
        pool = [(u, v) for u in range(4) for v in range(4, nv)]
        rng.shuffle(pool)
        EN += pool[:rng.randint(3, 6)]
        EN += [(a, b) for (a, b) in [(0, 1), (1, 2), (2, 3), (0, 3)] if rng.random() < 0.4]
        wts = [rng.choice([1, 2, 3]) for _ in EN]
        tests.append((nv, EN, wts))

    dirs = []
    # random log-uniform directions
    for _ in range(10):
        dirs.append([Fr(rng.randint(1, 40), rng.randint(1, 40)) for _ in range(4)])
    # adversarial power directions
    for t in (2, 10, 100):
        for wvec in itertools.product(range(-2, 3), repeat=4):
            dirs.append([Fr(t) ** w for w in wvec])
    # one-heavy grids
    for i in range(4):
        for big in (100, 10000):
            v = [1, 1, 1, 1]
            v[i] = big
            dirs.append([Fr(x) for x in v])
            v2 = [1, 1, 1, 1]
            v2[i] = Fr(1, big)
            dirs.append([Fr(x) for x in v2])

    stats = {"n": 0, "pos": {}, "worst": {}}
    for m in (1, 2, 3, 4):
        stats["pos"][str(m)] = 0
        stats["worst"][str(m)] = None
    for (nv, EN, wts) in tests:
        E = [(u, v, Fr(w)) for (u, v), w in zip(EN, wts)]
        for x0 in dirs:
            C, _ = ray_coeffs(nv, E, 0, 1, 3, (0, 1, 2, 3), tuple(x0))
            for m in (1, 2, 3, 4):
                cm = C.get(m, 0)
                stats["n"] += 1
                if cm > 0:
                    stats["pos"][str(m)] += 1
                    if stats["worst"][str(m)] is None:
                        stats["worst"][str(m)] = {
                            "nv": nv, "EN": EN, "wts": wts, "x0": [str(x) for x in x0],
                            "C_m": str(cm), "m": m}
                        print("POSITIVE FOUND m=%d: C_m=%s" % (m, cm), flush=True)
                        print("   graph:", EN, wts, flush=True)
                        print("   x0:", [str(x) for x in x0], flush=True)
    print("total evals:", stats["n"], flush=True)
    for m in (1, 2, 3, 4):
        print("m=%d positive cases: %d" % (m, stats["pos"][str(m)]), flush=True)
    fn = out("finiten", "r1304_c3_scan.json")
    with open(fn, "w", encoding="utf-8") as fh:
        json.dump(stats, fh, ensure_ascii=False, indent=1)
    print("saved:", fn, flush=True)


if __name__ == "__main__":
    main()
