# -*- coding: utf-8 -*-
"""
R1436 -- random-domain verification of the single-step fill inequality
Delta(mu) = A10 + A01 - A11 >= 0, for random larger configurations.

For random n in [8..12], random H (|H| in [4..8], avoiding g), random ghost
e (non-edge), random j in H: for every (jj, mu) context compute
  A10 = sum_{(aj,bj)=(1,0)} V,  A01 = sum_{(0,1)} V,
  A11 = sum_{(1,1)} V,          A00 = sum_{(0,0)} V
and check Delta >= 0, also record min Delta, distribution and the relation
Delta vs A00.

Usage: python research/r1436_delta_random.py [trials] [seed] [nmax]
"""
import sys
import random
import itertools
from collections import Counter

sys.path.insert(0, ".")
sys.path.insert(0, "..")
import importlib.util


def load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def main(trials=40, seed=1436, nmax=12):
    m = load("r1371", "research/r1371_case1_kernel.py")
    rnd = random.Random(seed)
    stat = Counter()
    minD = 10 ** 9
    nearid = Counter()
    for t in range(trials):
        n = rnd.randint(8, nmax)
        g, a, b, y1, y2 = n - 1, 0, 1, 2, 3
        star = [(g, y1), (g, y2)]
        allpairs = [p for p in itertools.combinations(range(n), 2)
                    if g not in p]
        rnd.shuffle(allpairs)
        H = allpairs[:rnd.randint(4, min(8, len(allpairs)))]
        cands = [p for p in itertools.combinations(range(n), 2)
                 if p not in set(H) | set(star)]
        if not cands:
            continue
        e = rnd.choice(cands)
        try:
            entries, edges, mk = m.build_case1(n, H, g, a, b, y1, y2, e)
        except Exception as exc:  # noqa: BLE001
            stat["build_skip"] += 1
            print("build_skip", n, exc)
            continue
        k = len(H)
        for jj in range(k):
            A = {}
            for (nuH, mf, mg, V) in entries:
                aj = (mf >> jj) & 1
                bj = (mg >> jj) & 1
                mu = tuple(nuH[i] for i in range(k) if i != jj)
                A.setdefault(mu, {}).setdefault((aj, bj), []).append(V)
            for mu, cls in A.items():
                a10 = sum(cls.get((1, 0), []))
                a01 = sum(cls.get((0, 1), []))
                a11 = sum(cls.get((1, 1), []))
                a00 = sum(cls.get((0, 0), []))
                D = a10 + a01 - a11
                stat["contexts"] += 1
                if D < 0:
                    stat["DELTA_NEG"] += 1
                    print("DELTA<0!", n, H, e, jj, mu, D)
                if D < minD:
                    minD = D
                if D == a00:
                    nearid["eq"] += 1
                elif D > a00:
                    nearid["gt"] += 1
                else:
                    nearid["lt"] += 1
        stat["configs"] += 1
    print("== R1436 fill-step random verification ==")
    for kk in sorted(stat):
        print("   ", kk, stat[kk])
    print("   min Delta:", minD)
    print("   Delta vs A00:", dict(nearid))


if __name__ == "__main__":
    tr = int(sys.argv[1]) if len(sys.argv) > 1 else 40
    sd = int(sys.argv[2]) if len(sys.argv) > 2 else 1436
    nm = int(sys.argv[3]) if len(sys.argv) > 3 else 12
    main(tr, sd, nm)
