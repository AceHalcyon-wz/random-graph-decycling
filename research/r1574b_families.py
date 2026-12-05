#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""R1574b structured-family counterexample search (boundary-solver).

Families (all at the boundary m = 2n-4, 3 terminals = 0,1,2, n <= 11):
  Y / multi-arm      : degree-3 centre with 3 arms to the terminals + random chords
  K4 gluing          : K4 block (4 vertices, deg 3) + random completion
  theta / K_{2,3}    : two hubs joined by 3 length-2 arms + random completion
  2-cut gluing       : two K_{2,3} pieces glued along 2 vertices (no shared edge)
  cubic n=8          : random 3-regular graphs on 8 vertices (Q3 and friends)
  parallel edges     : multigraphs from simple cores by edge-duplicate + edge-delete
Every candidate is filtered by is_core() (2-connected, non-terminal deg>=3,
no t-t edges, m=2n-4) and then analysed with the independent engine.
"""
import itertools
import json
import os
import random
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from r1574b_search import (adj_multi, degs, is_core, two_connected, rand_core_simple,
                           rand_core_multi)
from r1574b_indep import analyze_dfs

TERMS = (0, 1, 2)
RES = {}


def random_completion(n, fixed, rng, tries=500, need_min_deg=None):
    m = 2 * n - 4
    base = [tuple(sorted(e)) for e in fixed]
    if len(set(base)) != len(base) or any(u == v for u, v in base):
        return None
    need = m - len(base)
    if need < 0:
        return None
    pairs = [(i, j) for i in range(n) for j in range(i + 1, n)
             if not (i in TERMS and j in TERMS)]
    for _ in range(tries):
        E = list(base)
        eset = set(E)
        deg = degs(n, E)
        avail = [p for p in pairs if p not in eset]
        ok = True
        for _ in range(need):
            if not avail:
                ok = False
                break
            w = []
            for p in avail:
                a, b = p
                w.append((4.0 / (1 + deg[a]) + 4.0 / (1 + deg[b]) + 0.05, p))
            tot = sum(x for x, _ in w)
            r = rng.random() * tot
            acc = 0.0
            pick = avail[-1]
            for x, p in w:
                acc += x
                if acc >= r:
                    pick = p
                    break
            E.append(pick)
            avail.remove(pick)
            deg[pick[0]] += 1
            deg[pick[1]] += 1
        if ok and is_core(n, E):
            return E
    return None


def run_family(name, gen, rng, k=60, n=None):
    seen = set()
    got = 0
    bad = []
    tries = 0
    while got < k and tries < 40 * k:
        tries += 1
        E = gen()
        if E is None:
            continue
        key = tuple(sorted(E))
        if key in seen:
            continue
        seen.add(key)
        got += 1
        r = analyze_dfs(n, list(E))
        if r["delta"] != 0:
            bad.append((list(E), r["delta"]))
            print("COUNTEREXAMPLE", name, n, list(E), r["delta"], flush=True)
    RES[name] = dict(n=n, n_graphs=got, nonzero=len(bad), examples=bad[:5],
                     tries=tries)
    print(name, n, "graphs", got, "nonzero", len(bad), flush=True)
    return got


# ---------------------------------------------------------------- generators
def mk_Y(n, rng):
    # centre c=3, arm A: 0 - c ; arm B: 1 - c ; arm C: 2 - 4 - c  (needs n>=5)
    if n < 5:
        return None
    fixed = [(0, 3), (1, 3), (3, 4), (4, 2)]
    return random_completion(n, fixed, rng)


def mk_Y2(n, rng):
    # longer multi-arm: 0 - 3, 1 - 5 - 3, 2 - 6 - 4 - 3 (n >= 7)
    if n < 7:
        return None
    fixed = [(0, 3), (1, 5), (5, 3), (2, 6), (6, 4), (4, 3)]
    return random_completion(n, fixed, rng)


def mk_K4(n, rng):
    if n < 7:
        return None
    fixed = list(itertools.combinations((3, 4, 5, 6), 2))
    return random_completion(n, fixed, rng)


def mk_theta(n, rng):
    # K_{2,3}: hubs 3,4 ; middle 0,1,2
    if n < 7:
        return None
    fixed = [(3, 0), (4, 0), (3, 1), (4, 1), (3, 2), (4, 2)]
    return random_completion(n, fixed, rng)


def mk_2cut(n, rng):
    """two K_{2,3} glued along 2 vertices (no shared edge); n=8 exact + completion"""
    if n != 8:
        return None
    # piece1: hubs 3,4 ; middles 0,1,2 ; piece2: hubs 5,6 ; middles 2,4,7
    fixed = [(3, 0), (4, 0), (3, 1), (4, 1), (3, 2), (4, 2),
             (5, 2), (6, 2), (5, 4), (6, 4), (5, 7), (6, 7)]
    return fixed if is_core(8, fixed) else None


def mk_k4_theta(n, rng):
    """K4 glued to a theta-ish block along 2 vertices (2-cut, n>=8)."""
    if n < 8:
        return None
    k4 = list(itertools.combinations((3, 4, 5, 6), 2))
    fixed = k4 + [(4, 7), (6, 7), (4, 0), (6, 1), (7, 2)]
    return random_completion(n, fixed, rng)


def rand_cubic8(rng, tries=2000):
    """random simple 3-regular graph on 8 vertices"""
    for _ in range(tries):
        stubs = [v for v in range(8) for _ in range(3)]
        rng.shuffle(stubs)
        E = []
        good = True
        seen = set()
        for i in range(0, len(stubs), 2):
            u, v = stubs[i], stubs[i + 1]
            if u == v:
                good = False
                break
            p = (min(u, v), max(u, v))
            if p in seen:
                good = False
                break
            seen.add(p)
            E.append(p)
        if good:
            return E
    return None


def mk_parallel(n, rng):
    return rand_core_multi(n, rng)


# ---------------------------------------------------------------- driver
def main():
    rng = random.Random(90210)
    mode = sys.argv[1] if len(sys.argv) > 1 else "all"

    if mode in ("all", "y"):
        for n in (5, 6, 7, 8, 9, 10, 11):
            run_family("Y", lambda: mk_Y(n, rng), rng, k=40, n=n)
        for n in (7, 8, 9, 10, 11):
            run_family("Y2", lambda: mk_Y2(n, rng), rng, k=40, n=n)

    if mode in ("all", "k4"):
        for n in (7, 8, 9, 10, 11):
            run_family("K4", lambda: mk_K4(n, rng), rng, k=40, n=n)
        for n in (8, 9, 10, 11):
            run_family("K4theta", lambda: mk_k4_theta(n, rng), rng, k=40, n=n)

    if mode in ("all", "theta"):
        for n in (7, 8, 9, 10, 11):
            run_family("thetaK23", lambda: mk_theta(n, rng), rng, k=40, n=n)
        run_family("2cut8", lambda: mk_2cut(8, rng), rng, k=40, n=8)

    if mode in ("all", "cubic"):
        seen = set()
        got = 0
        bad = []
        tries = 0
        while got < 120 and tries < 4000:
            tries += 1
            E = rand_cubic8(rng)
            if E is None:
                continue
            key = tuple(sorted(E))
            if key in seen:
                continue
            seen.add(key)
            # all ordered terminal choices with no t-t edge
            for terms in itertools.permutations(range(8), 3):
                t = tuple(terms)
                if any(u in t and v in t for u, v in E):
                    continue
                # relabel terminals to 0,1,2
                lab = {v: k for k, v in enumerate(t)}
                rest = [v for v in range(8) if v not in t]
                for k, v in enumerate(rest):
                    lab[v] = 3 + k
                F = sorted((lab[u], lab[v]) for u, v in E)
                if not is_core(8, F):
                    continue
                r = analyze_dfs(8, F)
                if r["delta"] != 0:
                    bad.append((F, r["delta"]))
                    print("COUNTEREXAMPLE cubic8", F, r["delta"], flush=True)
            got += 1
        RES["cubic8"] = dict(n=8, graphs=got, nonzero=len(bad), examples=bad[:5])
        print("cubic8", got, "graphs nonzero", len(bad), flush=True)

    if mode in ("all", "multi"):
        for n in (7, 8, 9, 10, 11):
            run_family("parallel", lambda: mk_parallel(n, rng), rng, k=40, n=n)

    p = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                     f"r1574b_families_{mode}.json")
    with open(p, "w", encoding="utf-8") as f:
        json.dump(RES, f, indent=1)
    print("saved", p, flush=True)


if __name__ == "__main__":
    main()
