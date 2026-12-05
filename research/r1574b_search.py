#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""R1574b counterexample search (boundary-solver, independent).

Target: G with m = 2n-4, 3 terminals, Delta != 0, inside the "hard core" class
(2-connected, non-terminal min degree >= 3, no terminal-terminal edges) incl.
multigraphs (parallel edges) and structurally special families
(Y / multi-arm, K4 gluing, 2-cut gluing, cube Q3, theta+chords) for n <= 11.

All computations use research/r1574b_indep.py (own DSU/mask/DFS code).
"""
import itertools
import json
import os
import random
import sys
from collections import Counter

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from r1574b_indep import analyze_mask, analyze_dfs

RES = {}

# ------------------------------------------------------------------ helpers
def adj_multi(n, edges):
    adj = [[] for _ in range(n)]
    for i, (u, v) in enumerate(edges):
        adj[u].append((v, i))
        adj[v].append((u, i))
    return adj


def degs(n, edges):
    d = [0] * n
    for u, v in edges:
        d[u] += 1
        d[v] += 1
    return d


def connected(n, edges, skip=None, skipedge=None):
    seen = [False] * n
    if skip is not None:
        seen[skip] = True
    start = next((i for i in range(n) if not seen[i]), None)
    if start is None:
        return True
    seen[start] = True
    st = [start]
    adj = adj_multi(n, edges)
    while st:
        x = st.pop()
        for y, ei in adj[x]:
            if skipedge is not None and ei == skipedge:
                continue
            if not seen[y]:
                seen[y] = True
                st.append(y)
    return all(seen)


def two_connected(n, edges):
    """connected, n>=3, no cut vertex, no bridge (multigraph-safe)."""
    if n < 3 or not connected(n, edges):
        return False
    for v in range(n):
        if not connected(n, edges, skip=v):
            return False
    if len(edges) >= 1:
        for ei in range(len(edges)):
            if not connected(n, edges, skipedge=ei):
                return False
    return True


TERMS = (0, 1, 2)


def is_core(n, edges, terms=TERMS):
    if len(edges) != 2 * n - 4:
        return False
    tset = set(terms)
    for u, v in edges:
        if u in tset and v in tset:
            return False
    d = degs(n, edges)
    for v in range(n):
        if v in tset:
            if d[v] < 1:
                return False
        elif d[v] < 3:
            return False
    return two_connected(n, edges)


def delta_fast(n, edges):
    return analyze_dfs(n, edges)


# ------------------------------------------------------------------ random generators
def rand_core_simple(n, rng, tries=200):
    pairs = [(i, j) for i in range(n) for j in range(i + 1, n)]
    m = 2 * n - 4
    tset = set(TERMS)
    for _ in range(tries):
        # random spanning tree
        order = list(range(n))
        rng.shuffle(order)
        edges = []
        for k in range(1, n):
            u = order[k]
            v = order[rng.randrange(k)]
            edges.append((min(u, v), max(u, v)))
        deg = degs(n, edges)
        avail = set(pairs) - set(edges)
        # bias extra edges toward low-degree / non-terminal vertices
        for _ in range(m - (n - 1)):
            w = []
            for p in avail:
                a, b = p
                wa = 3.0 / (1 + deg[a]) if a not in tset else 0.4 / (1 + deg[a])
                wb = 3.0 / (1 + deg[b]) if b not in tset else 0.4 / (1 + deg[b])
                w.append((wa * wb, p))
            tot = sum(x for x, _ in w)
            r = rng.random() * tot
            acc = 0.0
            pick = w[-1][1]
            for x, p in w:
                acc += x
                if acc >= r:
                    pick = p
                    break
            edges.append(pick)
            avail.discard(pick)
            deg[pick[0]] += 1
            deg[pick[1]] += 1
        if is_core(n, edges):
            return edges
    return None


def rand_core_multi(n, rng, tries=300):
    """random multigraph core: generate simple core then duplicate/replace edges."""
    base = rand_core_simple(n, rng, tries)
    if base is None:
        return None
    tset = set(TERMS)
    for _ in range(tries):
        edges = list(base)
        deg = degs(n, edges)
        # duplicate a random edge -> +1,+1
        ei = rng.randrange(len(edges))
        u, v = edges[ei]
        du, dv = deg[u], deg[v]
        # remove one edge whose endpoints can afford it
        cand = [j for j, (x, y) in enumerate(edges)
                if j != ei and (x not in tset and deg[x] > 3 or x in tset and deg[x] > 1)
                and (y not in tset and deg[y] > 3 or y in tset and deg[y] > 1)]
        if not cand:
            continue
        j = rng.choice(cand)
        x, y = edges[j]
        new = [e for k, e in enumerate(edges) if k != j] + [(u, v)]
        if is_core(n, new):
            return new
        base = new if is_core(n, new) else base
    return None


# ------------------------------------------------------------------ structured families
def cube_terminals_all():
    """Q3: n=8, m=12 = 2n-4; all ordered terminal choices."""
    E = []
    for i in range(8):
        for b in range(3):
            j = i ^ (1 << b)
            if i < j:
                E.append((i, j))
    out = []
    for terms in itertools.permutations(range(8), 3):
        t = tuple(terms)
        edges = [(u, v) for u, v in E]
        # relabel so terminals are 0,1,2
        lab = {}
        for k, v in enumerate(t):
            lab[v] = k
        rest = [v for v in range(8) if v not in t]
        for k, v in enumerate(rest):
            lab[v] = 3 + k
        edges = sorted((lab[u], lab[v]) for u, v in edges)
        out.append(edges)
    return out


def y_family(n, rng=None):
    """Explicit Y/multi-arm constructions with m = 2n-4 and core conditions.
    Y: centre c with 3 arms of lengths L1,L2,L3 to the 3 terminals, plus extra
    edges closing internal arm vertices into a triangle (degree 3)."""
    out = []
    for L1 in (1, 2, 3):
        for L2 in (1, 2, 3):
            for L3 in (1, 2, 3):
                if L1 + L2 + L3 + 1 != n:
                    continue
                for centre in range(3, n):
                    # build
                    nxt = 3
                    edges = []
                    centre_v = centre
                    arms = []
                    for L in (L1, L2, L3):
                        if L == 1:
                            arms.append([centre_v])
                        else:
                            seq = [centre_v] + list(range(nxt, nxt + L - 1))
                            nxt += L - 1
                            arms.append(seq)
                    # terminals attach to last vertex of each arm (or centre)
                    term_of = [(0, arms[0]), (1, arms[1]), (2, arms[2])]
                    for t, seq in term_of:
                        edges.append((min(t, seq[-1]), max(t, seq[-1])))
                    # arm internal chain edges
                    for seq in arms:
                        for k in range(len(seq) - 1):
                            edges.append((min(seq[k], seq[k + 1]), max(seq[k], seq[k + 1])))
                    # dedupe
                    E = list(dict.fromkeys(edges))
                    if nxt != n or len(E) != n - 1:
                        continue
                    # extra edges to reach 2n-4: add chords closing degree-3
                    extra = 2 * n - 4 - len(E)
                    if extra < 0:
                        continue
                    cand = [(a, b) for a in range(n) for b in range(a + 1, n)
                            if (a, b) not in E]
                    # try all subsets of size extra (small)
                    for comb in itertools.combinations(cand, extra):
                        F = E + list(comb)
                        if is_core(n, F):
                            out.append(F)
    return out


def k4_gluing_family(n):
    """K4 on 4 non-terminals + terminals attached with m=2n-4; exhaustive over
    the terminal-incidence edges."""
    out = []
    if n < 7:
        return out
    N = n - 3                     # non-terminal vertices 3..n-1, K4 on 3..6
    k4 = (3, 4, 5, 6)
    E0 = [(a, b) for a, b in itertools.combinations(k4, 2)]
    rest = list(range(7, n))
    # need n-5 extra edges besides K4's 6: attach remaining vertices as tree
    # and terminals with 3 edges; total = 6 + (n-5) = n+1 ... need 2n-4
    base_edges = list(E0)
    # connect rest vertices in a path to k4 (tree-like, n-5 edges)
    prev = 3
    for v in rest:
        base_edges.append((min(prev, v), max(prev, v)))
        prev = v
    # terminals: 3 vertices 0,1,2, each needs >=1 edge; choose attachment sets
    tl = [(0, 1), (0, 2), (1, 2)]
    for t in range(3):
        base_edges.append(tl[t])
    used = len(base_edges)
    extra = 2 * n - 4 - used
    if extra < 0:
        return out
    cand = [(a, b) for a in range(n) for b in range(a + 1, n)
            if (a, b) not in base_edges and not (a < 3 and b < 3)]
    # cap the enumeration
    if len(cand) > 30 or extra > 4:
        return out
    for comb in itertools.combinations(cand, extra):
        F = base_edges + list(comb)
        if is_core(n, F):
            out.append(sorted(F))
    return out


def two_cut_family(n):
    """glue two cycles / two cubes along 2 vertices (2-cut cores)."""
    out = []
    if n < 6:
        return out
    # two C4 sharing 2 opposite vertices: n = 4+4-2 = 6, m = 8 = 2n-4
    if n == 6:
        E = [(0, 2), (2, 4), (4, 3), (3, 0), (0, 5), (5, 1), (1, 4)]
        # 7 edges; need 8; add one more
        for extra in [(2, 5), (1, 3), (1, 5), (2, 3), (0, 4)]:
            F = E + [extra]
            if is_core(n, F):
                out.append(sorted(F))
    if n == 7:
        # two C4 sharing 2 vertices + one pendant-to-terminal attachment etc.
        base = [(0, 2), (2, 4), (4, 3), (3, 0), (0, 5), (5, 6), (6, 4)]
        for extra in [(1, 2), (1, 3), (1, 5), (1, 6), (1, 4), (2, 6), (3, 5)]:
            F = base + [extra]
            if is_core(n, F):
                out.append(sorted(F))
    if n == 8:
        # two C4s sharing 2 vertices + 2 more vertices as arms
        base = [(0, 2), (2, 4), (4, 3), (3, 0), (0, 5), (5, 6), (6, 4), (3, 7), (7, 1)]
        # 9 edges, need 12
        cand = [(a, b) for a in range(8) for b in range(a + 1, 8)
                if (a, b) not in base and not (a < 3 and b < 3)]
        for comb in itertools.combinations(cand, 3):
            F = base + list(comb)
            if is_core(8, F):
                out.append(sorted(F))
    return out


# ------------------------------------------------------------------ modes
def mode_exhaustive(n, kind, limit=None):
    pairs = [(i, j) for i in range(n) for j in range(i + 1, n)]
    m = 2 * n - 4
    found = []
    nc = 0
    if kind == "simple":
        it = itertools.combinations(pairs, m)
    else:
        it = itertools.combinations_with_replacement(pairs, m)
    for E in it:
        if not is_core(n, list(E)):
            continue
        nc += 1
        r = analyze_dfs(n, list(E))
        if r["delta"] != 0:
            found.append((list(E), r["delta"]))
            print("COUNTEREXAMPLE", n, list(E), r["delta"], flush=True)
        if limit and nc >= limit:
            break
    return dict(n=n, kind=kind, cores=nc, counterexamples=found[:10],
                n_counter=len(found))


def main():
    random.seed(20251023)
    rng = random.Random(4242)
    mode = sys.argv[1] if len(sys.argv) > 1 else "all"
    res = {}

    if mode in ("all", "exh5"):
        print("== exhaustive n=5 simple + multi ==", flush=True)
        res["exh5_simple"] = mode_exhaustive(5, "simple")
        res["exh5_multi"] = mode_exhaustive(5, "multi")
        print(res["exh5_simple"], res["exh5_multi"], flush=True)

    if mode in ("all", "exh6"):
        print("== exhaustive n=6 multi ==", flush=True)
        res["exh6_multi"] = mode_exhaustive(6, "multi")
        print(res["exh6_multi"], flush=True)

    if mode in ("all", "exh7"):
        print("== exhaustive n=7 simple ==", flush=True)
        res["exh7_simple"] = mode_exhaustive(7, "simple")
        print(res["exh7_simple"], flush=True)

    if mode in ("all", "struct"):
        print("== structured families ==", flush=True)
        fam = {}
        # cube Q3 with all terminal choices
        q3 = cube_terminals_all()
        bad = 0
        deltas = []
        for E in q3:
            r = analyze_dfs(8, E)
            deltas.append(r["delta"])
            if r["delta"] != 0:
                bad += 1
        fam["cube_Q3_all_terminal_choices"] = dict(n=len(q3), nonzero=bad,
                                                   maxabs=max(abs(d) for d in deltas))
        print("Q3:", fam["cube_Q3_all_terminal_choices"], flush=True)
        for n in (6, 7, 8, 9, 10):
            ys = y_family(n)
            bad = []
            for E in ys:
                r = analyze_dfs(n, E)
                if r["delta"] != 0:
                    bad.append((E, r["delta"]))
            fam[f"Y_family_n{n}"] = dict(n_graphs=len(ys), nonzero=len(bad),
                                          examples=bad[:3])
            print(f"Y n={n}:", fam[f"Y_family_n{n}"], flush=True)
        for n in (7, 8, 9):
            ks = k4_gluing_family(n)
            bad = []
            for E in ks:
                r = analyze_dfs(n, E)
                if r["delta"] != 0:
                    bad.append((E, r["delta"]))
            fam[f"K4_gluing_n{n}"] = dict(n_graphs=len(ks), nonzero=len(bad),
                                           examples=bad[:3])
            print(f"K4 n={n}:", fam[f"K4_gluing_n{n}"], flush=True)
        for n in (6, 7, 8):
            ts = two_cut_family(n)
            bad = []
            for E in ts:
                r = analyze_dfs(n, E)
                if r["delta"] != 0:
                    bad.append((E, r["delta"]))
            fam[f"two_cut_n{n}"] = dict(n_graphs=len(ts), nonzero=len(bad),
                                         examples=bad[:3])
            print(f"2cut n={n}:", fam[f"two_cut_n{n}"], flush=True)
        res["structured"] = fam

    if mode in ("all", "rand"):
        print("== random cores n=8..11 ==", flush=True)
        fam = {}
        want = {8: 250, 9: 200, 10: 150, 11: 100}
        for n, k in want.items():
            got = 0
            bad = []
            tries = 0
            while got < k and tries < 60 * k:
                tries += 1
                E = rand_core_simple(n, rng)
                if E is None:
                    continue
                got += 1
                r = analyze_dfs(n, E)
                if r["delta"] != 0:
                    bad.append((E, r["delta"]))
                    print("COUNTEREXAMPLE simple", n, E, r["delta"], flush=True)
            fam[f"rand_core_simple_n{n}"] = dict(n_graphs=got, nonzero=len(bad),
                                                  examples=bad[:5], tries=tries)
            print(f"n={n}:", fam[f"rand_core_simple_n{n}"], flush=True)
        res["random_simple"] = fam

    if mode in ("all", "randmulti"):
        print("== random core MULTIgraphs n=7..11 ==", flush=True)
        fam = {}
        want = {7: 150, 8: 150, 9: 120, 10: 100, 11: 80}
        for n, k in want.items():
            got = 0
            bad = []
            tries = 0
            while got < k and tries < 80 * k:
                tries += 1
                E = rand_core_multi(n, rng)
                if E is None:
                    continue
                if len(set(E)) == len(E):
                    continue
                got += 1
                r = analyze_dfs(n, E)
                if r["delta"] != 0:
                    bad.append((E, r["delta"]))
                    print("COUNTEREXAMPLE multi", n, E, r["delta"], flush=True)
            fam[f"rand_core_multi_n{n}"] = dict(n_graphs=got, nonzero=len(bad),
                                                 examples=bad[:5], tries=tries)
            print(f"multi n={n}:", fam[f"rand_core_multi_n{n}"], flush=True)
        res["random_multi"] = fam

    p = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                     f"r1574b_search_{mode}.json")
    with open(p, "w", encoding="utf-8") as f:
        json.dump(res, f, indent=1)
    print("saved", p, flush=True)


if __name__ == "__main__":
    main()
