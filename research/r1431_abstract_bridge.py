# -*- coding: utf-8 -*-
"""
R1431 -- bridge: abstract partition check (R1430) vs CONCRETE census (r1420).

For every partition pi of the 7 labels {g,a,b,u,v,y1,y2}:
  * build a concrete simple graph N realizing pi:
      - labels g=0, a=1, b=2, u=3, v=4, y1=5, y2=6; aux vertices 7.. as needed
      - S = union of spanning trees inside each block (avoiding the direct
        edges (g,y1),(g,y2),(u,v) by inserting aux vertices when needed)
  * run the concrete bucket machinery (r1420.compute) with H = S,
    star = [(g,y1),(g,y2)], ghost e = (u,v); bucket nu2 = all-2 over S.
  * compare with the abstract base from R1430's cell_value.

This validates the abstract reduction on concrete machine ground.

Usage: python research/r1431_abstract_bridge.py
"""
import sys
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


def partitions(n):
    a = [0] * n

    def rec(i, mx):
        if i == n:
            yield tuple(a)
            return
        for c in range(mx + 2):
            a[i] = c
            yield from rec(i + 1, max(mx, c))
    yield from rec(0, -1)


def build_realization(pi):
    """Return (n, S_edges, aux_count) realizing partition pi on labels 0..6."""
    labels = [0, 1, 2, 3, 4, 5, 6]          # g,a,b,u,v,y1,y2
    blocks = {}
    for lab, c in zip(labels, pi):
        blocks.setdefault(c, []).append(lab)
    forbid = {frozenset((0, 5)), frozenset((0, 6)), frozenset((3, 4))}
    S = []
    nxt = [7]                                # next aux vertex id

    def aux():
        x = nxt[0]
        nxt[0] += 1
        return x

    for c, mem in blocks.items():
        if len(mem) < 2:
            continue
        # try to realize block connectivity with a path/tree over mem,
        # avoiding forbidden direct edges by inserting aux vertices.
        # simple strategy: hamiltonian path over mem with replacements
        order = mem[:]
        # iterate: connect consecutive; if edge forbidden, insert aux chain
        for i in range(len(order) - 1):
            x, y = order[i], order[i + 1]
            if frozenset((x, y)) in forbid:
                z = aux()
                S.append(tuple(sorted((x, z))))
                S.append(tuple(sorted((z, y))))
            else:
                S.append(tuple(sorted((x, y))))
    # also handle the special case: block = {u,v} exactly -> path u-aux-v
    # (already covered by the loop above)
    return nxt[0], S


def main():
    m10 = load("r1410", "research/r1410_verify_reduction.py")
    m20 = load("r1420", "research/r1420_bucket_fill_reduction.py")
    m30 = load("r1430", "research/r1430_abstract_base.py")
    stat = Counter()
    mismatches = []
    for pi in partitions(7):
        n, S = build_realization(pi)
        g, a, b, u, v, y1, y2 = 0, 1, 2, 3, 4, 5, 6
        star = [(g, y1), (g, y2)]
        e = (u, v)
        # concrete bucket at all-2 over S
        H = [tuple(x) for x in S]
        bynu = m20.compute(m10, n, H, e, g, a, b, star)
        nu2 = tuple([2] * len(H))
        c_concrete = bynu.get(nu2, 0)
        # abstract base
        vals = {}
        for A in [(0, 1), (), (0,), (1,)]:
            r = m30.cell_value(pi, A)
            vals[A] = None if r is None else r[0]
        base = sum(v for v in vals.values() if v is not None)
        stat["cases"] += 1
        if c_concrete == base:
            stat["match_ok"] += 1
        else:
            stat["match_FAIL"] += 1
            mismatches.append((pi, c_concrete, base, n, H))
    print("== R1431 abstract-concrete bridge ==")
    for kk in sorted(stat):
        print("   ", kk, stat[kk])
    for x in mismatches[:8]:
        print("   MISMATCH pi=%s concrete=%s abstract=%s n=%s H=%s"
              % (x[0], x[1], x[2], x[3], x[4]))
    # also report n distribution (aux usage)
    ns = Counter()
    for pi in partitions(7):
        n, S = build_realization(pi)
        ns[n] += 1
    print("   n-distribution:", dict(sorted(ns.items())))


if __name__ == "__main__":
    main()
