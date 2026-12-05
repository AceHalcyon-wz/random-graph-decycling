#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""r1511verify_engine.py -- INDEPENDENT from-scratch verification engine for the
R1511 three-terminal signed bucket functional S(U;g,a,b) and its four exact
identities (I1)-(I4).

Independence statement
----------------------
This file was written from the definitions only.  It imports NOTHING from
``research/r1510*.py`` or ``research/r1511*.py`` and re-uses none of their code.
Only the Python standard library and ``networkx`` (for ``graph_atlas_g``) are used.

Definitions implemented (verbatim from the task)
------------------------------------------------
* ``U`` : loopless multigraph (parallel edges allowed), vertex set ``V(U)``.
* legal 2-colouring: an ordered partition ``(A, B)`` of the edge set such that
  both ``A`` and ``B`` are forests.  The ``m`` edge copies are distinct
  elements (a standard edge colouring of a multigraph is a map
  ``E -> {A,B}``, hence ``2^m`` colourings); a forest contains at most one copy
  of any pair because two parallel edges form a 2-cycle.  The ``conventions``
  section of the JSON documents this choice and gives the exact example that
  rejects the alternative "unlabelled multiset division" count.
* type of a forest on the terminal set ``{g,a,b}`` = the connected partition:
    S  : all three separated
    T1 : {g,a} connected (b separate)
    T2 : {g,b} connected (a separate)
    P  : {a,b} connected (g separate)
    I  : all three in one component
* ``eta(tA,tB) = 1[tA=S]1[tB=I] - 1[tA=T1]1[tB=T2] - 1[tA=P](1-1[tB=I])``
* ``S(U;g,a,b) = sum over legal 2-colourings (A,B) of eta(type(A), type(B))``
* ``c_XY`` (ordered) = number of legal 2-colourings with (type(A),type(B))=(X,Y).

Identities checked (exact integer equality, zero tolerance)
-----------------------------------------------------------
  (I1) ``S(U+{g,a}; g,a,b) == 0``
  (I2) ``S(U+{a,b}; g,a,b) == S(U;g,a,b) + Delta_ab(U)`` with
       ``Delta_ab = -c_SS - c_SP - c_SI + c_T1T2 + c_PT1 + c_PT2 + c_PP``
       (bucket table ``c`` of ``U`` under the ``(g,a,b)`` labelling)
  (I3) ``S(U;g,a,b) == c_SI - c_T1T2 - c_PS - c_PT1 - c_PT2 - c_PP``
  (I4) three ordered variants, ``c`` always the ``(g,a,b)`` bucket table:
       ``Vg := c_SI - c_T1T2 - c_PS - c_PT1 - c_PT2 - c_PP``          == S(U;g,a,b)
       ``Va := c_SI - c_T1P - c_T2S - c_T1T2 - c_T2P - c_T2T2``         == S(U;a,g,b)
       ``Vb := c_SI - c_T2P - c_T1S - c_T1T2 - c_T1P - c_T1T1``         == S(U;b,g,a)

Core exact enumerator (primary): deterministic DP
-------------------------------------------------
Forward dynamic program over the edge multiset.  A state is a pair
``(partition of V induced by forest A, partition of V induced by forest B)``.
Adding an edge ``(u,v)`` to one of the two colours is legal iff ``u`` and ``v``
lie in different components of that colour (otherwise it closes a cycle);
the two components are then merged.  Counts are exact Python integers.  The DP
is *terminal free*: one run yields the joint terminal-partition histogram for
any terminal triple, which is why the atlas sweep is affordable.

Independent cross-check enumerator: DFS + rollback DSU
------------------------------------------------------
All legal 2-colourings are enumerated leaf by leaf with a rollback union-find
(union by size, **no path compression**, no ``p[x] = p[p[x]]``, rollback by
popping a history stack / restoring the stored parent and size value).
Its leaf histogram is compared with the DP histogram on a large subset of
instances (``crosscheck`` section of the JSON).

Coverage
--------
* ``networkx.graph_atlas_g()``: every graph with ``n <= 6`` vertices (209 graphs;
  the 4 graphs with ``n < 3`` have no terminal triple), every unordered triple of
  terminals x all 6 orderings, and for every unordered triple all three possible
  extra edges ``{g,a}`` / ``{a,b}`` (a parallel copy is added when the edge is
  already present) -- so (I1) and (I2) are checked for every ordered triple.
* Random loopless multigraphs, ``n <= 9``, ``m in [n-2, 2n-1]`` (all integer m),
  several graphs per ``(n,m)``, several triples per graph; generators include
  graphs with forced parallel pairs and disconnected graphs (isolated vertices /
  smaller support).  Whenever a chosen pair is already an edge, the extra edge
  of (I1)/(I2) is a parallel copy, as required.
* Deterministic seeds; every number is an exact integer; verdicts are ``==``.

Additional integrity checks (all reported in the JSON)
------------------------------------------------------
* ``non_vacuity``: every instance is classified as trivial (no legal
  2-colouring, so the identity degenerates to ``0 == 0``) or non-trivial (at
  least one legal colouring exists); counts of instances with ``S != 0`` and
  ``Delta_ab != 0`` are reported as well, so the run cannot pass merely because
  dense graphs have no legal colouring at all.
* ``harness_self_test``: deliberately corrupted variants of (I1)-(I4) are
  evaluated on the same data and MUST be detected.  This proves the checker is
  sensitive (a broken checker would report "no mismatches" for the corrupted
  variants too).  A positive control on the genuine formulas must give zero
  mismatches on the same instance set.
* ``brute_force_networkx``: a third, fully independent enumerator -- complete
  ``2^m`` enumeration of all edge colourings with legality decided by
  ``networkx.is_forest`` on a ``MultiGraph`` and terminal types derived from
  ``networkx`` connected components -- compared with the DP histogram on a
  budgeted subset of instances.
* ``hand_computed_anchors``: small graphs whose values were derived by hand
  (empty graph, one edge, two parallel edges, K3, K4, K4-e, K5, ...) are
  stored with the value the engine produces; any disagreement is reported.

Run
---
    python research/r1511verify_engine.py                # full run, writes research/r1511_verify.json
    python research/r1511verify_engine.py --quick        # fast smoke run, no file written
    python research/r1511verify_engine.py --bench        # timing / state-size probe, no file written
"""

from __future__ import annotations

import argparse
import itertools
import json
import os
import random
import sys
import time

import networkx as nx

HERE = os.path.dirname(os.path.abspath(__file__))
OUT_JSON = os.path.join(HERE, "r1511_verify.json")

# ---------------------------------------------------------------------------
# type indices and eta table
# ---------------------------------------------------------------------------
S, T1, T2, P, I = 0, 1, 2, 3, 4
CLASS_NAMES = ("S", "T1", "T2", "P", "I")

# pattern of the three terminal blocks in *position order* (first, second, third)
PATTERN_TO_CLASS = {
    (0, 1, 2): S,   # all separate
    (0, 0, 1): T1,  # first~second   = {g,a}
    (0, 1, 0): T2,  # first~third    = {g,b}
    (0, 1, 1): P,   # second~third   = {a,b}
    (0, 0, 0): I,   # all connected
}

ETA = [[0] * 5 for _ in range(5)]
for _ca in range(5):
    for _cb in range(5):
        ETA[_ca][_cb] = (
            (1 if (_ca == S and _cb == I) else 0)
            - (1 if (_ca == T1 and _cb == T2) else 0)
            - (1 if (_ca == P and _cb != I) else 0)
        )

_MISS = object()


def _norm(q):
    """Renumber a tuple of block labels into first-occurrence (restricted growth) form."""
    m = {}
    out = []
    for x in q:
        y = m.get(x)
        if y is None:
            y = len(m)
            m[x] = y
        out.append(y)
    return tuple(out)


def canonical_edges(edges):
    """Canonical form of an edge multiset (loopless, undirected)."""
    out = []
    for (u, v) in edges:
        if u == v:
            raise ValueError("self-loop not allowed: %r" % ((u, v),))
        out.append((u, v) if u < v else (v, u))
    out.sort()
    return tuple(out)


# ---------------------------------------------------------------------------
# primary enumerator: exact DP over pairs of set partitions
# ---------------------------------------------------------------------------
class PartitionUniverse:
    """Set partitions of {0..n-1} in restricted-growth form, with merge cache."""

    __slots__ = ("n", "parts", "index", "trans", "singleton")

    def __init__(self, n):
        self.n = n
        self.parts = []
        self.index = {}
        self.trans = {}
        self.singleton = self.intern(tuple(range(n)))

    def intern(self, p):
        pid = self.index.get(p)
        if pid is None:
            pid = len(self.parts)
            self.parts.append(p)
            self.index[p] = pid
        return pid

    def merge_id(self, pid, u, v):
        """Return pid of the partition with blocks of u and v merged, or None if u~v."""
        key = (u, v) if u < v else (v, u)
        d = self.trans.get(key)
        if d is None:
            d = self.trans[key] = {}
        r = d.get(pid, _MISS)
        if r is not _MISS:
            return r
        p = self.parts[pid]
        bu, bv = p[u], p[v]
        if bu == bv:
            r = None
        else:
            lo, hi = (bu, bv) if bu < bv else (bv, bu)
            r = self.intern(_norm(tuple(lo if x == hi else x for x in p)))
        d[pid] = r
        return r


def dp_states(n, edges):
    """Exact distribution over (forest-A partition, forest-B partition) states."""
    U = PartitionUniverse(n)
    cur = {(U.singleton, U.singleton): 1}
    for (u, v) in edges:
        nxt = {}
        get = nxt.get
        for (a, b), cnt in cur.items():
            a2 = U.merge_id(a, u, v)
            if a2 is not None:
                k = (a2, b)
                nxt[k] = get(k, 0) + cnt
            b2 = U.merge_id(b, u, v)
            if b2 is not None:
                k = (a, b2)
                nxt[k] = get(k, 0) + cnt
        cur = nxt
        if not cur:
            break
    return U, cur


def hist_from_states(U, states, terms):
    """Joint histogram {(patternA,patternB): count}, patterns relative to ``terms`` order."""
    t0, t1, t2 = terms
    parts = U.parts
    out = {}
    get = out.get
    for (a, b), cnt in states.items():
        pa = parts[a]
        pb = parts[b]
        k = (_norm((pa[t0], pa[t1], pa[t2])), _norm((pb[t0], pb[t1], pb[t2])))
        out[k] = get(k, 0) + cnt
    return out


def table_from_hist(hist, perm=None):
    """Bucket table (5x5, indexed by type of A, type of B) and direct eta sum.

    ``hist`` patterns are relative to ``terms``; ``perm`` selects the ordering
    ``(terms[perm[0]], terms[perm[1]], terms[perm[2]])`` for which the three
    positions are interpreted as ``(g, a, b)``.
    """
    counts = [[0] * 5 for _ in range(5)]
    sdef = 0
    if perm is None:
        for (qa, qb), cnt in hist.items():
            ca = PATTERN_TO_CLASS[qa]
            cb = PATTERN_TO_CLASS[qb]
            counts[ca][cb] += cnt
            sdef += cnt * ETA[ca][cb]
    else:
        p0, p1, p2 = perm
        for (qa, qb), cnt in hist.items():
            ca = PATTERN_TO_CLASS[_norm((qa[p0], qa[p1], qa[p2]))]
            cb = PATTERN_TO_CLASS[_norm((qb[p0], qb[p1], qb[p2]))]
            counts[ca][cb] += cnt
            sdef += cnt * ETA[ca][cb]
    return counts, sdef


# ---------------------------------------------------------------------------
# independent cross-check enumerator: DFS + rollback DSU (no path compression)
# ---------------------------------------------------------------------------
class _BudgetExceeded(Exception):
    pass


def dfs_hist(edges, n, terms, node_budget=4_000_000):
    """Enumerate every legal 2-colouring leaf by leaf; rollback DSU, no path compression.

    Returns ``(hist, nodes, complete)``; ``hist`` is ``None`` when the node budget
    was exhausted (``complete=False``).
    """
    parent = [list(range(n)) for _ in range(2)]
    size = [[1] * n for _ in range(2)]
    hist = {}
    t0, t1, t2 = terms
    m = len(edges)
    counter = [0]

    def find(c, x):
        p = parent[c]
        while p[x] != x:
            x = p[x]
        return x

    def rec(i):
        counter[0] += 1
        if counter[0] > node_budget:
            raise _BudgetExceeded()
        if i == m:
            qa = _norm((find(0, t0), find(0, t1), find(0, t2)))
            qb = _norm((find(1, t0), find(1, t1), find(1, t2)))
            k = (qa, qb)
            hist[k] = hist.get(k, 0) + 1
            return
        u, v = edges[i]
        for c in (0, 1):
            ra = find(c, u)
            rb = find(c, v)
            if ra == rb:          # adding this edge would close a cycle
                continue
            pc = parent[c]
            sc = size[c]
            if sc[ra] < sc[rb]:
                ra, rb = rb, ra
            pc[rb] = ra
            sc[ra] += sc[rb]
            rec(i + 1)
            sc[ra] -= sc[rb]
            pc[rb] = rb
    try:
        rec(0)
    except _BudgetExceeded:
        return None, counter[0], False
    return hist, counter[0], True


# ---------------------------------------------------------------------------
# third enumerator: complete 2^m enumeration, legality by networkx.is_forest
# ---------------------------------------------------------------------------
BRUTE_MASK_BUDGET = 250_000   # global cap on enumerated 2^m masks (runtime guard)


def _forest_masks_nx(edges, n):
    """forest[mask] = True iff the sub-multigraph of ``edges`` selected by
    ``mask`` is a forest, decided by ``networkx.is_forest`` on a MultiGraph
    (so two parallel edges are correctly rejected: they form a 2-cycle)."""
    m = len(edges)
    out = [False] * (1 << m)
    for mask in range(1 << m):
        H = nx.MultiGraph()
        H.add_nodes_from(range(n))
        H.add_edges_from(edges[i] for i in range(m) if (mask >> i) & 1)
        out[mask] = nx.is_forest(H)
    return out


def _pattern_from_edges(A, n, terms):
    """Restricted-growth pattern of the three terminals in the sub-forest ``A``."""
    parent = list(range(n))

    def find(x):
        while parent[x] != x:
            x = parent[x]
        return x

    for (u, v) in A:
        ru = find(u)
        rv = find(v)
        if ru != rv:
            parent[rv] = ru
    seen = {}
    pat = []
    for t in terms:
        r = find(t)
        if r not in seen:
            seen[r] = len(seen)
        pat.append(seen[r])
    return tuple(pat)


def brute_hist_nx(edges, n, terms, forest_masks=None):
    """Exact histogram of (pattern(A), pattern(B)) over ALL 2^m colourings that
    are legal according to ``networkx.is_forest``.  Fully independent of the DP
    and of the DFS/DSU enumerator (different legality test, different traversal)."""
    m = len(edges)
    full = (1 << m) - 1
    if forest_masks is None:
        forest_masks = _forest_masks_nx(edges, n)
    hist = {}
    for mask in range(1 << m):
        if not forest_masks[mask] or not forest_masks[full ^ mask]:
            continue
        A = [edges[i] for i in range(m) if (mask >> i) & 1]
        B = [edges[i] for i in range(m) if not ((mask >> i) & 1)]
        k = (_pattern_from_edges(A, n, terms), _pattern_from_edges(B, n, terms))
        hist[k] = hist.get(k, 0) + 1
    return hist


# ---------------------------------------------------------------------------
# closed-form expressions under test
# ---------------------------------------------------------------------------
def s_expansion(c):
    """(I3) definition expansion."""
    return c[S][I] - c[T1][T2] - c[P][S] - c[P][T1] - c[P][T2] - c[P][P]


def delta_ab(c):
    """(I2) Delta_ab."""
    return (-c[S][S] - c[S][P] - c[S][I]
            + c[T1][T2] + c[P][T1] + c[P][T2] + c[P][P])


def v_g(c):
    return c[S][I] - c[T1][T2] - c[P][S] - c[P][T1] - c[P][T2] - c[P][P]


def v_a(c):
    return c[S][I] - c[T1][P] - c[T2][S] - c[T1][T2] - c[T2][P] - c[T2][T2]


def v_b(c):
    return c[S][I] - c[T2][P] - c[T1][S] - c[T1][T2] - c[T1][P] - c[T1][T1]


# ---------------------------------------------------------------------------
# recorder
# ---------------------------------------------------------------------------
IDENTITIES = ("I1", "I2", "I3", "I4")


class Recorder:
    def __init__(self, max_stored=30):
        self.cases = {k: 0 for k in IDENTITIES}
        self.mism = {k: 0 for k in IDENTITIES}
        self.first = {k: None for k in IDENTITIES}
        self.stored = []
        self.max_stored = max_stored

    def check(self, ident, lhs, rhs, detail):
        self.cases[ident] += 1
        if lhs != rhs:
            self.mism[ident] += 1
            if self.first[ident] is None:
                self.first[ident] = dict(detail, identity=ident, lhs=lhs, rhs=rhs)
            if len(self.stored) < self.max_stored:
                self.stored.append(dict(detail, identity=ident, lhs=lhs, rhs=rhs))

    def total_cases(self):
        return sum(self.cases.values())

    def total_mism(self):
        return sum(self.mism.values())

    def first_overall(self):
        for k in IDENTITIES:
            if self.first[k] is not None:
                return self.first[k]
        return None


# ---------------------------------------------------------------------------
# per-graph processing
# ---------------------------------------------------------------------------
def _pair_rows(c):
    return [list(row) for row in c]


def process_graph(rec, n, edges, source, graph_label, triples,
                  crosscheck=False, brute=False, xstats=None,
                  pending_detail_buckets=False):
    """Run (I3),(I4) on ``U`` and (I1),(I2) on ``U + {g,a}`` / ``U + {a,b}``."""
    edges = canonical_edges(edges)
    triples = [tuple(sorted(t)) for t in triples]
    triples = sorted(set(triples))
    if not triples:
        return
    if xstats is None:
        xstats = {}
    perms = list(itertools.permutations(range(3)))

    U, states = dp_states(n, edges)

    # ---- optional third enumerator: full 2^m brute force with networkx ----
    brute_masks = None
    if brute:
        n_masks = 1 << len(edges)
        if (n_masks <= 4096
                and xstats.get("brute_masks", 0) + n_masks <= BRUTE_MASK_BUDGET):
            brute_masks = _forest_masks_nx(edges, n)
            xstats["brute_masks"] = xstats.get("brute_masks", 0) + n_masks
            xstats["brute_graphs"] = xstats.get("brute_graphs", 0) + 1

    tri_data = []          # (terms, {perm: (counts, sdef)})
    pending = {}           # pair -> list of pending checks
    for tri in triples:
        terms = tuple(sorted(tri))
        hist = hist_from_states(U, states, terms)

        # ---- non-vacuity bookkeeping ----
        tot = sum(hist.values())
        xstats["base_triples"] = xstats.get("base_triples", 0) + 1
        if tot:
            xstats["base_triples_with_colourings"] = \
                xstats.get("base_triples_with_colourings", 0) + 1
        xstats["base_colourings_total"] = xstats.get("base_colourings_total", 0) + tot

        # ---- third enumerator comparison (DP histogram vs 2^m brute force) ----
        if brute_masks is not None:
            hb = brute_hist_nx(edges, n, terms, forest_masks=brute_masks)
            xstats["brute_triples"] = xstats.get("brute_triples", 0) + 1
            xstats["brute_legal_total"] = xstats.get("brute_legal_total", 0) + sum(hb.values())
            if hb != hist:
                xstats["brute_hist_mismatch"] = xstats.get("brute_hist_mismatch", 0) + 1
                if xstats.get("first_brute_mismatch") is None:
                    xstats["first_brute_mismatch"] = {
                        "source": source, "graph": graph_label, "n": n,
                        "edges": [list(e) for e in edges],
                        "terms": list(terms),
                        "dp_hist": _hist_to_json(hist),
                        "brute_hist": _hist_to_json(hb),
                    }

        # ---- additively independent cross-check of the histogram ----
        if crosscheck:
            xstats["instances"] = xstats.get("instances", 0) + 1
            h2, nodes, complete = dfs_hist(edges, n, terms)
            xstats["dfs_nodes"] = xstats.get("dfs_nodes", 0) + nodes
            if complete:
                xstats["completed"] = xstats.get("completed", 0) + 1
                if h2 != hist:
                    xstats["hist_mismatch"] = xstats.get("hist_mismatch", 0) + 1
                    if xstats.get("first_hist_mismatch") is None:
                        xstats["first_hist_mismatch"] = {
                            "source": source, "graph": graph_label, "n": n,
                            "edges": [list(e) for e in edges],
                            "terms": list(terms),
                            "dp_hist": _hist_to_json(hist),
                            "dfs_hist": _hist_to_json(h2),
                        }
            else:
                xstats["aborted"] = xstats.get("aborted", 0) + 1

        tabs = {perm: table_from_hist(hist, perm) for perm in perms}

        # ---- sanity: bucket table is symmetric (colour-swap bijection) ----
        if xstats is not None:
            for perm in perms:
                c = tabs[perm][0]
                xstats["symmetry_checks"] = xstats.get("symmetry_checks", 0) + 1
                bad = False
                for i in range(5):
                    for j in range(5):
                        if c[i][j] != c[j][i]:
                            bad = True
                if bad:
                    xstats["symmetry_failures"] = xstats.get("symmetry_failures", 0) + 1

        for perm in perms:
            c, sdef = tabs[perm]
            if sdef != 0:
                xstats["base_cases_nonzero_S"] = \
                    xstats.get("base_cases_nonzero_S", 0) + 1
            g = terms[perm[0]]
            a = terms[perm[1]]
            b = terms[perm[2]]
            detail = {
                "source": source,
                "graph": graph_label,
                "n": n,
                "edges": [list(e) for e in edges],
                "terminals": {"g": g, "a": a, "b": b},
            }
            if pending_detail_buckets:
                detail["buckets"] = _pair_rows(c)

            # (I3) direct definition sum vs bucket formula
            rec.check("I3", sdef, s_expansion(c), dict(detail, note="S_def vs I3 formula"))

            # (I4) three ordered variants
            agb = (terms[perm[1]], terms[perm[0]], terms[perm[2]])
            bga = (terms[perm[2]], terms[perm[1]], terms[perm[0]])
            perm_agb = tuple(terms.index(v) for v in agb)
            perm_bga = tuple(terms.index(v) for v in bga)
            rec.check("I4", v_g(c), sdef, dict(detail, variant="Vg", order="(g,a,b)"))
            rec.check("I4", v_a(c), tabs[perm_agb][1],
                      dict(detail, variant="Va", order="(a,g,b)"))
            rec.check("I4", v_b(c), tabs[perm_bga][1],
                      dict(detail, variant="Vb", order="(b,g,a)"))

            # pending (I1)/(I2)
            pair1 = (g, a) if g < a else (a, g)
            pair2 = (a, b) if a < b else (b, a)
            pending.setdefault(pair1, []).append(
                ("I1", terms, perm, sdef, 0, detail))
            pending.setdefault(pair2, []).append(
                ("I2", terms, perm, sdef, delta_ab(c), detail))

        tri_data.append((terms, tabs))

    # ---- augmented graphs: U + pair ----
    for pair in sorted(pending):
        aug = canonical_edges(list(edges) + [pair])
        U2, states2 = dp_states(n, aug)
        hist_cache = {}
        for (ident, terms, perm, sdef_base, delta, detail) in pending[pair]:
            h = hist_cache.get(terms)
            if h is None:
                h = hist_from_states(U2, states2, terms)
                hist_cache[terms] = h
            sdef_aug = table_from_hist(h, perm)[1]
            aug_detail = dict(detail, added_edge=[pair[0], pair[1]])

            # ---- non-vacuity bookkeeping for the augmented instance ----
            tot_aug = sum(h.values())
            xstats["aug_cases"] = xstats.get("aug_cases", 0) + 1
            if tot_aug:
                xstats["aug_cases_with_colourings"] = \
                    xstats.get("aug_cases_with_colourings", 0) + 1
            if ident == "I1":
                if sdef_aug != 0:
                    xstats["i1_cases_with_nonzero_value"] = \
                        xstats.get("i1_cases_with_nonzero_value", 0) + 1
                rec.check("I1", sdef_aug, 0, aug_detail)
            else:
                if delta != 0:
                    xstats["i2_cases_with_nonzero_delta"] = \
                        xstats.get("i2_cases_with_nonzero_delta", 0) + 1
                if sdef_base != 0:
                    xstats["i2_cases_with_nonzero_S"] = \
                        xstats.get("i2_cases_with_nonzero_S", 0) + 1
                rec.check("I2", sdef_aug, sdef_base + delta,
                          dict(aug_detail, delta_ab=delta))


def _hist_to_json(hist):
    return {"%s|%s" % (",".join(map(str, qa)), ",".join(map(str, qb))): cnt
            for (qa, qb), cnt in sorted(hist.items())}


# ---------------------------------------------------------------------------
# coverage generators
# ---------------------------------------------------------------------------
def atlas_graphs(max_n=6):
    """(n, edges) for every graph_atlas_g graph with 3 <= n <= max_n, sorted canonically."""
    gs = []
    for G in nx.graph_atlas_g():
        n = G.number_of_nodes()
        if n < 3 or n > max_n:
            continue
        edges = [(u, v) if u < v else (v, u) for (u, v) in G.edges()]
        gs.append((n, canonical_edges(edges), "atlas n=%d" % n))
    return gs


def make_random_multigraph(rng, n, m, mode):
    """Random loopless multigraph with exactly m edges (parallel edges allowed)."""
    allpairs = [(i, j) for i in range(n) for j in range(i + 1, n)]
    if mode == "disconnected":
        k = rng.choice([max(3, n - 1), max(3, n - 2)])
        support = sorted(rng.sample(range(n), k))
        pairs = [(i, j) for i in support for j in support if i < j]
        if not pairs:
            return None
    else:
        pairs = allpairs
    if not pairs:
        return None
    edges = []
    if mode == "parallel" and m >= 2:
        p = rng.choice(pairs)
        edges.extend([p, p])
    while len(edges) < m:
        edges.append(rng.choice(pairs))
    return canonical_edges(edges)


def mult_count(edges):
    d = {}
    for e in edges:
        d[e] = d.get(e, 0) + 1
    return d


def pick_triples(rng, n, edges, k=6):
    """Deterministic-ish triple choice guaranteed to hit parallel-addition cases."""
    vs = list(range(n))
    triples = set()
    mc = mult_count(edges)
    if mc:
        pmax = max(sorted(mc), key=lambda p: mc[p])
        others = [w for w in vs if w not in pmax]
        if others:
            triples.add(tuple(sorted((pmax[0], pmax[1], rng.choice(others)))))
        p = rng.choice(sorted(mc))
        others = [w for w in vs if w not in p]
        if others:
            triples.add(tuple(sorted((p[0], p[1], rng.choice(others)))))
    deg = [0] * n
    for (u, v) in edges:
        deg[u] += 1
        deg[v] += 1
    iso = [v for v in vs if deg[v] == 0]
    if iso:
        rest = [v for v in vs if v not in iso]
        if len(rest) >= 2:
            pair = rng.sample(rest, 2)
            triples.add(tuple(sorted((iso[0], pair[0], pair[1]))))
    allt = list(itertools.combinations(vs, 3))
    rng.shuffle(allt)
    for t in allt:
        if len(triples) >= k:
            break
        triples.add(tuple(sorted(t)))
    return sorted(triples)[:k]


# ---------------------------------------------------------------------------
# hand-computed anchors (values derived on paper, then compared with the engine)
# ---------------------------------------------------------------------------
def _parse_bucket_key(key):
    body = key[2:]
    names = (("T1", T1), ("T2", T2), ("S", S), ("P", P), ("I", I))
    for n1, i1 in names:
        if body.startswith(n1):
            rest = body[len(n1):]
            for n2, i2 in names:
                if rest == n2:
                    return i1, i2
    raise ValueError("bad bucket key %r" % (key,))


def _eval_anchor(case, got):
    ok = all(got.get(k) == v for k, v in case["expect"].items())
    return {
        "label": case["label"],
        "n": case["n"],
        "edges": [list(e) for e in canonical_edges(case["edges"])],
        "terminals": list(case["terms"]),
        "expected": case["expect"],
        "engine_value": got,
        "ok": ok,
    }


def hand_anchors():
    k4 = canonical_edges([(i, j) for i in range(4) for j in range(i + 1, 4)])
    k4e = canonical_edges([e for e in k4 if e != (0, 1)])
    k5 = canonical_edges([(i, j) for i in range(5) for j in range(i + 1, 5)])
    k6 = canonical_edges([(i, j) for i in range(6) for j in range(i + 1, 6)])
    base_cases = [
        dict(label="U = empty graph, n=3", n=3, edges=[], terms=(0, 1, 2),
             expect={"S": 0, "legal": 1, "c_SS": 1}),
        dict(label="U = {a,b} (g isolated), n=3", n=3, edges=[(1, 2)],
             terms=(0, 1, 2), expect={"S": -1, "legal": 2, "c_SP": 1, "c_PS": 1}),
        dict(label="U = two parallel copies of {a,b}, n=3", n=3,
             edges=[(1, 2), (1, 2)], terms=(0, 1, 2),
             expect={"S": -2, "legal": 2, "c_PP": 2}),
        dict(label="U = {g,a} u {a,b}, n=3", n=3, edges=[(0, 1), (1, 2)],
             terms=(0, 1, 2),
             expect={"S": 0, "legal": 4, "c_SI": 1, "c_T1P": 1, "c_PT1": 1}),
        dict(label="U = {a,b} u {b,c} (g isolated), n=4", n=4,
             edges=[(1, 2), (2, 3)], terms=(0, 1, 2),
             expect={"S": -2, "legal": 4}),
        dict(label="K3", n=3, edges=[(0, 1), (0, 2), (1, 2)], terms=(0, 1, 2),
             expect={"S": 0, "legal": 6}),
        dict(label="K4", n=4, edges=k4, terms=(0, 1, 2),
             # a forest on 4 vertices has <= 3 edges, so |A| = |B| = 3 and both
             # classes are spanning trees; the complement of a tree is a tree iff
             # it is a path, and there are 4!/2 = 12 labelled paths
             expect={"S": 0, "legal": 12}),
        dict(label="K4 minus {0,1}", n=4, edges=k4e, terms=(0, 1, 2),
             expect={"S": 0, "legal": 16}),
        dict(label="K5", n=5, edges=k5, terms=(0, 1, 2),
             expect={"S": 0, "legal": 0}),
        dict(label="K6", n=6, edges=k6, terms=(0, 1, 2),
             expect={"S": 0, "legal": 0}),
    ]
    identity_cases = [
        dict(label="(I1) anchor: U = {a,b}, add {g,a}", n=3, edges=[(1, 2)],
             terms=(0, 1, 2), expect={"S_aug_ga": 0, "legal_aug_ga": 4}),
        dict(label="(I2) anchor: U = {a,b}, add {a,b}", n=3, edges=[(1, 2)],
             terms=(0, 1, 2),
             expect={"S": -1, "delta_ab": -1, "S_aug_ab": -2}),
        dict(label="(I4) anchor: U = {a,b}", n=3, edges=[(1, 2)],
             terms=(0, 1, 2),
             expect={"S": -1, "S_agb": 0, "S_bga": 0, "Vg": -1, "Va": 0, "Vb": 0}),
    ]
    out = []
    for case in base_cases:
        n = case["n"]
        edges = canonical_edges(case["edges"])
        terms = tuple(case["terms"])
        U, states = dp_states(n, edges)
        hist = hist_from_states(U, states, terms)
        c, sdef = table_from_hist(hist, (0, 1, 2))
        got = {"S": sdef, "legal": sum(hist.values())}
        for key in case["expect"]:
            if key.startswith("c_"):
                i1, i2 = _parse_bucket_key(key)
                got[key] = c[i1][i2]
        out.append(_eval_anchor(case, got))
    for case in identity_cases:
        n = case["n"]
        edges = canonical_edges(case["edges"])
        g, a, b = terms = tuple(case["terms"])
        U, states = dp_states(n, edges)
        hist = hist_from_states(U, states, terms)
        c, sdef = table_from_hist(hist, (0, 1, 2))
        got = {"S": sdef}
        got["S_agb"] = table_from_hist(
            hist_from_states(U, states, (a, g, b)), (0, 1, 2))[1]
        got["S_bga"] = table_from_hist(
            hist_from_states(U, states, (b, g, a)), (0, 1, 2))[1]
        got["Vg"] = v_g(c)
        got["Va"] = v_a(c)
        got["Vb"] = v_b(c)
        got["delta_ab"] = delta_ab(c)
        U1, st1 = dp_states(n, canonical_edges(list(edges) + [(g, a)]))
        h1 = hist_from_states(U1, st1, terms)
        got["S_aug_ga"] = table_from_hist(h1, (0, 1, 2))[1]
        got["legal_aug_ga"] = sum(h1.values())
        U2, st2 = dp_states(n, canonical_edges(list(edges) + [(a, b)]))
        h2 = hist_from_states(U2, st2, terms)
        got["S_aug_ab"] = table_from_hist(h2, (0, 1, 2))[1]
        got["legal_aug_ab"] = sum(h2.values())
        out.append(_eval_anchor(case, got))
    failures = [e for e in out if not e["ok"]]
    return {"anchors": out, "failure_count": len(failures),
            "failures": failures, "all_match": not failures}


# ---------------------------------------------------------------------------
# harness self-test: corrupted identity variants MUST be detected
# ---------------------------------------------------------------------------
def harness_selftest():
    """Sensitivity check for the checker itself.

    On the same instance set we evaluate (a) the genuine formulas, which must
    give zero mismatches (positive control), and (b) deliberately corrupted
    variants, each of which MUST produce at least one mismatch.  If a corrupted
    variant produced zero mismatches the harness would be insensitive.
    """
    insts = [(3, [(1, 2)], (0, 1, 2)),
             (3, [(0, 1), (1, 2)], (0, 1, 2)),
             (4, [(0, 3), (3, 1)], (0, 1, 2))]
    for (n, edges, label) in atlas_graphs(4):
        for tri in itertools.combinations(range(n), 3):
            insts.append((n, list(edges), tuple(sorted(tri))))
    det = {"I1_corrupted_rhs": 0, "I2_corrupted_delta": 0,
           "I3_corrupted_signs": 0, "I4_corrupted_offset": 0,
           "I4_corrupted_relabel": 0}
    pos_bad = 0
    total = 0
    for (n, edges, terms) in insts:
        edges = canonical_edges(edges)
        terms = tuple(terms)
        g, a, b = terms
        U, states = dp_states(n, edges)
        hist = hist_from_states(U, states, terms)
        c, sdef = table_from_hist(hist, (0, 1, 2))
        # genuine formulas on this instance (positive control)
        U1, st1 = dp_states(n, canonical_edges(list(edges) + [(g, a)]))
        h1 = hist_from_states(U1, st1, terms)
        sdef_aug_ga = table_from_hist(h1, (0, 1, 2))[1]
        U2, st2 = dp_states(n, canonical_edges(list(edges) + [(a, b)]))
        h2 = hist_from_states(U2, st2, terms)
        sdef_aug_ab = table_from_hist(h2, (0, 1, 2))[1]
        sdef_agb = table_from_hist(
            hist_from_states(U, states, (a, g, b)), (0, 1, 2))[1]
        d_true = delta_ab(c)
        if (sdef_aug_ga != 0 or sdef_aug_ab != sdef + d_true
                or s_expansion(c) != sdef or v_g(c) != sdef
                or v_a(c) != sdef_agb):
            pos_bad += 1
        total += 1
        # (I1) corrupted: claim the value equals 1 instead of 0
        if sdef_aug_ga != 1:
            det["I1_corrupted_rhs"] += 1
        # (I2) corrupted: sign of c_SI flipped in Delta_ab
        d_bad = d_true + 2 * c[S][I]
        if sdef_aug_ab != sdef + d_bad:
            det["I2_corrupted_delta"] += 1
        # (I3) corrupted: all signs flipped
        bad3 = (c[S][I] + c[T1][T2] + c[P][S] + c[P][T1]
                + c[P][T2] + c[P][P])
        if bad3 != sdef:
            det["I3_corrupted_signs"] += 1
        # (I4) corrupted: constant offset
        if v_g(c) + 1 != sdef:
            det["I4_corrupted_offset"] += 1
        # (I4) corrupted: Va compared against S(g,a,b) instead of S(a,g,b)
        if v_a(c) != sdef:
            det["I4_corrupted_relabel"] += 1
    return {
        "instances": total,
        "positive_control_mismatches": pos_bad,
        "detected": det,
        "all_corruptions_detected": all(v > 0 for v in det.values()),
        "note": "the positive control must be 0 and every corrupted variant "
                "must be detected; otherwise the harness would be insensitive",
    }


# ---------------------------------------------------------------------------
# convention probe: labelled edge copies vs unlabelled multiset division
# ---------------------------------------------------------------------------
def _forest_mult(edges):
    cnt = {}
    for e in edges:
        cnt[e] = cnt.get(e, 0) + 1
    if not cnt:
        return True
    if any(v > 1 for v in cnt.values()):
        return False
    G = nx.Graph()
    G.add_edges_from(cnt)
    return nx.is_forest(G)


def _multiset_hist(edges, n, terms):
    """Alternative reading: colourings are unlabelled divisions of the edge
    multiset (each division counted once, i.e. no binomial multiplicities)."""
    cnt = {}
    for e in edges:
        cnt[e] = cnt.get(e, 0) + 1
    pairs = sorted(cnt)
    hist = {}
    for combo in itertools.product(*[range(cnt[p] + 1) for p in pairs]):
        A = []
        B = []
        for p, i in zip(pairs, combo):
            A.extend([p] * i)
            B.extend([p] * (cnt[p] - i))
        if not _forest_mult(A) or not _forest_mult(B):
            continue
        k = (_pattern_from_edges(A, n, terms), _pattern_from_edges(B, n, terms))
        hist[k] = hist.get(k, 0) + 1
    return hist


def _multiset_table_and_S(edges, n, terms):
    hist = _multiset_hist(edges, n, terms)
    c = [[0] * 5 for _ in range(5)]
    s = 0
    for (qa, qb), cnt in hist.items():
        ca = PATTERN_TO_CLASS[qa]
        cb = PATTERN_TO_CLASS[qb]
        c[ca][cb] += cnt
        s += cnt * ETA[ca][cb]
    return c, s


def convention_probe():
    """Exact numbers showing why the labelled-edge convention is the one that
    the stated identities require (minimal example: U = {a,b}, add {a,b})."""
    n = 3
    terms = (0, 1, 2)
    edges = [(1, 2)]
    edges_aug = canonical_edges(edges + [(1, 2)])

    U, states = dp_states(n, edges)
    hist = hist_from_states(U, states, terms)
    c, s_dp = table_from_hist(hist, (0, 1, 2))
    U2, st2 = dp_states(n, edges_aug)
    s_dp_aug = table_from_hist(hist_from_states(U2, st2, terms), (0, 1, 2))[1]
    labelled = {
        "S(U)": s_dp, "Delta_ab": delta_ab(c), "S(U+{a,b})": s_dp_aug,
        "I2_rhs": s_dp + delta_ab(c),
        "I2_holds": s_dp_aug == s_dp + delta_ab(c),
    }

    cm, s_m = _multiset_table_and_S(edges, n, terms)
    _, s_m_aug = _multiset_table_and_S(edges_aug, n, terms)
    multiset = {
        "S(U)": s_m, "Delta_ab": delta_ab(cm), "S(U+{a,b})": s_m_aug,
        "I2_rhs": s_m + delta_ab(cm),
        "I2_holds": s_m_aug == s_m + delta_ab(cm),
    }
    return {
        "labelled_edge_convention_used": labelled,
        "unlabelled_multiset_division_convention": multiset,
        "conclusion": "the labelled-edge convention (edge copies distinct, "
                      "2^m colourings) satisfies (I2); the unlabelled "
                      "multiset-division reading does not, so the stated "
                      "identities force the labelled convention",
        "example": "U = single edge {a,b}, terminals (g,a,b) = (0,1,2), "
                   "added edge {a,b}",
    }


# ---------------------------------------------------------------------------
# full run
# ---------------------------------------------------------------------------
def run(quick=False, want_json=True, verbose=True):
    t_start = time.time()
    rec = Recorder()
    xstats = {}
    cov = {"atlas": {}, "random": {}}

    # ---------------- atlas part ----------------
    graphs = atlas_graphs(6 if not quick else 5)
    per_n = {}
    coords_triples = 0
    coords_ordered = 0
    for idx, (n, edges, label) in enumerate(graphs):
        triples = list(itertools.combinations(range(n), 3))
        coords_triples += len(triples)
        coords_ordered += len(triples) * 6
        # cross-check subset: all n<=4, all n=5, first 12 n=6 graphs
        do_x = (n <= 5) or (quick and idx % 5 == 0) or (not quick and idx < 200 and n == 6 and (idx % 13 == 0))
        # 2^m networkx brute force subset: all n<=4, every 5th n=5 graph
        do_b = (n <= 4) or (n == 5 and idx % 5 == 0)
        process_graph(rec, n, edges, "atlas", "%s [%d]" % (label, idx), triples,
                      crosscheck=do_x, brute=do_b, xstats=xstats)
        per_n[n] = per_n.get(n, 0) + 1
        if verbose and idx % 100 == 0:
            print("  atlas graph %d/%d  cases=%d  t=%.1fs"
                  % (idx + 1, len(graphs), rec.total_cases(), time.time() - t_start),
                  flush=True)
    cov["atlas"] = {
        "atlas_graphs_total": len(nx.graph_atlas_g()),
        "atlas_graphs_n_le_6": 209,
        "atlas_graphs_with_a_terminal_triple": len(graphs),
        "graphs_by_n": {str(k): v for k, v in sorted(per_n.items())},
        "unordered_terminal_triples": coords_triples,
        "ordered_terminal_triples": coords_ordered,
        "note": "all six orderings of every unordered triple; for every triple all three "
                "possible extra edges are used (parallel copy when already an edge), so "
                "I1 and I2 are checked on every ordered triple",
    }
    t_atlas = time.time()
    if verbose:
        print("atlas part: %d cases, mismatches %s, %.1fs"
              % (rec.total_cases(), rec.mism, t_atlas - t_start), flush=True)

    # ---------------- random multigraph part ----------------
    rng = random.Random(20251023)
    plan = []
    n_range = (3, 4, 5, 6, 7) if quick else (3, 4, 5, 6, 7, 8, 9)
    for n in n_range:
        for m in range(max(1, n - 2), 2 * n):
            reps = 1 if quick else 2
            for _ in range(reps):
                plan.append((n, m))
    rnd_stats = {"graphs": 0, "by_n": {}, "parallel_edge_instances": 0,
                 "disconnected_instances": 0, "ordered_triples": 0,
                 "m_min": None, "m_max": None, "seeds": "random.Random(20251023)"}
    r_index = 0
    for (n, m) in plan:
        mode = ("generic", "parallel", "disconnected")[r_index % 3]
        edges = make_random_multigraph(rng, n, m, mode)
        r_index += 1
        if edges is None:
            continue
        triples = pick_triples(rng, n, edges, k=6 if not quick else 3)
        if not triples:
            continue
        rnd_stats["graphs"] += 1
        rnd_stats["by_n"][str(n)] = rnd_stats["by_n"].get(str(n), 0) + 1
        rnd_stats["ordered_triples"] += len(triples) * 6
        if any(v >= 2 for v in mult_count(edges).values()):
            rnd_stats["parallel_edge_instances"] += 1
        deg = [0] * n
        for (u, v) in edges:
            deg[u] += 1
            deg[v] += 1
        if 0 in deg:
            rnd_stats["disconnected_instances"] += 1
        rnd_stats["m_min"] = m if rnd_stats["m_min"] is None else min(rnd_stats["m_min"], m)
        rnd_stats["m_max"] = m if rnd_stats["m_max"] is None else max(rnd_stats["m_max"], m)
        do_x = n <= (6 if not quick else 5)
        do_b = len(edges) <= 9
        process_graph(rec, n, edges, "random", "random n=%d m=%d mode=%s" % (n, m, mode),
                      triples, crosscheck=do_x, brute=do_b, xstats=xstats)
    cov["random"] = rnd_stats
    t_rand = time.time()
    if verbose:
        print("random part: %d cases total, mismatches %s, %.1fs"
              % (rec.total_cases(), rec.mism, t_rand - t_start), flush=True)

    # ---------------- extra integrity layers ----------------
    anchors = hand_anchors()
    selftest = harness_selftest()
    conv = convention_probe()
    if verbose:
        print("hand anchors: %d/%d match" % (len(anchors["anchors"])
                                             - anchors["failure_count"],
                                             len(anchors["anchors"])), flush=True)
        print("harness self-test:", selftest["detected"], flush=True)
        print("convention probe: labelled I2=%s" % conv["labelled_edge_convention_used"]["I2_holds"],
              flush=True)

    # ---------------- assemble result ----------------
    result = {
        "engine": "research/r1511verify_engine.py",
        "engine_version": "1.1",
        "generated_at": time.strftime("%Y-%m-%dT%H:%M:%S%z"),
        "independence": "written from the definitions only; no import of research/r1510*.py "
                        "or research/r1511*.py; only stdlib + networkx",
        "definitions": {
            "legal_2colouring": "ordered partition (A,B) of the edge SET, where the m edge "
                                "copies are distinct elements (so 2^m colourings); A and B "
                                "forests: loopless, and a forest contains at most one copy of "
                                "a pair because two parallel edges form a 2-cycle",
            "types": {"S": "all separated", "T1": "{g,a}", "T2": "{g,b}", "P": "{a,b}",
                      "I": "all connected"},
            "eta": "1[tA=S]1[tB=I] - 1[tA=T1]1[tB=T2] - 1[tA=P](1-1[tB=I])",
            "S": "sum over legal 2-colourings of eta(type(A),type(B))",
            "c_XY": "ordered bucket count, X=type(A), Y=type(B)",
        },
        "identities_checked": {
            "I1": "S(U+{g,a};g,a,b) == 0",
            "I2": "S(U+{a,b};g,a,b) == S(U;g,a,b) + (-c_SS-c_SP-c_SI+c_T1T2+c_PT1+c_PT2+c_PP)",
            "I3": "S(U;g,a,b) == c_SI-c_T1T2-c_PS-c_PT1-c_PT2-c_PP",
            "I4": "Vg==S(U;g,a,b), Va==S(U;a,g,b), Vb==S(U;b,g,a) with "
                  "Vg=c_SI-c_T1T2-c_PS-c_PT1-c_PT2-c_PP, "
                  "Va=c_SI-c_T1P-c_T2S-c_T1T2-c_T2P-c_T2T2, "
                  "Vb=c_SI-c_T2P-c_T1S-c_T1T2-c_T1P-c_T1T1",
        },
        "arithmetic": "exact Python integers, equality (zero tolerance)",
        "coverage": cov,
        "cases_total": rec.total_cases(),
        "cases_by_identity": dict(rec.cases),
        "mismatches_by_identity": dict(rec.mism),
        "mismatch_count": rec.total_mism(),
        "first_counterexample": rec.first_overall(),
        "counterexamples_stored": rec.stored,
        "crosscheck": {
            "method": "DFS over all legal 2-colourings with rollback DSU (union by size, "
                      "no path compression, no p[x]=p[p[x]]); leaf histogram compared "
                      "for exact integer equality with the DP histogram",
            "instances": xstats.get("instances", 0),
            "completed": xstats.get("completed", 0),
            "aborted_by_node_budget": xstats.get("aborted", 0),
            "hist_mismatches": xstats.get("hist_mismatch", 0),
            "dfs_nodes": xstats.get("dfs_nodes", 0),
            "first_hist_mismatch": xstats.get("first_hist_mismatch"),
        },
        "sanity": {
            "bucket_symmetry_checks": xstats.get("symmetry_checks", 0),
            "bucket_symmetry_failures": xstats.get("symmetry_failures", 0),
            "bucket_symmetry_note": "c_XY == c_YX by the colour-swap bijection; checked on "
                                    "every (graph, triple, ordering)",
        },
        "non_vacuity": {
            "base_graph_triples": xstats.get("base_triples", 0),
            "base_graph_triples_with_at_least_one_legal_colouring":
                xstats.get("base_triples_with_colourings", 0),
            "base_legal_colourings_total": xstats.get("base_colourings_total", 0),
            "base_cases_with_nonzero_S": xstats.get("base_cases_nonzero_S", 0),
            "augmented_cases": xstats.get("aug_cases", 0),
            "augmented_cases_with_at_least_one_legal_colouring":
                xstats.get("aug_cases_with_colourings", 0),
            "i1_cases_with_nonzero_value": xstats.get("i1_cases_with_nonzero_value", 0),
            "i1_note": "i1_cases_with_nonzero_value is 0 exactly because I1 holds; the "
                       "non-vacuity of I1 is measured by augmented_cases_with_at_least_one_"
                       "legal_colouring (and by i2_cases_with_nonzero_S, which uses the same "
                       "augmented graphs)",
            "i2_cases_with_nonzero_delta": xstats.get("i2_cases_with_nonzero_delta", 0),
            "i2_cases_with_nonzero_S": xstats.get("i2_cases_with_nonzero_S", 0),
            "note": "counts of instances where the tested objects are non-trivial; a test "
                    "suite made only of 0 = 0 cases would prove nothing",
        },
        "brute_force_networkx": {
            "method": "complete 2^m enumeration of ALL edge colourings; legality tested with "
                      "networkx.is_forest on a MultiGraph (two parallel edges = 2-cycle); "
                      "terminal types read off the connected components; the resulting "
                      "histogram is compared exactly with the DP histogram",
            "graphs": xstats.get("brute_graphs", 0),
            "graph_triple_instances": xstats.get("brute_triples", 0),
            "masks_enumerated": xstats.get("brute_masks", 0),
            "mask_budget_per_graph": BRUTE_MASK_BUDGET,
            "legal_colourings_total": xstats.get("brute_legal_total", 0),
            "hist_mismatches": xstats.get("brute_hist_mismatch", 0),
            "first_hist_mismatch": xstats.get("first_brute_mismatch"),
        },
        "hand_computed_anchors": anchors,
        "harness_self_test": selftest,
        "conventions": conv,
        "integrity_checks_ok": bool(
            rec.total_mism() == 0
            and xstats.get("hist_mismatch", 0) == 0
            and xstats.get("brute_hist_mismatch", 0) == 0
            and anchors["all_match"]
            and selftest["all_corruptions_detected"]
            and selftest["positive_control_mismatches"] == 0
        ),
        "runtime_seconds": round(time.time() - t_start, 2),
        "quick_mode": bool(quick),
    }
    if rec.total_mism() == 0 and result["integrity_checks_ok"]:
        result["verdict"] = (
            "PASS: all four identities (I1)-(I4) hold with exact integer equality, "
            "zero mismatches over %d verdicts; DP cross-checked by DFS histogram "
            "enumeration and by networkx 2^m brute force, hand anchors match, and "
            "the harness self-test detects all corrupted variants" % rec.total_cases())
    elif rec.total_mism() == 0:
        result["verdict"] = (
            "IDENTITIES HOLD (%d verdicts, 0 mismatches) BUT AN INTEGRITY LAYER FAILED: "
            "see non_vacuity/brute_force_networkx/hand_computed_anchors/harness_self_test"
            % rec.total_cases())
    else:
        result["verdict"] = (
            "FAIL: %d mismatches over %d verdicts (see counterexamples)"
            % (rec.total_mism(), rec.total_cases()))
    if want_json:
        with open(OUT_JSON, "w", encoding="utf-8") as f:
            json.dump(result, f, indent=1, ensure_ascii=False)
            f.write("\n")
    return result


# ---------------------------------------------------------------------------
# timing probe
# ---------------------------------------------------------------------------
def bench():
    cases = []
    cases.append((6, canonical_edges([(i, j) for i in range(6) for j in range(i + 1, 6)]), "K6"))
    cases.append((6, canonical_edges([(i, j) for i in range(6) for j in range(i + 1, 6)
                                      if (i, j) != (0, 1)]), "K6-e"))
    cases.append((7, canonical_edges([(i, j) for i in range(7) for j in range(i + 1, 7)
                                      if (i + j) % 2 == 0]), "7 dense"))
    rng = random.Random(7)
    for (n, m) in ((9, 17), (9, 12), (9, 7), (8, 15), (8, 10)):
        for mode in ("generic", "parallel"):
            e = make_random_multigraph(rng, n, m, mode)
            cases.append((n, e, "random n=%d m=%d %s" % (n, m, mode)))
    for n, edges, label in cases:
        t = time.time()
        U, st = dp_states(n, edges)
        dt = time.time() - t
        print("%-22s n=%d m=%2d  partitions=%4d  states=%6d  dp=%.3fs"
              % (label, n, len(edges), len(U.parts), len(st), dt), flush=True)


# ---------------------------------------------------------------------------
def main(argv=None):
    ap = argparse.ArgumentParser(description="independent verification of R1511 identities")
    ap.add_argument("--quick", action="store_true", help="fast smoke run, writes no JSON")
    ap.add_argument("--bench", action="store_true", help="timing / state-size probe")
    args = ap.parse_args(argv)
    if args.bench:
        bench()
        return 0
    res = run(quick=args.quick, want_json=not args.quick)
    print()
    print("cases_total       :", res["cases_total"])
    print("cases_by_identity :", res["cases_by_identity"])
    print("mismatches        :", res["mismatches_by_identity"])
    print("crosscheck        :", {k: v for k, v in res["crosscheck"].items()
                                  if k != "first_hist_mismatch"})
    print("brute_force_nx    :", {k: v for k, v in res["brute_force_networkx"].items()
                                  if k != "first_hist_mismatch"})
    print("non_vacuity       :", res["non_vacuity"])
    print("hand_anchors      :", len(res["hand_computed_anchors"]["anchors"]),
          "check(s),", res["hand_computed_anchors"]["failure_count"], "failure(s)")
    print("harness_self_test :", res["harness_self_test"]["detected"],
          "| all detected:", res["harness_self_test"]["all_corruptions_detected"])
    print("conventions       :", res["conventions"]["conclusion"])
    print("integrity_ok      :", res["integrity_checks_ok"])
    print("first_counterex.  :", res["first_counterexample"])
    print("verdict           :", res["verdict"])
    print("runtime_seconds   :", res["runtime_seconds"])
    if not args.quick:
        print("wrote             :", OUT_JSON)
    return 0 if (res["mismatch_count"] == 0 and res["integrity_checks_ok"]) else 1


if __name__ == "__main__":
    sys.exit(main())