#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""r1518v_core.py -- independent engines used to verify R1518-A reductions.

Task: task-3 "独立验证 R1518-A 度2消去恒等式与 trim 律".
This module deliberately imports NOTHING from research/r1517*.py or
research/r1518*.py (it only uses the Python standard library).

Domain (CS): U = (V,E) loopless multigraph (parallel edges are two distinct
labelled edges and may receive different colours), terminals g,a,b pairwise
distinct.  A legal 2-colouring is a partition E = A ⊔ B into two labelled-edge
sets such that A and B are both forests (acyclic in the multigraph sense: two
parallel edges of the same colour form a 2-cycle, hence are forbidden).

Terminal connectivity type of one colour class X:
    S  : g,a,b pairwise disconnected
    T1 : {g,a} connected (b separate)
    T2 : {g,b} connected (a separate)
    P  : {a,b} connected (g separate)
    I  : g,a,b all connected
(These five are the only possibilities for three vertices.)

eta(tA,tB) = 1[tA=S]1[tB=I] - 1[tA=T1]1[tB=T2] - 1[tA=P](1-1[tB=I])
S(U) = sum over legal 2-colourings of eta(tA,tB).

Two independent implementations of S (plus ordered bucket counts of legal
colourings by (tA,tB)):
  * solve_bitmask : exhaustive 2^m masks, plain DSU (path halving) per colour,
                    cycle test while unioning.
  * solve_dfs     : DFS over the labelled edges with two *rollback* DSUs
                    (union by size, NO path compression), pruning a branch as
                    soon as it would create a cycle in the chosen colour.

Deliberately broken variants (only for the self-destruction tests):
  eta_mode='bad_PI'          : last eta term changed to -1[tA=P]1[tB=I].
  legal_mode='no_triangle'   : a colour class is "legal" iff it contains no
                               simple 3-cycle (4-cycles wrongly allowed).
  legal_mode='parallel_merge': a colour class is "legal" iff its simple support
                               (parallel edges merged into one) is acyclic
                               (parallel edges of one colour wrongly allowed).

All arithmetic is exact integer arithmetic.
"""

import sys

# ---------------------------------------------------------------------------
# type codes
# ---------------------------------------------------------------------------
S, T1, T2, P, I = 0, 1, 2, 3, 4
TYPE_NAMES = {S: 'S', T1: 'T1', T2: 'T2', P: 'P', I: 'I'}
TYPE_CODES = {v: k for k, v in TYPE_NAMES.items()}
ALL_TYPES = (S, T1, T2, P, I)

# ---------------------------------------------------------------------------
# eta tables
# ---------------------------------------------------------------------------
_ETA_NORMAL = [[0] * 5 for _ in range(5)]
_ETA_NORMAL[S][I] = 1
_ETA_NORMAL[T1][T2] = -1
for _x in (S, T1, T2, P):
    _ETA_NORMAL[P][_x] = -1

_ETA_BAD_PI = [[0] * 5 for _ in range(5)]
_ETA_BAD_PI[S][I] = 1
_ETA_BAD_PI[T1][T2] = -1
_ETA_BAD_PI[P][I] = -1

_ETA_TABLES = {'normal': _ETA_NORMAL, 'bad_PI': _ETA_BAD_PI}


def eta_value(tA, tB, eta_mode='normal'):
    """eta(tA,tB) for one of the eta tables."""
    return _ETA_TABLES[eta_mode][tA][tB]


# ---------------------------------------------------------------------------
# graph container / basic helpers
# ---------------------------------------------------------------------------
class Graph:
    """Loopless labelled multigraph with three distinct terminals."""

    __slots__ = ('n', 'edges', 'g', 'a', 'b')

    def __init__(self, n, edges, g, a, b):
        self.n = int(n)
        self.edges = [(int(u), int(v)) for (u, v) in edges]
        self.g, self.a, self.b = int(g), int(a), int(b)
        if len({self.g, self.a, self.b}) != 3:
            raise ValueError('terminals not pairwise distinct')
        for v in (self.g, self.a, self.b):
            if not (0 <= v < self.n):
                raise ValueError('terminal out of range')
        for (u, v) in self.edges:
            if not (0 <= u < self.n and 0 <= v < self.n):
                raise ValueError('edge endpoint out of range')
            if u == v:
                raise ValueError('self-loop not allowed')

    def __repr__(self):
        return ('Graph(n=%d, edges=%r, g=%d, a=%d, b=%d)'
                % (self.n, self.edges, self.g, self.a, self.b))

    def to_json(self):
        return {'n': self.n, 'edges': [list(e) for e in self.edges],
                'g': self.g, 'a': self.a, 'b': self.b}


def remove_vertex(G, z):
    """U - z: delete vertex z and all its incident edges; relabel remaining
    vertices to 0..n-2 in increasing old-label order.  z must be non-terminal
    (callers guarantee it); terminals are remapped along with the vertices."""
    if z in (G.g, G.a, G.b):
        raise ValueError('remove_vertex on a terminal')
    if not (0 <= z < G.n):
        raise ValueError('vertex out of range')
    remap = {}
    nxt = 0
    for v in range(G.n):
        if v == z:
            continue
        remap[v] = nxt
        nxt += 1
    edges = [(remap[u], remap[v]) for (u, v) in G.edges if u != z and v != z]
    return Graph(nxt, edges, remap[G.g], remap[G.a], remap[G.b])


def add_edge(G, x, y):
    """Add one more labelled edge x-y (parallel to an existing one if any)."""
    return Graph(G.n, list(G.edges) + [(x, y)], G.g, G.a, G.b)


def remove_edge(G, idx):
    """Delete the labelled edge with index idx; vertex set unchanged."""
    if not (0 <= idx < len(G.edges)):
        raise ValueError('edge index out of range')
    edges = [e for i, e in enumerate(G.edges) if i != idx]
    return Graph(G.n, edges, G.g, G.a, G.b)


def type_from_roots(rg, ra, rb):
    if rg == ra:
        return I if rg == rb else T1
    if rg == rb:
        return T2
    if ra == rb:
        return P
    return S


def buckets_to_named(buckets):
    """int-pair keyed dict -> {'tA,tB': count} for JSON, omitting zeros."""
    out = {}
    for ta in ALL_TYPES:
        for tb in ALL_TYPES:
            c = buckets.get((ta, tb), 0)
            if c:
                out['%s,%s' % (TYPE_NAMES[ta], TYPE_NAMES[tb])] = c
    return out


def named_buckets_get(buckets_named, name_pair):
    return buckets_named.get(name_pair, 0)


# ---------------------------------------------------------------------------
# engine 1: bitmask brute force + plain DSU
# ---------------------------------------------------------------------------
def _find_ph(par, x):
    """find with path halving (plain DSU used by engine 1)."""
    while par[x] != x:
        par[x] = par[par[x]]
        x = par[x]
    return x


def _simple_adjacency(n, pairs):
    adj = [set() for _ in range(n)]
    for (u, v) in pairs:
        adj[u].add(v)
        adj[v].add(u)
    return adj


def _has_simple_triangle(n, pairs):
    adj = _simple_adjacency(n, pairs)
    for u in range(n):
        au = adj[u]
        for v in au:
            if v > u and (au & adj[v]):
                return True
    return False


def _simple_support_acyclic(n, pairs):
    par = list(range(n))

    def f(x):
        while par[x] != x:
            x = par[x]
        return x

    for (u, v) in pairs:
        ru, rv = f(u), f(v)
        if ru == rv:
            return False
        par[ru] = rv
    return True


def _legal_special(n, E, mask, legal_mode):
    """Wrong-definition legality checks used only by the broken variants."""
    if legal_mode == 'no_triangle':
        for want in (1, 0):
            pairs = [(u, v) for i, (u, v) in enumerate(E)
                     if ((mask >> i) & 1) == want]
            if _has_simple_triangle(n, pairs):
                return False
        return True
    if legal_mode == 'parallel_merge':
        for want in (1, 0):
            pairs = {(min(u, v), max(u, v)) for i, (u, v) in enumerate(E)
                     if ((mask >> i) & 1) == want}
            if not _simple_support_acyclic(n, pairs):
                return False
        return True
    raise ValueError('unknown legal mode %r' % (legal_mode,))


def solve_bitmask(G, eta_mode='normal', legal_mode='normal'):
    """Independent engine 1.  Enumerates all 2^m labelled edge 2-colourings.

    Returns (S, buckets, n_legal) where buckets is a dict
    {(tA_code, tB_code): count} over legal colourings.
    """
    n, E, m = G.n, G.edges, len(G.edges)
    g, a, b = G.g, G.a, G.b
    eta_tab = _ETA_TABLES[eta_mode]
    total = 0
    buckets = {}
    n_legal = 0
    for mask in range(1 << m):
        if legal_mode == 'normal':
            pa = list(range(n))
            pb = list(range(n))
            ok = True
            for i in range(m):
                u, v = E[i]
                if (mask >> i) & 1:
                    ru = _find_ph(pa, u)
                    rv = _find_ph(pa, v)
                    if ru == rv:
                        ok = False
                        break
                    pa[ru] = rv
                else:
                    ru = _find_ph(pb, u)
                    rv = _find_ph(pb, v)
                    if ru == rv:
                        ok = False
                        break
                    pb[ru] = rv
            if not ok:
                continue
        else:
            if not _legal_special(n, E, mask, legal_mode):
                continue
            # types are still computed from the two colour classes
            pa = list(range(n))
            pb = list(range(n))
            for i in range(m):
                u, v = E[i]
                par = pa if ((mask >> i) & 1) else pb
                ru = _find_ph(par, u)
                rv = _find_ph(par, v)
                if ru != rv:
                    par[ru] = rv
        ta = type_from_roots(_find_ph(pa, g), _find_ph(pa, a), _find_ph(pa, b))
        tb = type_from_roots(_find_ph(pb, g), _find_ph(pb, a), _find_ph(pb, b))
        buckets[(ta, tb)] = buckets.get((ta, tb), 0) + 1
        n_legal += 1
        total += eta_tab[ta][tb]
    return total, buckets, n_legal


# ---------------------------------------------------------------------------
# engine 2: DFS over labelled edges + two rollback DSUs
# ---------------------------------------------------------------------------
def solve_dfs(G, eta_mode='normal'):
    """Independent engine 2 (rollback DSU, union by size, no compression).

    Returns (S, buckets, n_legal); buckets keyed by (tA_code, tB_code).
    """
    n, E, m = G.n, G.edges, len(G.edges)
    g, a, b = G.g, G.a, G.b
    eta_tab = _ETA_TABLES[eta_mode]

    parA = list(range(n))
    szA = [1] * n
    parB = list(range(n))
    szB = [1] * n
    histA = []
    histB = []

    cnt = [0] * 25
    tally = [0, 0]  # [S, n_legal]

    def find(par, x):
        while par[x] != x:
            x = par[x]
        return x

    def union(par, sz, hist, u, v):
        ru = find(par, u)
        rv = find(par, v)
        if ru == rv:
            return False
        if sz[ru] < sz[rv]:
            ru, rv = rv, ru
        par[rv] = ru
        sz[ru] += sz[rv]
        hist.append((rv, ru, sz[rv]))
        return True

    def undo(par, sz, hist, mark):
        while len(hist) > mark:
            rv, ru, s = hist.pop()
            par[rv] = rv
            sz[ru] -= s

    def dfs(i):
        if i == m:
            ta = type_from_roots(find(parA, g), find(parA, a), find(parA, b))
            tb = type_from_roots(find(parB, g), find(parB, a), find(parB, b))
            cnt[ta * 5 + tb] += 1
            tally[0] += eta_tab[ta][tb]
            tally[1] += 1
            return
        u, v = E[i]
        mark = len(histA)
        if union(parA, szA, histA, u, v):
            dfs(i + 1)
        undo(parA, szA, histA, mark)
        mark = len(histB)
        if union(parB, szB, histB, u, v):
            dfs(i + 1)
        undo(parB, szB, histB, mark)

    old_limit = sys.getrecursionlimit()
    need = m + 100
    if need > old_limit:
        sys.setrecursionlimit(need)
    try:
        dfs(0)
    finally:
        if need > old_limit:
            sys.setrecursionlimit(old_limit)

    buckets = {}
    for ta in ALL_TYPES:
        for tb in ALL_TYPES:
            c = cnt[ta * 5 + tb]
            if c:
                buckets[(ta, tb)] = c
    return tally[0], buckets, tally[1]


# ---------------------------------------------------------------------------
# small independent consistency helpers
# ---------------------------------------------------------------------------
def check_bucket_colour_swap_symmetry(buckets):
    """The colour swap (A,B)->(B,A) is a bijection on legal colourings and
    swaps tA,tB, hence c[X,Y] == c[Y,X] must hold for every graph.  Returns
    the list of violated pairs (empty == pass)."""
    bad = []
    for ta in ALL_TYPES:
        for tb in ALL_TYPES:
            if buckets.get((ta, tb), 0) != buckets.get((tb, ta), 0):
                bad.append(((TYPE_NAMES[ta], TYPE_NAMES[tb]),
                            buckets.get((ta, tb), 0),
                            buckets.get((tb, ta), 0)))
    return bad


def check_graph_wellformed(G):
    seen = set()
    for e in G.edges:
        key = (min(e), max(e))
        seen.add(key)
    assert len({G.g, G.a, G.b}) == 3
    for u, v in G.edges:
        assert u != v
        assert 0 <= u < G.n and 0 <= v < G.n
    return True