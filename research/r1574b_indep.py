#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
R1574b: INDEPENDENT implementation (boundary-solver teammate).
Written from scratch: DSU forest test + brute-force mask enumeration (+ a
rollback-DSU DFS enumerator for larger n, cross-checked against masks).

Object: simple/multi undirected graph G on vertices 0..n-1, 3 terminals
(0,1,2).  A colouring is an ordered pair (A,B) with A u B = E, A n B = 0.
Legal <=> both A and B are forests (on all n vertices).
Known: if both forests then c(A)+c(B) = 2n - |E|.
At the boundary |E| = 2n-4 we get c(A)+c(B) = 4.

type(A) in {I, T1, T2, P, S}: I: all 3 terminals in one A-component,
T1: t0~t1 only, T2: t0~t2 only, P: t1~t2 only, S: no two terminals connected.
M[sa][sb] = #ordered legal colourings with type(A)=sa, type(B)=sb.
N_SI = M[S][I]                        (ordered, i.e. (A,B) with A of type S, B of type I)
NEG  = M[P][T1] + M[P][T2] + M[T1][T2]   (ordered cross pairs)
Delta = N_SI - NEG.
Unordered form (must agree):
 Delta = M[S][I] - (M[P][T1]+M[T1][P]+M[P][T2]+M[T2][P]+M[T1][T2]+M[T2][T1])//2
"""
import itertools
import random
import sys
from collections import Counter

TYPES = ("S", "T1", "T2", "P", "I")
IDX = {t: i for i, t in enumerate(TYPES)}
CMIN = {"S": 3, "T1": 2, "T2": 2, "P": 2, "I": 1}


def type_of(lab, terms=(0, 1, 2)):
    """lab = list of component labels (one per vertex)."""
    a, b, c = (lab[terms[i]] for i in range(3))
    if a == b == c:
        return "I"
    if a == b:
        return "T1"
    if a == c:
        return "T2"
    if b == c:
        return "P"
    return "S"


def lab_forest(n, edges, mask):
    """Return (is_forest, component_labels) for edge subset given by mask."""
    par = list(range(n))

    def find(x):
        while par[x] != x:
            par[x] = par[par[x]]
            x = par[x]
        return x

    for i, (u, v) in enumerate(edges):
        if (mask >> i) & 1:
            a, b = find(u), find(v)
            if a == b:
                return False, None
            par[a] = b
    lab = [find(x) for x in range(n)]
    return True, lab


# --------------------------------------------------------------------------
# 1) mask enumeration (primary gate for n <= 9)
# --------------------------------------------------------------------------
def analyze_mask(n, edges, terms=(0, 1, 2), want_cpairs=False):
    m = len(edges)
    full = (1 << m) - 1
    M = [[0] * 5 for _ in range(5)]
    cpairs = Counter()          # (cA, cB) histogram
    nt = 0
    level_bad = 0
    for mask in range(1 << m):
        okA, labA = lab_forest(n, edges, mask)
        if not okA:
            continue
        okB, labB = lab_forest(n, edges, full ^ mask)
        if not okB:
            continue
        nt += 1
        cA = len(set(labA))
        cB = len(set(labB))
        if cA + cB != 2 * n - m:
            level_bad += 1
        cpairs[(cA, cB)] += 1
        M[IDX[type_of(labA, terms)]][IDX[type_of(labB, terms)]] += 1
    return _finish(n, edges, M, nt, level_bad, cpairs if want_cpairs else None)


# --------------------------------------------------------------------------
# 2) rollback-DSU DFS enumerator (for n = 10, 11)
# --------------------------------------------------------------------------
class RB:
    __slots__ = ("par", "sz", "hist")

    def __init__(self, n):
        self.par = list(range(n))
        self.sz = [1] * n
        self.hist = []

    def find(self, x):
        par = self.par
        while par[x] != x:
            x = par[x]
        return x

    def union(self, a, b):
        par, sz = self.par, self.sz
        a, b = self.find(a), self.find(b)
        if a == b:
            return False
        if sz[a] < sz[b]:
            a, b = b, a
        par[b] = a
        sz[a] += sz[b]
        self.hist.append((b, a, sz[b]))
        return True

    def undo(self, mark):
        par, sz = self.par, self.sz
        while len(self.hist) > mark:
            b, a, sb = self.hist.pop()
            par[b] = b
            sz[a] -= sb

    def labels(self, n):
        return [self.find(i) for i in range(n)]


def analyze_dfs(n, edges, terms=(0, 1, 2), want_cpairs=False):
    m = len(edges)
    dA, dB = RB(n), RB(n)
    M = [[0] * 5 for _ in range(5)]
    cpairs = Counter()
    state = {"nt": 0, "bad": 0}

    def rec(i):
        if i == m:
            state["nt"] += 1
            labA = dA.labels(n)
            labB = dB.labels(n)
            cA = len(set(labA))
            cB = len(set(labB))
            if cA + cB != 2 * n - m:
                state["bad"] += 1
            cpairs[(cA, cB)] += 1
            M[IDX[type_of(labA, terms)]][IDX[type_of(labB, terms)]] += 1
            return
        u, v = edges[i]
        for ds in (dA, dB):
            mk = len(ds.hist)
            if ds.union(u, v):
                rec(i + 1)
                ds.undo(mk)

    rec(0)
    return _finish(n, edges, M, state["nt"], state["bad"],
                   cpairs if want_cpairs else None)


# --------------------------------------------------------------------------
# summary
# --------------------------------------------------------------------------
def _finish(n, edges, M, nt, level_bad, cpairs):
    nSI = M[IDX["S"]][IDX["I"]]
    neg = M[IDX["P"]][IDX["T1"]] + M[IDX["P"]][IDX["T2"]] + M[IDX["T1"]][IDX["T2"]]
    sym = sum(M[IDX[a]][IDX[b]] for a in ("P", "T1", "T2")
              for b in ("P", "T1", "T2") if a < b)
    asym = sym * 2
    delta_u = nSI - asym // 2
    # tight part: only entries with cmin sum == 4 and actual component counts minimal
    tight = []
    for ia in range(5):
        for ib in range(5):
            a, b = TYPES[ia], TYPES[ib]
            if CMIN[a] + CMIN[b] == 4 and M[ia][ib]:
                tight.append((a, b, M[ia][ib]))
    return dict(n=n, m=len(edges), edges=[list(e) for e in edges],
                nt=nt, level_bad=level_bad,
                delta=nSI - neg, nSI=nSI, neg=neg,
                delta_unord=delta_u, asym=asym,
                M={f"{a}|{b}": M[IDX[a]][IDX[b]] for a in TYPES for b in TYPES},
                symmetric=all(M[ia][ib] == M[ib][ia] for ia in range(5) for ib in range(5)),
                tight=tight, cpairs=dict(cpairs) if cpairs else None)


def delta_of(n, edges, terms=(0, 1, 2)):
    r = analyze_dfs(n, edges, terms)
    return r["delta"], r
