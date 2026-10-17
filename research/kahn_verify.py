"""
Independent exact engine for the compensation inequality / graphic-matroid Rayleigh (Kahn) check.

Design: Z_G(w) = sum over CONNECTED PARTITIONS pi of V of  prod_B (weighted spanning-tree sum of G[B]).
For uniform t:  Z_G(t) = sum_pi  prod_B  t^{|B|-1} tau(G[B]).
This is a DIFFERENT algorithmic path than research/na_compensation*.py (which enumerate forests).
Cross-validation value comes from the different enumeration space (Bell(n) vs #forests).

All source ASCII-only (per convention D-79). No file writes except optional JSON.
"""
import sys
import itertools
from functools import lru_cache
import numpy as np


# ----------------------------------------------------------------------------
# exact integer determinant (Bareiss, fraction-free)
# ----------------------------------------------------------------------------
def det_bareiss(A):
    n = len(A)
    if n == 0:
        return 1
    A = [row[:] for row in A]
    sign = 1
    prev = 1
    for k in range(n - 1):
        if A[k][k] == 0:
            piv = -1
            for i in range(k + 1, n):
                if A[i][k] != 0:
                    piv = i
                    break
            if piv < 0:
                return 0
            A[k], A[piv] = A[piv], A[k]
            sign = -sign
        for i in range(k + 1, n):
            aik = A[i][k]
            akk = A[k][k]
            # NOTE: no zero-skip shortcut here -- Bareiss must rescale by the pivot even when aik==0
            for j in range(k + 1, n):
                A[i][j] = (A[i][j] * akk - aik * A[k][j]) // prev
        prev = A[k][k]
        for i in range(k + 1, n):
            A[i][k] = 0
    return sign * A[n - 1][n - 1]


# ----------------------------------------------------------------------------
# set partitions of range(n)  (generator)
# ----------------------------------------------------------------------------
def set_partitions(n):
    """Yield partitions of range(n) as list of tuples of vertices."""
    if n == 0:
        yield []
        return
    # recursive: partition of [0..n-1] = block containing 0 + partition of rest
    def rec(rem):
        if not rem:
            yield []
            return
        first = rem[0]
        rest = rem[1:]
        # first forms a block with any subset S of rest
        m = len(rest)
        for mask in range(1 << m):
            blk = (first,) + tuple(rest[i] for i in range(m) if mask >> i & 1)
            remaining = [x for i, x in enumerate(rest) if not (mask >> i & 1)]
            for sub in rec(remaining):
                yield [blk] + sub
    for p in rec(list(range(n))):
        yield p


class GraphEngine:
    """Multigraph on n vertices. edges = list of (a,b). Optional weights."""

    def __init__(self, n, edges, weights=None):
        self.n = n
        self.edges = list(edges)
        self.weights = list(weights) if weights is not None else None
        # adjacency restricted to blocks, cached
        self._tau_cache = {}
        self._conn_cache = {}

    # -- weighted spanning-tree sum of induced subgraph on block (exact int if weights None)
    def block_wst(self, block):
        key = block
        if key in self._tau_cache:
            return self._tau_cache[key]
        k = len(block)
        if k <= 1:
            self._tau_cache[key] = 1
            return 1
        idx = {v: i for i, v in enumerate(block)}
        L = [[0] * k for _ in range(k)]
        for ei, (a, b) in enumerate(self.edges):
            ia = idx.get(a, -1)
            ib = idx.get(b, -1)
            if ia < 0 or ib < 0:
                continue
            w = 1 if self.weights is None else self.weights[ei]
            L[ia][ia] += w
            L[ib][ib] += w
            L[ia][ib] -= w
            L[ib][ia] -= w
        M = [[L[i][j] for j in range(k - 1)] for i in range(k - 1)]
        if self.weights is None:
            val = det_bareiss(M)
        else:
            val = np.linalg.det(np.array(M, dtype=float))
        self._tau_cache[key] = val
        return val

    def block_connected(self, block):
        key = block
        if key in self._conn_cache:
            return self._conn_cache[key]
        if len(block) <= 1:
            self._conn_cache[key] = True
            return True
        adj = {v: set() for v in block}
        for (a, b) in self.edges:
            if a in adj and b in adj:
                adj[a].add(b)
                adj[b].add(a)
        start = block[0]
        seen = {start}
        stack = [start]
        while stack:
            x = stack.pop()
            for y in adj[x]:
                if y not in seen:
                    seen.add(y)
                    stack.append(y)
        ok = len(seen) == len(block)
        self._conn_cache[key] = ok
        return ok

    # -- full polynomial Z_G(t) for uniform weight (integer coeffs, index = t-degree)
    def Z_poly_uniform(self):
        n = self.n
        coeffs = [0] * (n + 1)
        for pi in set_partitions(n):
            prod = 1
            deg = 0
            ok = True
            for blk in pi:
                if not self.block_connected(blk):
                    ok = False
                    break
                prod *= self.block_wst(blk)
                deg += len(blk) - 1
            if ok:
                coeffs[deg] += prod
        # trim
        while len(coeffs) > 1 and coeffs[-1] == 0:
            coeffs.pop()
        return np.array(coeffs, dtype=object)

    # -- class-resolved: terminals (u,v,a,b)
    #    returns (ZnegX, ZnegY, Zbad) as integer coeff arrays (uniform weight)
    def class_polys_uniform(self, u, v, a, b):
        n = self.n
        ZX = [0] * (n + 1)
        ZY = [0] * (n + 1)
        ZB = [0] * (n + 1)
        for pi in set_partitions(n):
            prod = 1
            deg = 0
            ok = True
            for blk in pi:
                if not self.block_connected(blk):
                    ok = False
                    break
                prod *= self.block_wst(blk)
                deg += len(blk) - 1
            if not ok:
                continue
            # locate terminal blocks
            lab = {}
            for i, blk in enumerate(pi):
                for x in blk:
                    lab[x] = i
            cu, cv, ca, cb = lab[u], lab[v], lab[a], lab[b]
            X = (cu == cv)
            Y = (ca == cb)
            if not X:
                ZX[deg] += prod
            if not Y:
                ZY[deg] += prod
            if (not X) and (not Y):
                cross1 = (cu == ca) and (cv == cb)
                cross2 = (cu == cb) and (cv == ca)
                if not (cross1 or cross2):
                    ZB[deg] += prod
        return (np.array(ZX, dtype=object), np.array(ZY, dtype=object), np.array(ZB, dtype=object))


def poly_trim(p):
    p = list(p)
    while len(p) > 1 and p[-1] == 0:
        p.pop()
    return np.array(p, dtype=object)


def poly_mul(p, q):
    p = list(p)
    q = list(q)
    r = [0] * (len(p) + len(q) - 1)
    for i, a in enumerate(p):
        if a == 0:
            continue
        for j, b in enumerate(q):
            if b == 0:
                continue
            r[i + j] += a * b
    return np.array(r, dtype=object)


def poly_sub(p, q):
    n = max(len(p), len(q))
    r = [0] * n
    for i in range(n):
        a = p[i] if i < len(p) else 0
        b = q[i] if i < len(q) else 0
        r[i] = a - b
    return np.array(r, dtype=object)


def compensation_check_uniform(n, edges, u, v, a, b, verbose=False):
    g = GraphEngine(n, edges)
    Z = g.Z_poly_uniform()
    ZX, ZY, ZB = g.class_polys_uniform(u, v, a, b)
    N = poly_sub(poly_mul(ZX, ZY), poly_mul(ZB, Z))
    negs = [i for i, c in enumerate(N) if c < 0]
    if verbose:
        print("  N =", list(N))
    return N, negs
