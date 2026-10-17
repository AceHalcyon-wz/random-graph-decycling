"""R1337 -- Level-3 (adjacent-pair Rayleigh) five-class machine.

Object.  N = (V,E,w) a network with a marked triple (p0,p1,p2).  Every forest
F of N induces a partition of {p0,p1,p2}; the five classes are

    S  = 0|1|2      T1 = 01|2      T2 = 02|1      P = 0|12      J = 012

and Z = S+T1+T2+P+J is the (weighted) forest sum.  The Level-3 polynomial is

    D := (T1+P)(T2+P) - S(J-P).

Structure verified by this module (all gates exact integer polynomials):
  (i)   four algebraic forms of D coincide
  (ii)  D = Z(N/p0p1) * Z(N/p0p2) - Z(N) * Z(N/p0p1p2)   (contraction form)
  (iii) D = Delta_{e,f}(N+e+f) for the two ADJACENT ghost edges
        e=(p0,p1), f=(p0,p2); independent of the ghost weights
  (iv)  deletion-contraction recursion  D(N+e) = D(N) + w B + w^2 D(N/e)

Edges are carried as (index, u, v): contraction keeps the index and drops
loops, so all polynomials stay in the SAME variable set (index = exponent
slot).  Polynomials: dict  exponent-tuple -> int.
"""
from __future__ import annotations

import itertools
import random
import sys
from fractions import Fraction

KEYS = ("S", "T1", "T2", "P", "J")


# --------------------------------------------------------------- polynomials
def padd(a, b):
    out = dict(a)
    for k, v in b.items():
        nv = out.get(k, 0) + v
        if nv:
            out[k] = nv
        else:
            out.pop(k, None)
    return out


def pmul(a, b):
    out = {}
    for ka, va in a.items():
        for kb, vb in b.items():
            k = tuple(x + y for x, y in zip(ka, kb))
            out[k] = out.get(k, 0) + va * vb
    return {k: v for k, v in out.items() if v}


def pneg(a):
    return {k: -v for k, v in a.items()}


def pscale(a, n):
    return {k: n * v for k, v in a.items() if n * v}


def ppad_left(a, i):
    return {(i,) + k: v for k, v in a.items()}


def ppad_right(a, i):
    return {k + (i,): v for k, v in a.items()}


def min_coeff(p):
    return min(p.values()) if p else 0


# ------------------------------------------------------------------ networks
def _find(par, x):
    while par[x] != x:
        x = par[x]
    return x


def class_sums(nv, edges, marked, nvar):
    """edges: list of (idx,u,v); nvar = number of exponent slots."""
    acc = {k: {} for k in KEYS}
    p0, p1, p2 = marked
    ne = len(edges)
    for mask in range(1 << ne):
        par = list(range(nv))
        ok = True
        exps = [0] * nvar
        for i in range(ne):
            if (mask >> i) & 1:
                _, u, v = edges[i]
                if u == v:
                    ok = False
                    break
                a, b = _find(par, u), _find(par, v)
                if a == b:
                    ok = False
                    break
                par[a] = b
                exps[edges[i][0]] = 1
        if not ok:
            continue
        r0, r1, r2 = _find(par, p0), _find(par, p1), _find(par, p2)
        if r0 == r1 and r1 == r2:
            k = "J"
        elif r0 != r1 and r0 != r2 and r1 != r2:
            k = "S"
        elif r0 == r1:
            k = "T1"
        elif r0 == r2:
            k = "T2"
        else:
            k = "P"
        key = tuple(exps)
        acc[k][key] = acc[k].get(key, 0) + 1
    return acc


def forest_sum(nv, edges, nvar):
    out = {}
    ne = len(edges)
    for mask in range(1 << ne):
        par = list(range(nv))
        ok = True
        exps = [0] * nvar
        for i in range(ne):
            if (mask >> i) & 1:
                _, u, v = edges[i]
                if u == v:
                    ok = False
                    break
                a, b = _find(par, u), _find(par, v)
                if a == b:
                    ok = False
                    break
                par[a] = b
                exps[edges[i][0]] = 1
        if not ok:
            continue
        key = tuple(exps)
        out[key] = out.get(key, 0) + 1
    return out


def contract(nv, edges, marked, pair):
    """merge the two vertices `pair`; keep edge indices, drop loops."""
    x, y = pair
    hi = max(x, y)
    lo = min(x, y)
    live = [v for v in range(nv) if v != hi]
    rel = {v: i for i, v in enumerate(live)}
    mp = {v: rel[lo if v == hi else v] for v in range(nv)}
    ne = [(idx, mp[u], mp[v]) for (idx, u, v) in edges if mp[u] != mp[v]]
    return len(live), ne, tuple(mp[t] for t in marked)


# ------------------------------------------------------------------- D forms
def zsum(c):
    out = {}
    for k in KEYS:
        out = padd(out, c[k])
    return out


def D_form1(c):
    return padd(pmul(padd(c["T1"], c["P"]), padd(c["T2"], c["P"])),
                pneg(pmul(c["S"], padd(c["J"], pneg(c["P"])))))


def D_form2(c):
    Z = zsum(c)
    return padd(padd(pmul(c["T1"], c["T2"]), pmul(c["P"], padd(Z, pneg(c["J"])))),
                pneg(pmul(c["S"], c["J"])))


def D_form3(c):
    Z = zsum(c)
    return padd(pmul(padd(c["T1"], c["J"]), padd(c["T2"], c["J"])),
                pneg(pmul(padd(c["J"], pneg(c["P"])), Z)))


def D_form4(c):
    Z = zsum(c)
    A2 = padd(padd(c["S"], c["T2"]), c["P"])
    A1 = padd(padd(c["S"], c["T1"]), c["P"])
    return padd(pmul(A2, A1), pneg(pmul(c["S"], Z)))


def Dof(c):
    return D_form1(c)


def A_of(c):
    """A2 = p0!~p1 , A1 = p0!~p2"""
    return (padd(padd(c["S"], c["T2"]), c["P"]),
            padd(padd(c["S"], c["T1"]), c["P"]))


# ---------------------------------------------------------------------- gates
def gate_identities():
    import sympy as sp
    S, T1, T2, P, J = sp.symbols("S T1 T2 P J")
    Z = S + T1 + T2 + P + J
    f1 = (T1 + P) * (T2 + P) - S * (J - P)
    f2 = T1 * T2 + P * (Z - J) - S * J
    f3 = (T1 + J) * (T2 + J) - (J - P) * Z
    f4 = (S + T2 + P) * (S + T1 + P) - S * Z
    ok = all(sp.expand(a - b) == 0 for a, b in [(f1, f2), (f1, f3), (f1, f4)])
    print("gate identities (4 forms coincide):", "PASS" if ok else "FAIL")
    return ok


def gate_contraction_form(nv, edges, marked):
    """D = Z(N/p0p1) Z(N/p0p2) - Z(N) Z(N/p0p1p2)."""
    nvar = max(i for i, _, _ in edges) + 1 if edges else 0
    c = class_sums(nv, edges, marked, nvar)
    D = Dof(c)
    Zn = forest_sum(nv, edges, nvar)
    p0, p1, p2 = marked
    n1, e1, m1 = contract(nv, edges, marked, (p0, p1))
    Za = forest_sum(n1, e1, nvar)
    n2, e2, m2 = contract(nv, edges, marked, (p0, p2))
    Zb = forest_sum(n2, e2, nvar)
    n3, e3, m3 = contract(n1, e1, m1, (m1[0], m1[2]))
    Zab = forest_sum(n3, e3, nvar)
    rhs = padd(pmul(Za, Zb), pneg(pmul(Zn, Zab)))
    return padd(D, pneg(rhs)) == {}


def gate_adjacent_rayleigh(nv, edges, marked, idx_e, idx_f):
    """D(N) = Delta_{e,f}(N+e+f) with e=(p0,p1), f=(p0,p2) ghost edges."""
    nvar = max(idx_e, idx_f) + 1
    p0, p1, p2 = marked
    G = list(edges) + [(idx_e, p0, p1), (idx_f, p0, p2)]
    ZG = forest_sum(nv, G, nvar)
    ne, Ge, me = contract(nv, G, marked, (p0, p1))
    Ze = forest_sum(ne, Ge, nvar)
    nf, Gf, mf = contract(nv, G, marked, (p0, p2))
    Zf = forest_sum(nf, Gf, nvar)
    nfe, Gfe, _ = contract(ne, Ge, me, (me[0], me[2]))
    Zef = forest_sum(nfe, Gfe, nvar)
    delta = padd(pmul(Ze, Zf), pneg(pmul(ZG, Zef)))
    c = class_sums(nv, edges, marked, idx_e)  # only original slots
    # pad D with zeros in slots idx_e (and idx_f if larger)
    D = Dof(c)
    pad = nvar - (idx_e)
    Dp = {k + (0,) * pad: v for k, v in D.items()}
    return padd(delta, pneg(Dp)) == {}


def gate_recursion(nv, edges, marked, e, idx_new):
    """D(N+e) = D(N) + w B + w^2 D(N/e)."""
    nvar = idx_new + 1
    G = list(edges) + [(idx_new,) + e]
    cG = class_sums(nv, G, marked, nvar)
    DG = Dof(cG)
    cN = class_sums(nv, edges, marked, idx_new)
    DN = Dof(cN)
    nvc, Ec, mkc = contract(nv, edges, marked, e)
    cC = class_sums(nvc, Ec, mkc, idx_new)
    DC = Dof(cC)

    Z = zsum(cN)
    A2, A1 = A_of(cN)
    Zp = zsum(cC)
    A2p, A1p = A_of(cC)
    B = padd(padd(pmul(A1, A2p), pmul(A1p, A2)),
             pneg(padd(pmul(cN["S"], Zp), pmul(cC["S"], Z))))
    rhs = padd(padd(ppad_right(DN, 0), ppad_right(B, 1)), ppad_right(DC, 2))
    return padd(DG, pneg(rhs)) == {}, B, DN, DC


def max_spanning_forests(nv, edges, nvar):
    """all maximal (by inclusion) forests of the edge set, as index sets."""
    idxs = [i for (i, _, _) in edges]
    out = []
    ne = len(edges)
    for mask in range(1 << ne):
        par = list(range(nv))
        ok = True
        sel = []
        for i in range(ne):
            if (mask >> i) & 1:
                _, u, v = edges[i]
                a, b = _find(par, u), _find(par, v)
                if a == b:
                    ok = False
                    break
                par[a] = b
                sel.append(edges[i][0])
        if not ok:
            continue
        # maximal: every unselected edge has endpoints already connected
        ext = True
        for i in range(ne):
            if not (mask >> i) & 1:
                _, u, v = edges[i]
                if _find(par, u) != _find(par, v):
                    ext = False
                    break
        if ext:
            out.append(sel)
    return out


def scan_sf_decomp(nv, mmax, cap=400):
    """test  D(N) =? sum over maximal spanning forests T of w^{E\\T} D_tree(T)."""
    n = ok = 0
    first_bad = None
    for edges in all_graphs(nv, mmax):
        ie = idx_edges(edges)
        m = len(edges)
        c = class_sums(nv, ie, (0, 1, 2), m)
        D = Dof(c)
        acc = {}
        for T in max_spanning_forests(nv, ie, m):
            sub = [(i, u, v) for (i, u, v) in ie if i in T]
            dT = tree_closed_form(nv, sub, (0, 1, 2), m)
            rest = [i for i in range(m) if i not in T]
            acc = padd(acc, pmul(dT, _poly_W(rest, m)))
        diff = padd(D, pneg(acc))
        if diff == {}:
            ok += 1
        elif first_bad is None:
            first_bad = (edges, sorted(diff.items())[:4])
        n += 1
        if n >= cap:
            break
    return n, ok, first_bad


# ------------------------------------------------- closed form on FORESTS
def _poly_F(idxs, nvar):
    """prod over idxs of (1 + w_i)"""
    out = {}
    out[tuple([0] * nvar)] = 1
    for i in idxs:
        e = [0] * nvar
        e[i] = 1
        out = pmul(out, {tuple([0] * nvar): 1, tuple(e): 1})
    return out


def _poly_W(idxs, nvar):
    e = [0] * nvar
    for i in idxs:
        e[i] += 1
    return {tuple(e): 1}


def _path(adj, s, t):
    from collections import deque
    if s == t:
        return []
    prev = {s: None}
    dq = deque([s])
    while dq:
        x = dq.popleft()
        if x == t:
            break
        for (y, i) in adj[x]:
            if y not in prev:
                prev[y] = (x, i)
                dq.append(y)
    if t not in prev:
        return None
    p = []
    x = t
    while prev[x] is not None:
        y, i = prev[x]
        p.append(i)
        x = y
    return p


def tree_closed_form(nv, edges, marked, nvar):
    """closed form of D for a FOREST network (R1337 tree formula)."""
    p0, p1, p2 = marked
    adj = {v: [] for v in range(nv)}
    for (i, u, v) in edges:
        adj[u].append((v, i))
        adj[v].append((u, i))
    p01 = _path(adj, p0, p1)
    p02 = _path(adj, p0, p2)
    p12 = _path(adj, p1, p2)
    allidx = [i for (i, _, _) in edges]
    FE = _poly_F(allidx, nvar)
    if p01 is None and p02 is None:
        if p12 is None:
            return {}          # three in three different components
        rest = [i for i in allidx if i not in p12]
        return pmul(pmul(FE, _poly_F(rest, nvar)), _poly_W(p12, nvar))
    if p01 is None or p02 is None:
        return {}              # p0 separated from exactly one of p1,p2
    # all three in one tree component:  Y with branch vertex c
    St = set(p01) | set(p02) | set(p12)
    A0 = [i for i in p01 if i in set(p02)]
    A1 = [i for i in p01 if i in set(p12)]
    A2 = [i for i in p02 if i in set(p12)]
    rest = [i for i in allidx if i not in St]
    Fres = _poly_F(rest, nvar)
    t1 = pmul(_poly_F(A1, nvar), _poly_W(A1, nvar))
    t2 = pmul(_poly_F(A2, nvar), _poly_W(A2, nvar))
    t0 = padd(_poly_F(A0, nvar), pneg(_poly_W(A0, nvar)))
    return pmul(pmul(pmul(Fres, Fres), pmul(t1, t2)), pmul(t0, t0))


def is_forest(nv, edges):
    par = list(range(nv))
    for (_, u, v) in edges:
        a, b = _find(par, u), _find(par, v)
        if a == b:
            return False
        par[a] = b
    return True


def scan_tree_form(nv, mmax, cap=4000):
    n = bad = 0
    for edges in all_graphs(nv, mmax):
        if not is_forest(nv, idx_edges(edges)):
            continue
        ie = idx_edges(edges)
        m = len(edges)
        c = class_sums(nv, ie, (0, 1, 2), m)
        D = Dof(c)
        T = tree_closed_form(nv, ie, (0, 1, 2), m)
        if padd(D, pneg(T)) != {}:
            bad += 1
        n += 1
        if n >= cap:
            break
    return n, bad


# -------------------------------------------------------------------- scans
def all_graphs(nv, mmax):
    allp = [(i, j) for i in range(nv) for j in range(i + 1, nv)]
    for k in range(1, min(mmax, len(allp)) + 1):
        for comb in itertools.combinations(allp, k):
            yield list(comb)


def idx_edges(edges):
    return [(i, u, v) for i, (u, v) in enumerate(edges)]


def scan_D(nv, mmax, cap=600):
    n = bad = 0
    worst = 0
    for edges in all_graphs(nv, mmax):
        ie = idx_edges(edges)
        c = class_sums(nv, ie, (0, 1, 2), len(edges))
        mc = min_coeff(Dof(c))
        worst = min(worst, mc)
        bad += (mc < 0)
        n += 1
        if n >= cap:
            break
    return n, bad, worst


def scan_disc(nv, mmax, cap=400):
    n = bad = 0
    worst = 0
    worst_ratio = None
    for edges in all_graphs(nv, mmax):
        ie = idx_edges(edges)
        m = len(edges)
        for e in [(i, j) for i in range(nv) for j in range(i + 1, nv)]:
            ok, B, DN, DC = gate_recursion(nv, ie, (0, 1, 2), e, m)
            if not ok:
                continue
            disc = padd(pscale(pmul(DN, DC), 4), pneg(pmul(B, B)))
            mc = min_coeff(disc)
            worst = min(worst, mc)
            bad += (mc < 0)
            n += 1
            if n >= cap:
                return n, bad, worst
    return n, bad, worst


def classes_numeric(nv, edges, wts, marked):
    """numeric (Fraction) five-class sums; wts: dict idx -> Fraction."""
    acc = dict((k, Fraction(0)) for k in KEYS)
    p0, p1, p2 = marked
    ne = len(edges)
    for mask in range(1 << ne):
        par = list(range(nv))
        ok = True
        w = Fraction(1)
        for i in range(ne):
            if (mask >> i) & 1:
                _, u, v = edges[i]
                a, b = _find(par, u), _find(par, v)
                if a == b:
                    ok = False
                    break
                par[a] = b
                w = w * wts[edges[i][0]]
        if not ok:
            continue
        r0, r1, r2 = _find(par, p0), _find(par, p1), _find(par, p2)
        if r0 == r1 and r1 == r2:
            k = "J"
        elif r0 != r1 and r0 != r2 and r1 != r2:
            k = "S"
        elif r0 == r1:
            k = "T1"
        elif r0 == r2:
            k = "T2"
        else:
            k = "P"
        acc[k] += w
    return acc


def two_term(nv, edges, wts, s, t):
    """(Z^disc, Z^conn) of a two-terminal network."""
    zd = zc = Fraction(0)
    ne = len(edges)
    for mask in range(1 << ne):
        par = list(range(nv))
        ok = True
        w = Fraction(1)
        for i in range(ne):
            if (mask >> i) & 1:
                _, u, v = edges[i]
                a, b = _find(par, u), _find(par, v)
                if a == b:
                    ok = False
                    break
                par[a] = b
                w = w * wts[edges[i][0]]
        if not ok:
            continue
        if _find(par, s) == _find(par, t):
            zc += w
        else:
            zd += w
    return zd, zc


def gate_cut_subst(trials=300, seed=7):
    """2-vertex-cut substitution:  D(N) = (Z_M^disc)^2 * D(H + st of weight c_M)."""
    rng = random.Random(seed)
    nv = 6
    marked = (0, 1, 2)          # inside H
    cut = (3, 4)                # the 2-vertex cut
    M_extra = [5]
    H_verts = [0, 1, 2, 3, 4]
    M_pairs = [(3, 5), (4, 5)]   # the cut edge (3,4) belongs to H, not to M
    H_pairs = [(i, j) for i in H_verts for j in H_verts if i < j]
    ok = 0
    for _ in range(trials):
        me = [p for p in M_pairs if rng.random() < 0.7]
        he = [p for p in H_pairs if rng.random() < 0.5]
        if not me or not he:
            continue
        wts = {}
        N_edges = []
        for (u, v) in me:
            wts[(u, v)] = Fraction(rng.randint(1, 9), rng.randint(1, 9))
            N_edges.append((u, v))
        for (u, v) in he:
            wts[(u, v)] = Fraction(rng.randint(1, 9), rng.randint(1, 9))
            N_edges.append((u, v))
        keyed = [(i, u, v) for i, (u, v) in enumerate(N_edges)]
        wI = {i: wts[(u, v)] for i, (u, v) in enumerate(N_edges)}
        cN = classes_numeric(nv, keyed, wI, marked)
        Z = sum(cN.values())
        A2 = cN["S"] + cN["T2"] + cN["P"]
        A1 = cN["S"] + cN["T1"] + cN["P"]
        DN = A2 * A1 - cN["S"] * Z
        # piece M on {3,4,5}
        nm = len(me)
        Mk = [(i, u, v) for i, (u, v) in enumerate(N_edges) if i < nm]
        zd, zc = two_term(nv, Mk, wI, 3, 4)
        if zd == 0:
            continue
        c = zc / zd
        # H + extra edge (3,4) of weight c
        Hk = [(i, u, v) for i, (u, v) in enumerate(N_edges) if i >= nm]
        Hk2 = list(Hk) + [(-1, 3, 4)]
        wH = dict(wI)
        wH[-1] = c
        cH = classes_numeric(nv, Hk2, wH, marked)
        ZH = sum(cH.values())
        A2H = cH["S"] + cH["T2"] + cH["P"]
        A1H = cH["S"] + cH["T1"] + cH["P"]
        DH = A2H * A1H - cH["S"] * ZH
        if DN == zd * zd * DH:
            ok += 1
        else:
            print("  MISMATCH", me, he, float(DN), float(zd * zd * DH))
            break
    return ok, trials


def gate_hub_cut(trials=200, seed=11):
    """(c) p0 is a cut vertex separating p1 from p2  ==>  D == 0."""
    rng = random.Random(seed)
    ok = 0
    for _ in range(trials):
        # side A : vertices 0,1,3 ; side B : vertices 0,2,4  (share only 0)
        A = [(0, 1), (0, 3), (1, 3)]
        B = [(0, 2), (0, 4), (2, 4)]
        eA = [p for p in A if rng.random() < 0.7]
        eB = [p for p in B if rng.random() < 0.7]
        if not eA or not eB:
            continue
        edges = eA + eB
        wts = {}
        for (u, v) in edges:
            wts[(u, v)] = Fraction(rng.randint(1, 9), rng.randint(1, 9))
        keyed = [(i, u, v) for i, (u, v) in enumerate(edges)]
        wI = {i: wts[(u, v)] for i, (u, v) in enumerate(edges)}
        c = classes_numeric(5, keyed, wI, (0, 1, 2))
        Z = sum(c.values())
        D = (c["S"] + c["T2"] + c["P"]) * (c["S"] + c["T1"] + c["P"]) - c["S"] * Z
        if D == 0:
            ok += 1
        else:
            print("  HUB MISMATCH", edges, float(D))
            break
    return ok


def gate_triangle(trials=200, seed=13):
    """(b) triangle on {p0,p1,p2}:  D = a(1+a) with a = the p1p2 edge."""
    rng = random.Random(seed)
    ok = 0
    for _ in range(trials):
        al = Fraction(rng.randint(1, 9), rng.randint(1, 9))   # (1,2)
        be = Fraction(rng.randint(1, 9), rng.randint(1, 9))   # (0,2)
        ga = Fraction(rng.randint(1, 9), rng.randint(1, 9))   # (0,1)
        keyed = [(0, 1, 2), (1, 0, 2), (2, 0, 1)]
        wI = {0: al, 1: be, 2: ga}
        c = classes_numeric(3, keyed, wI, (0, 1, 2))
        Z = sum(c.values())
        D = (c["S"] + c["T2"] + c["P"]) * (c["S"] + c["T1"] + c["P"]) - c["S"] * Z
        if D == al * (1 + al):
            ok += 1
        else:
            print("  TRI MISMATCH", float(al), float(D))
            break
    return ok


def main():
    which = sys.argv[1] if len(sys.argv) > 1 else "all"
    if which in ("all", "c3"):
        o1 = gate_hub_cut()
        o2 = gate_triangle()
        print("hub-cut D==0: %d ; triangle D=a(1+a): %d" % (o1, o2))
    if which in ("all", "cut"):
        ok, tr = gate_cut_subst()
        print("2-vertex-cut substitution: %d/%d" % (ok, tr))
    if which in ("all", "ident"):
        gate_identities()
    if which in ("all", "gates"):
        nv = 5
        marked = (0, 1, 2)
        tot = okc = okr = okd = 0
        for edges in all_graphs(nv, 6):
            if (0, 1) in edges or (0, 2) in edges:
                continue
            ie = idx_edges(edges)
            m = len(edges)
            tot += 1
            okc += gate_contraction_form(nv, ie, marked)
            okr += gate_adjacent_rayleigh(nv, ie, marked, m, m + 1)
            okd += gate_recursion(nv, ie, marked, (3, 4), m)[0]
            if tot >= 200:
                break
        print("contraction form : %d/%d" % (okc, tot))
        print("adjacent Rayleigh: %d/%d" % (okr, tot))
        print("recursion        : %d/%d" % (okd, tot))
    if which in ("all", "scan"):
        for nv in (4, 5, 6):
            n, bad, worst = scan_D(nv, 7)
            print("D>=0 coeffwise: nv=%d graphs=%d neg=%d worst=%d" % (nv, n, bad, worst))
    if which in ("all", "disc"):
        n, bad, worst = scan_disc(5, 6)
        print("4DD'-B^2>=0 coeffwise: pairs=%d bad=%d worst=%d" % (n, bad, worst))
    if which in ("all", "sf"):
        for nv in (4, 5):
            n, ok, bad = scan_sf_decomp(nv, 6, cap=200)
            print("spanning-forest decomposition: nv=%d graphs=%d match=%d" % (nv, n, ok))
            if bad is not None:
                print("  first mismatch:", bad[0], bad[1])
    if which in ("all", "tree"):
        for nv in (4, 5, 6, 7):
            n, bad = scan_tree_form(nv, nv - 1)
            print("tree closed form: nv=%d forests=%d mismatch=%d" % (nv, n, bad))


if __name__ == "__main__":
    main()
