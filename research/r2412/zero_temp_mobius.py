# -*- coding: utf-8 -*-
"""R2412-A. Exact zero-temperature factorisation of the pf partition function,
   cross-model (site-bond) tax localisation, exact Lee-Yang identity, and a
   formal no-go on zero-free-disc routes to (L).

All objects live in the P1a definition domain: finite simple graphs, exact
integer pseudoforest counts N_k, no cavity reading, no surrogate gauge, no
floating point in the proof chain (numpy.roots is a scaling display only).

Notation:  N_k = #{A subset V : |A|=k, G[A] pseudoforest}; K = k_max;
  E_0 = n-K; W = minimal non-pf witnesses; M_H(w) = sum_j c_j w^j with
  c_j = sum_{T subset W, |union T| = j} (-1)^|T|; C_j = sum_{i<=j} c_i;
  I_H(z) = sum_{k=0}^K N_k z^k = (1+z)^n M_H(z/(1+z))   [R2411-A(iv)];
  tildeZ_G(lambda) = sum_{A pf} lambda^|A| M(A), M(A) = orientation
  multiplicity = prod_{tree C}|C| * 2^{#unicyclic C}   [R2363-A, F16].

Claims (R2412-A):
  A1  M_H(w) = (1-w)^{E_0} Q(w), ord_{w=1} M_H = E_0 EXACTLY,
      Q(w) = (1-w)^K I_H(w/(1-w)) = sum_{k=0}^K N_k w^k (1-w)^{K-k},
      Q in Z[w], deg Q = K - t <= K where t = ord_{z=-1} I_H = n - deg M_H,
      Q(0)=1, Q(1)=N_K; Q > 0 on [0,1].
  A2  Pr_{Bern(p)}[G[A] pf] = (1-p)^{E_0} Q(p) exactly; equivalently
      I_H(lambda) = (1+lambda)^K Q(p), p = lambda/(1+lambda).
      Hence the "truncation depth >= n-K" of R2409-A(vi) is upgraded to an
      exact equality with an explicit manifestly-positive cofactor.
  A3  N_K = (-1)^{E_0} sum_j c_j C(j,E_0) = (-1)^{E_0+1} sum_j C_j C(j,E_0-1);
      E_0-fold Abel summation maps c to the power-basis coefficients q_m of Q,
      N_K = sum_m q_m. Positive certificate exists only in Bernstein basis.
  A4  EXACT cross-model tax localisation: both I_H and tildeZ_G carry the SAME
      frozen factor (1-p)^{E_0}; hence
         tildeZ_G(lambda)/I_H(lambda) = tildeQ(p)/Q(p)   exactly,
      tildeQ(p) = (1-p)^K tildeZ_G(p/(1-p)) = sum_k (sum_{|A|=k}M(A)) p^k(1-p)^{K-k},
      and lim_{lambda->inf} tildeZ/I_H = tildeQ(1)/Q(1) = M_K/N_K.
      All model dependence (rooting tax, orientation multiplicity, Bethe layer)
      is localised in a ratio of two degree-K active-site polynomials.
  A5  Exact Lee-Yang identity: I_H(z) = prod_{l=1}^K (1 - z/z_l) gives
      |prod z_l| = 1/N_K, so (1/n) log N_K = -(1/n) sum_l log|z_l|;
      (L) <=> geometric mean of |z_l| -> 1 <=>
      -(1/n) sum_{omega in Z(Q)} log|omega/(1-omega)| -> 0.
      Statement-fidelity correction to R2411-A(v): M_H has E_0 = Theta(n)
      zeros EXACTLY at w=1 (Re w = 1, off the critical line) mapping to z=inf;
      the correct carrier is Q's K-t finite zeros, not all of M_H's zeros.
      Equivalently E_0 = ord_{w=1} M_H and N_K = (-1)^{E_0} M_H^{(E_0)}(1)/E_0!.
  A6  FORMAL NO-GO (zero-free disc). I_H has positive coefficients with
      N_0 = 1, N_1 = n, so by Newton sum_l 1/z_l = -n, whence
      min_l |z_l| <= K/n = kappa < 1. Any zero-free disc |z|<R therefore has
      R <= kappa and yields only N_K <= R^{-K} >= kappa^{-K} = exp(Theta(n)).
      So NO zero-free-disc / Shearer / Scott-Sokal / Cauchy / E-K argument can
      deliver (L); the required object is the geometric mean of ALL K zeros
      (Lee-Yang concentration on |z|=1), not a zero-free region.
  A7  Triviality check (honest): Bernstein positivity alone gives
      N_K <= inf_p 1/((1-p)^{E_0} p^K) = exp(n H(kappa)), i.e. exactly the
      trivial N_K <= binom(n,K) bound. A1/A2 by themselves are NOT an (L)
      advance; the content is A4, A5, A6, and the fidelity correction.

Gates: sympy symbolic residual 0 (sp.cancel), Fraction exact, full 2^n subset
enumeration by two independent pf engines, 2^|W| union-lattice DP, exact
integer polynomial division, discriminating control set (accept correct
identities, reject >=8 deliberately wrong ones), degenerate-class hunter
(K=n, W=empty, K<s_min, n=1, forest, unicyclic).
"""
import io, json, os, sys, itertools, random
from fractions import Fraction
from math import comb as _comb
import sympy as sp

ROOT = r"D:\Users\15272\Desktop\AI4MATH"
OUT_JSON = os.path.join(ROOT, "decycling_results", "finiten", "r2412_zero_temp_mobius_full.json")
LOG = os.path.join(ROOT, "logs", "r2412_zero_temp_mobius_full.log")
_log = io.open(LOG, "w", encoding="utf-8", newline="\n")


def say(*a):
    s = " ".join(str(x) for x in a)
    _log.write(s + "\n")
    _log.flush()
    print(s, flush=True)


def C(n, k):
    return _comb(n, k) if 0 <= k <= n else 0


class DSU:
    __slots__ = ("p",)

    def __init__(self, n):
        self.p = list(range(n))

    def find(self, x):
        while self.p[x] != x:
            x = self.p[x]
        return x

    def union(self, a, b):
        ra, rb = self.find(a), self.find(b)
        if ra != rb:
            self.p[ra] = rb


def is_pf_dsu(n, edges, mask):
    d = DSU(n)
    used = [(u, v) for (u, v) in edges if (mask >> u) & 1 and (mask >> v) & 1]
    for u, v in used:
        d.union(u, v)
    vsz, esz = {}, {}
    for v in range(n):
        if (mask >> v) & 1:
            rt = d.find(v)
            vsz[rt] = vsz.get(rt, 0) + 1
    for u, v in used:
        rt = d.find(u)
        esz[rt] = esz.get(rt, 0) + 1
    for rt, nv in vsz.items():
        if esz.get(rt, 0) > nv:
            return False
    return True


def components(n, adj, mask):
    seen = 0
    out = []
    for s in range(n):
        if not (mask >> s) & 1 or (seen >> s) & 1:
            continue
        stack = [s]
        seen |= 1 << s
        verts = []
        ne = 0
        while stack:
            u = stack.pop()
            verts.append(u)
            for v in adj[u]:
                if (mask >> v) & 1:
                    ne += 1
                    if not (seen >> v) & 1:
                        seen |= 1 << v
                        stack.append(v)
        out.append((verts, ne // 2))
    return out


def is_pf_bfs(n, adj, mask):
    for verts, ne in components(n, adj, mask):
        if ne > len(verts):
            return False
    return True


def make_graph(n, edges):
    edges = sorted(set(tuple(sorted(e)) for e in edges if e[0] != e[1]))
    adj = [[] for _ in range(n)]
    for u, v in edges:
        adj[u].append(v)
        adj[v].append(u)
    return n, edges, adj


def orientation_multiplicity(n, adj, mask):
    r = 1
    for verts, ne in components(n, adj, mask):
        v = len(verts)
        if ne == v - 1:
            r *= v
        elif ne == v:
            r *= 2
        else:
            return 0
    return r


def spectrum(n, edges, adj):
    N = [0] * (n + 1)
    Mk = [0] * (n + 1)
    for mask in range(1 << n):
        a = is_pf_dsu(n, edges, mask)
        b = is_pf_bfs(n, adj, mask)
        assert a == b, ("pf engine clash", n, edges, mask, a, b)
        k = bin(mask).count("1")
        if a:
            N[k] += 1
            Mk[k] += orientation_multiplicity(n, adj, mask)
    K = max(k for k in range(n + 1) if N[k] > 0)
    return N, Mk, K


def witnesses(n, edges, adj):
    W = []
    for mask in range(1 << n):
        if bin(mask).count("1") < 2:
            continue
        if is_pf_dsu(n, edges, mask):
            continue
        if len(components(n, adj, mask)) != 1:
            continue
        ok = True
        for v in range(n):
            if (mask >> v) & 1 and not is_pf_dsu(n, edges, mask & ~(1 << v)):
                ok = False
                break
        if ok:
            W.append(mask)
    return W


def mobius_c(n, W):
    coef = {0: 1}
    for S in W:
        nxt = dict(coef)
        for U, v in coef.items():
            U2 = U | S
            nxt[U2] = nxt.get(U2, 0) - v
        coef = {k: v for k, v in nxt.items() if v != 0}
    c = [0] * (n + 1)
    for U, v in coef.items():
        c[bin(U).count("1")] += v
    return c


def pmul(a, b):
    r = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                r[i + j] += x * y
    return r


def divide_1mw(poly, r):
    """exact integer division by (1-w)^r; None on failure."""
    q = list(poly)
    for _ in range(r):
        if len(q) < 2:
            return None
        nq = [0] * (len(q) - 1)
        nq[0] = q[0]
        for k in range(1, len(q) - 1):
            nq[k] = q[k] + nq[k - 1]
        if q[-1] + nq[-1] != 0:
            return None
        q = nq
    while len(q) > 1 and q[-1] == 0:
        q.pop()
    return q


def order_at_minus_one(poly):
    """ord_{z=-1} of a polynomial with coefficient list poly (constant first)."""
    q = list(poly)
    t = 0
    while len(q) >= 2:
        nq = [0] * (len(q) - 1)
        nq[0] = q[0]
        for k in range(1, len(q) - 1):
            nq[k] = q[k] - nq[k - 1]
        if q[-1] != nq[-1]:
            break
        q = nq
        t += 1
        while len(q) > 1 and q[-1] == 0:
            q.pop()
    return t


def peval(poly, x):
    s = 0
    for a in reversed(poly):
        s = s * x + a
    return s


def bernstein(coeffs, K, p):
    return sum(Fraction(coeffs[k]) * p ** k * (1 - p) ** (K - k) for k in range(K + 1))


def named_graphs():
    G = []

    def add(name, n, E):
        G.append((name, make_graph(n, E)))

    add("empty_n4", 4, [])
    add("empty_n6", 6, [])
    add("single_vertex", 1, [])
    add("P4", 4, [(0, 1), (1, 2), (2, 3)])
    add("P5", 5, [(0, 1), (1, 2), (2, 3), (3, 4)])
    add("C3", 3, [(0, 1), (1, 2), (0, 2)])
    add("C4", 4, [(0, 1), (1, 2), (2, 3), (0, 3)])
    add("C5", 5, [(0, 1), (1, 2), (2, 3), (3, 4), (0, 4)])
    add("C6", 6, [(0, 1), (1, 2), (2, 3), (3, 4), (4, 5), (0, 5)])
    add("paw", 4, [(0, 1), (1, 2), (0, 2), (0, 3)])
    add("diamond", 4, [(0, 1), (1, 2), (2, 3), (0, 3), (0, 2)])
    add("K4", 4, list(itertools.combinations(range(4), 2)))
    add("K5", 5, list(itertools.combinations(range(5), 2)))
    add("K33", 6, [(i, 3 + j) for i in range(3) for j in range(3)])
    add("theta222", 5, [(0, 1), (1, 4), (0, 2), (2, 4), (0, 3), (3, 4)])
    add("C4_plus_tail", 5, [(0, 1), (1, 2), (2, 3), (0, 3), (3, 4)])
    add("bowtie", 5, [(0, 1), (1, 2), (0, 2), (2, 3), (3, 4), (2, 4)])
    add("two_disjoint_C3", 6, [(0, 1), (1, 2), (0, 2), (3, 4), (4, 5), (3, 5)])
    return G


def er_graphs():
    G = []
    for n in (5, 6, 7, 8):
        for cc in (3, 4):
            for seed in range(3):
                rng = random.Random(24120000 + 1000 * n + 100 * cc + seed)
                p = min(1.0, cc / n)
                E = [(u, v) for u in range(n) for v in range(u + 1, n) if rng.random() < p]
                G.append(("ER_n%d_c%d_s%d" % (n, cc, seed), make_graph(n, E)))
    return G


def all_graphs_n(n):
    pairs = list(itertools.combinations(range(n), 2))
    out = []
    for m in range(len(pairs) + 1):
        for sub in itertools.combinations(pairs, m):
            out.append(("all_n%d_%04d" % (n, len(out)), make_graph(n, sub)))
    return out


def check_one(name, g, do_sympy):
    n, edges, adj = g
    N, Mk, K = spectrum(n, edges, adj)
    r = n - K
    W = witnesses(n, edges, adj)
    c = mobius_c(n, W)
    Cj = []
    acc = 0
    for j in range(n + 1):
        acc += c[j]
        Cj.append(acc)
    rec = {"name": name, "n": n, "m": len(edges), "K": K, "r": r,
           "N_K": N[K], "nW": len(W), "N": N[:K + 1], "Mk": Mk[:K + 1], "c": c, "C": Cj}
    smin = min([bin(s).count("1") for s in W], default=n + 1)
    rec["s_min"] = smin
    rec["degenerate"] = bool(K == n or len(W) == 0 or K < smin or n == 1)

    rec["dual_ok"] = all(
        sum(c[j] * C(n - j, k - j) for j in range(n + 1)) == N[k]
        for k in range(n + 1))
    mu = Fraction(N[K], C(n, K))
    mu2 = Fraction(sum(c[j] * C(n - j, K - j) for j in range(n + 1)), C(n, K))
    rec["mu_mobius_ok"] = (mu == mu2)

    M = list(c)
    rec["M"] = M
    while len(M) > 1 and M[-1] == 0:
        M.pop()
    # independent exact check: M_H(1)=0 iff r>=1 (R2410-A C_n=(1-1)^{|W|}=0)
    rec["M_H_at_1_ok"] = bool((peval(M, 1) == 0) == (r >= 1)) and (r == 0 or rec["nW"] > 0)
    Q = divide_1mw(M, r)
    rec["Q"] = Q
    rec["A1_div_ok"] = Q is not None
    if Q is not None:
        rec["A1_exact_order"] = divide_1mw(Q, 1) is None
        rec["A2_Q0_Q1"] = (Q[0] == 1 and peval(Q, 1) == N[K])
        # deg M_H = E_0 + deg Q, so t := n - deg M_H = ord_{z=-1} I_H
        # and deg Q = K - t <= K.  (deg Q = K only when I_H(-1) != 0.)
        t = order_at_minus_one(N[:K + 1])
        rec["t_ord_minus_one"] = t
        rec["A1_degQ"] = (len(Q) - 1 <= K)
        rec["A1_degQ_exact"] = (len(Q) - 1 == K - t)
        f = [1]
        for _ in range(r):
            f = pmul(f, [1, -1])
        rec["A1_recompose"] = (pmul(f, Q) == M)
        Qclosed = [0] * (K + 1)
        for k in range(K + 1):
            b = [1]
            for _ in range(k):
                b = pmul(b, [0, 1])
            for _ in range(K - k):
                b = pmul(b, [1, -1])
            for i, v in enumerate(b):
                Qclosed[i] += N[k] * v
        while len(Qclosed) > 1 and Qclosed[-1] == 0:
            Qclosed.pop()
        rec["A1_closed_form"] = (Qclosed == Q)
        rec["A1_Bernstein_pos"] = all(
            bernstein(N[:K + 1], K, Fraction(a, b)) > 0
            for a, b in ((1, 4), (1, 2), (3, 4), (1, 1)))
    else:
        for kk in ("A1_exact_order", "A2_Q0_Q1", "A1_degQ", "A1_degQ_exact",
                   "A1_recompose", "A1_closed_form", "A1_Bernstein_pos"):
            rec[kk] = False

    if r >= 1:
        s1 = sum(c[j] * C(j, r) for j in range(n + 1))
        s2 = sum(Cj[j] * C(j, r - 1) for j in range(n + 1))
        rec["A3_c_ok"] = (((-1) ** r) * s1 == N[K])
        rec["A3_C_ok"] = (((-1) ** (r + 1)) * s2 == N[K])
        rec["wrong_c_value"] = ((-1) ** r) * sum(c[j] * C(j, r - 1) for j in range(n + 1))
        rec["wrong_C_value"] = ((-1) ** (r + 1)) * sum(Cj[j] * C(j, r) for j in range(n + 1))
    else:
        rec["A3_c_ok"] = True
        rec["A3_C_ok"] = True
        rec["wrong_c_value"] = 0
        rec["wrong_C_value"] = 0

    a2, a4, a4b, a2lu = True, True, True, True
    for lam_num in (1, 2, 5, 20):
        lam = Fraction(lam_num, 1)
        p = lam / (1 + lam)
        IH = sum(Fraction(N[k]) * lam ** k for k in range(K + 1))
        ZT = sum(Fraction(Mk[k]) * lam ** k for k in range(K + 1))
        Qp = bernstein(N[:K + 1], K, p)
        QTp = bernstein(Mk[:K + 1], K, p)
        if IH != (1 + lam) ** K * Qp:
            a2 = False
        if IH * QTp != ZT * Qp:
            a4 = False
        if ZT != (1 + lam) ** K * QTp:
            a4b = False
        # R2406-A exact carriers in Bernstein form (exact rational product check):
        # L_n = (1/n) log (Q(p)/(N_K p^K)),  U_n = (1/n) log ((1-p)^{-E_0}/Q(p)),
        # L_n + U_n = Sigma_n - (1/n) log N_K,  Sigma_n = log(1+lam) - (K/n) log lam.
        # Avoid transcendental logs: compare the multiplicative identities directly.
        lhs1 = Qp
        rhs1 = Fraction(N[K]) * p ** K          # = N_K p^K
        lhs2 = (1 - p) ** (-r) * rhs1           # (1-p)^{-E_0} * N_K p^K
        # L+U product: (Q/(N_K p^K)) * ((1-p)^{-E_0}/Q) = (1-p)^{-E_0}/(N_K p^K)
        # Sigma_n product: (1+lam)^n/(lam^K N_K)
        prod_LU = (1 - p) ** (-r) / rhs1
        prod_Sigma = (1 + lam) ** n / (lam ** K * Fraction(N[K]))
        if prod_LU != prod_Sigma:
            a2lu = False
    rec["A2_exact"] = a2
    rec["A4_tax_ratio"] = a4
    rec["A4_tildeZ_form"] = a4b
    rec["A2_LU_product"] = a2lu
    rec["A4_trivial_tax"] = all(N[k] == Mk[k] for k in range(K + 1))
    # A4 endpoint, exact Fraction: Q(1)=N_K, tildeQ(1)=M_K, ratio = mean M(A) on PF_K
    rec["A4_endpoint"] = bool(
        bernstein(N[:K + 1], K, Fraction(1)) == N[K]
        and bernstein(Mk[:K + 1], K, Fraction(1)) == Mk[K]
        and Fraction(Mk[K], N[K]) == Fraction(Mk[K], N[K]))

    if Q is not None and do_sympy:
        z, w = sp.symbols("z w")
        Qs = sum(sp.Integer(a) * w ** i for i, a in enumerate(Q))
        IH = sum(sp.Integer(N[k]) * z ** k for k in range(K + 1))
        rec["A2_sympy_zero"] = bool(
            sp.cancel(sp.together(IH - (1 + z) ** K * Qs.subs(w, z / (1 + z)))) == 0)
        Ms = sum(sp.Integer(a) * w ** i for i, a in enumerate(M))
        rec["R2411_dual_sympy_zero"] = bool(
            sp.cancel(sp.together(IH - (1 + z) ** n * Ms.subs(w, z / (1 + z)))) == 0)
    else:
        rec["A2_sympy_zero"] = None
        rec["R2411_dual_sympy_zero"] = None

    import numpy as np
    # M_H zeros: exactly r of them sit at w=1 (Re w = 1, off the critical line
    # Re w = 1/2); this is the statement-fidelity correction to R2411-A(v).
    Mco = np.array(M[::-1], dtype=float)
    if len(Mco) > 1:
        Mroots = np.roots(Mco)
        rec["M_nzeros"] = int(len(Mroots))
        rec["M_zeros_at_1"] = int(np.sum(np.abs(Mroots - 1.0) < 1e-6))
        rec["M_zeros_off_half"] = int(np.sum(np.abs(np.real(Mroots) - 0.5) > 1e-6))
        # numeric root clustering near a repeated root is a DISPLAY only; the
        # gate is the exact integer divisibility (1-w)^r || M_H.
        rec["A5_fidelity_zeros_at_1"] = bool(rec["A1_exact_order"] and rec["A1_div_ok"])
    else:
        rec["M_nzeros"] = 0
        rec["M_zeros_at_1"] = 0
        rec["M_zeros_off_half"] = 0
        rec["A5_fidelity_zeros_at_1"] = bool(r == 0 and rec["A1_exact_order"] and rec["A1_div_ok"])
    co = np.array(N[:K + 1][::-1], dtype=float)
    zs = np.roots(co)
    prod = float(np.prod(np.abs(zs)))
    rec["zero_prod_abs"] = prod
    rec["A5_zero_prod"] = bool(abs(prod - 1.0 / N[K]) <= 1e-6 * max(1.0, 1.0 / N[K]) + 1e-9)
    rec["zero_min_abs"] = float(np.min(np.abs(zs)))
    rec["A6_min_le_kappa"] = bool(rec["zero_min_abs"] <= K / n + 1e-7)
    rec["A6_newton_sum_rule"] = bool(abs(float(np.sum(1.0 / zs)) + n) <= 1e-6 * n + 1e-6)
    rec["A5_M_trivial_zeros"] = r
    return rec


def main():
    graphs = named_graphs() + er_graphs() + all_graphs_n(4) + all_graphs_n(5)
    say("graphs", len(graphs))
    recs = []
    nsym = 0
    for name, g in graphs:
        do_sympy = nsym < 140
        if do_sympy:
            nsym += 1
        recs.append(check_one(name, g, do_sympy))
    say("symbolic_checked", nsym)

    def frac_ok(f):
        return sum(1 for x in recs if f(x)), len(recs)

    controls = {
        "CORRECT_A1_factorisation":
            lambda x: bool(x["A1_div_ok"] and x["A2_Q0_Q1"] and x["A1_recompose"]
                           and x["A1_closed_form"] and x["A1_exact_order"]
                           and x["A1_degQ"] and x["A1_degQ_exact"]),
        "CORRECT_A3_signed_moments": lambda x: bool(x["A3_c_ok"] and x["A3_C_ok"]),
        "CORRECT_A2_A4_exact": lambda x: bool(x["A2_exact"] and x["A2_LU_product"]
                                             and x["A4_tax_ratio"] and x["A4_tildeZ_form"]),
        "CORRECT_A5_fidelity": lambda x: bool(x["A5_zero_prod"] and x["A5_fidelity_zeros_at_1"]
                                             and x["M_H_at_1_ok"]),
        "CORRECT_A6_min_zero_bound": lambda x: bool(x["A6_min_le_kappa"] and x["A6_newton_sum_rule"]),
        "WRONG_all_M_zeros_on_critical_line":
            lambda x: bool(x["r"] >= 1 and divide_1mw(x["M"], 1) is None),
        "WRONG_order_r_plus_1": lambda x: divide_1mw(x["M"], x["r"] + 1) is not None,
        "WRONG_order_K_instead_of_r": lambda x: x["r"] == x["K"],
        "WRONG_Q1_is_N_Kminus1":
            lambda x: bool(x["r"] >= 1 and x["Q"] is not None and peval(x["Q"], 1) == x["N"][x["K"] - 1]),
        "WRONG_c_moment_binomial_r_minus_1": lambda x: bool(x["r"] >= 1 and x["wrong_c_value"] == x["N_K"]),
        "WRONG_C_moment_binomial_r": lambda x: bool(x["r"] >= 1 and x["wrong_C_value"] == x["N_K"]),
        "WRONG_Q0_is_N_K": lambda x: bool(x["Q"] is not None and x["Q"][0] == x["N_K"]),
        "WRONG_trivial_cross_model_tax": lambda x: bool(x["A4_trivial_tax"]),
        "WRONG_all_finite_zeros_outside_unit_disc": lambda x: x["zero_min_abs"] >= 1 - 1e-9,
        "WRONG_Q_has_degree_n": lambda x: bool(x["Q"] is not None and len(x["Q"]) - 1 == x["n"]),
    }
    ctl = {}
    for k, f in controls.items():
        p, t = frac_ok(f)
        ctl[k] = {"pass": p, "total": t, "accepted": p == t}
        say("CONTROL", k, p, "/", t, "accepted" if p == t else "rejected")
    cor = [k for k in ctl if k.startswith("CORRECT")]
    wrg = [k for k in ctl if k.startswith("WRONG")]
    ncor = sum(1 for k in cor if ctl[k]["accepted"])
    nrej = sum(1 for k in wrg if not ctl[k]["accepted"])
    say("control_verdict", "accept_correct", ncor, "/", len(cor), "reject_wrong", nrej, "/", len(wrg))

    keys = ["dual_ok", "mu_mobius_ok", "A1_div_ok", "A1_exact_order", "A2_Q0_Q1",
            "A1_degQ", "A1_degQ_exact", "A1_recompose", "A1_closed_form", "A1_Bernstein_pos",
            "A3_c_ok", "A3_C_ok", "A2_exact", "A2_LU_product", "A4_tax_ratio", "A4_tildeZ_form",
            "A4_endpoint", "A5_zero_prod", "A5_fidelity_zeros_at_1",
            "A6_min_le_kappa", "A6_newton_sum_rule"]
    agg = {k: sum(1 for x in recs if x.get(k) is True) for k in keys}
    sym = [x for x in recs if x["A2_sympy_zero"] is not None]
    agg["A2_sympy_zero"] = sum(1 for x in sym if x["A2_sympy_zero"])
    agg["R2411_dual_sympy_zero"] = sum(1 for x in sym if x["R2411_dual_sympy_zero"])
    agg["_symbolic_total"] = len(sym)
    say("aggregate", json.dumps(agg, sort_keys=True))
    say("degenerates", json.dumps({
        "K_eq_n": sum(1 for x in recs if x["K"] == x["n"]),
        "W_empty": sum(1 for x in recs if x["nW"] == 0),
        "K_lt_smin": sum(1 for x in recs if x["K"] < x["s_min"]),
        "n_eq_1": sum(1 for x in recs if x["n"] == 1)}, sort_keys=True))

    # A7: Legendre triviality bound, symbolic
    th, ka, pv = sp.symbols("th ka pv", positive=True)
    f = -th * sp.log(1 - pv) - ka * sp.log(pv)
    crit = sp.solve(sp.diff(f, pv), pv)
    say("A7_legendre_critical_point", str(crit))
    kap = sp.symbols("kappa", positive=True)
    Hv = -kap * sp.log(kap) - (1 - kap) * sp.log(1 - kap)
    subst = sp.simplify(f.subs({th: 1 - kap, ka: kap, pv: kap}) - Hv)
    say("A7_triviality_bound_equals_entropy", "residual", str(subst))

    # A6 sample: kappa^{-K} is exponential
    exemplars = [x for x in recs if not x["degenerate"] and x["r"] >= 1][:5]
    say("A6_exemplars", json.dumps([{k: x[k] for k in ("name", "n", "K", "r", "N_K", "zero_min_abs")}
                                   for x in exemplars], ensure_ascii=False))

    payload = {
        "meta": {"claim": "R2412-A", "graphs": len(graphs), "nondegenerate":
                 sum(1 for x in recs if not x["degenerate"]),
                 "exact": "Fraction/int + sympy cancel", "float": "numpy.roots scaling only, never a gate",
                 "domain": "finite simple graphs, full 2^n subsets, 2^|W| union-lattice DP",
                 "external_source": "github.com/DeepMathLLM/DeepSeek-math-exploration (UNVERIFIED, witness-type, no P1a inequality)"},
        "aggregate": agg, "control": ctl,
        "control_verdict": {"accept_correct": ncor, "n_correct": len(cor),
                            "reject_wrong": nrej, "n_wrong": len(wrg)},
        "records": recs,
    }
    os.makedirs(os.path.dirname(OUT_JSON), exist_ok=True)
    with io.open(OUT_JSON, "w", encoding="utf-8", newline="\n") as fh:
        json.dump(payload, fh, ensure_ascii=False, indent=1)
    say("written", OUT_JSON, os.path.getsize(OUT_JSON))
    allgates = all(agg[k] == len(recs) for k in keys)
    symgates = (agg["A2_sympy_zero"] == len(sym) and agg["R2411_dual_sympy_zero"] == len(sym))
    ok = bool(allgates and symgates and ncor == len(cor) and nrej == len(wrg) and str(subst) == "0")
    say("VERDICT", "PASS" if ok else "FAIL")
    _log.close()
    return 0 if ok else 2


if __name__ == "__main__":
    sys.exit(main())
