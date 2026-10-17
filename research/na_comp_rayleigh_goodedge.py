"""
R1207-H : THE "GOOD EDGE" INDUCTION AND ITS EXCEPTIONAL SET.

From R1207-D:  Q_G(e,f) = Q_{G-g}(e,f) + t*CROSS_G(e,f;g) + t^2 Q_{G/g}(e,f).
So for a fixed pair (e,f):
    if THERE IS AN EDGE g with CROSS_G(e,f;g) >= 0 (coeffwise),
    then Q_G(e,f) >= 0 follows from the induction hypothesis on the two minors
    (|E(G-g)| = |E(G/g)| = |E(G)|-1).
=> Induction on |E| proves "Q >= 0 for all pairs" for every graph, PROVIDED the
   exceptional set   Exe = {(G,{e,f}) : CROSS_G(e,f;g) < 0 for EVERY g not in {e,f}}
   is (a) explicitly classifiable and (b) directly verified.

TEST H1 : exhaustive over simple graphs n<=5 : compute Exe, print all members.
TEST H2 : same over n<=6 (m<=7) and over random multigraphs n<=7.
TEST H3 : for the members of Exe, verify Q >= 0 directly (they become base cases),
          and symbolically for the K4-opposite family.
"""
import sys, itertools, random
from sympy import Poly, factor, symbols, expand

from na_comp_rayleigh import trim, forest_data_fast, all_simple, rand_multi, pmul, psub
from na_comp_rayleigh_induction import CROSS_for_g, Qval


def good_edge_exists(nv, G, e, f, cache):
    """True if some g gives CROSS >= 0.  Returns (bool, witness g, list of bad CROSS)."""
    m = len(G)
    cands = [g for g in range(m) if g not in (e, f)]
    if not cands:
        return True, None, []          # |E|<=2 : base case, no expansion needed
    key = (nv, tuple(sorted(map(tuple, G))))
    if key not in cache:
        cache[key] = {g: CROSS_for_g(nv, G, g) for g in range(len(G))}
    per_g = cache[key]
    kk = (e, f) if e < f else (f, e)
    for g in cands:
        C = per_g.get(g, {}).get(kk)
        if C is not None and min(C) >= 0:
            return True, g, []
    bads = [per_g[g][kk] for g in cands if kk in per_g.get(g, {})]
    return False, None, bads


def scan(nv_min=4, nv_max=5, mmax=8, label="H1"):
    cache = {}
    exe = []
    npairs = 0
    for nv in range(nv_min, nv_max + 1):
        for G in all_simple(nv):
            m = len(G)
            if m < 3 or m > mmax:
                continue
            for e, f in itertools.combinations(range(m), 2):
                npairs += 1
                ok, w, bads = good_edge_exists(nv, G, e, f, cache)
                if not ok:
                    exe.append((nv, G, G[e], G[f], bads[0]))
    print(f"TEST {label}: {npairs} pairs scanned; exceptional (no good edge) = {len(exe)}")
    # summarise exceptional configs by edge-count signature
    seen = {}
    for nv, G, ee, ff, C in exe:
        sig = (nv, len(G), frozenset(frozenset(x) for x in G))
        seen.setdefault(sig, (G, ee, ff, C, 0))
        seen[sig] = (G, ee, ff, C, seen[sig][4] + 1)
    for sig, (G, ee, ff, C, cnt) in sorted(seen.items(), key=lambda r: -r[1][4]):
        print(f"   EXC type nv={sig[0]} m={sig[1]} count={cnt}  e={ee} f={ff} CROSS={trim(C)}")
        if len(seen) > 12:
            break
    return exe


def scan_multi(rng, ntrial=300, nv_max=7, mmax=9, label="H2"):
    exe = []
    npairs = 0
    for _ in range(ntrial):
        nv = rng.choice([4, 5, 6, 7])
        m = rng.randint(3, mmax)
        G = rand_multi(nv, m, rng)
        for e, f in itertools.combinations(range(m), 2):
            npairs += 1
            ok, w, bads = good_edge_exists(nv, G, e, f, {})
            if not ok:
                exe.append((nv, G, G[e], G[f], trim(bads[0])))
    print(f"TEST {label} (multigraphs): {npairs} pairs; exceptional = {len(exe)}")
    kinds = {}
    for nv, G, ee, ff, C in exe:
        kinds.setdefault((frozenset(frozenset(x) for x in G)), [0, ee, ff, C, nv, G])
        kinds[frozenset(frozenset(x) for x in G)][0] += 1
    for k, (cnt, ee, ff, C, nv, G) in list(kinds.items())[:12]:
        print(f"   EXC n={nv} m={len(G)} count={cnt} e={ee} f={ff} CROSS={C}  G={G}")
    return exe


def check_exe_Q(exe, label="H3"):
    """verify Q>=0 directly for every exceptional instance"""
    bad = 0
    for nv, G, ee, ff, C in exe:
        # locate indices of the pair by value (may be parallel edges: scan all pairs)
        for e, f in itertools.combinations(range(len(G)), 2):
            if (G[e], G[f]) in [(ee, ff), (ff, ee)]:
                Q = Qval(nv, G, e, f)
                if min(Q) < 0:
                    bad += 1
                    print("  H3 NEG Q", nv, G, G[e], G[f], Q)
    print(f"TEST {label}: exceptional instances with Q<0: {bad}")
    return bad == 0


def symbolic_K4():
    """K4, opposite pair: exact Q and CROSS, and the absorption identity."""
    G = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]
    t = symbols('t', positive=True)
    def to_poly(p):
        return sum(c * t ** i for i, c in enumerate(p))
    pairs = [((0, 2), (1, 3)), ((0, 1), (2, 3)), ((0, 3), (1, 2))]
    print("symbolic K4 (uniform weight t):")
    for (ee, ff) in pairs:
        idx = [(i, j) for i in range(6) for j in range(6)
               if i < j and {frozenset(G[i]), frozenset(G[j])} == {frozenset(ee), frozenset(ff)}]
        i, j = idx[0]
        Q = trim(Qval(4, G, i, j))
        print(f"   e={ee} f={ff}:  Q = {factor(to_poly(Q))}")
    # the whole absorption identity for one choice of g
    i, j = 0, 3
    Q = trim(Qval(4, G, i, j))
    print("   absorption: Q - (Q' + t*CROSS + t^2 Q'') == 0 ?", end=" ")
    from na_comp_rayleigh_induction import minors
    g = 2
    (nvA, AE, imA), (nvB, BE, imB) = minors(4, G, g)
    QA = Qval(nvA, AE, imA[i], imA[j]); QB = Qval(nvB, BE, imB[i], imB[j])
    C = CROSS_for_g(4, G, g)[(i, j) if i < j else (j, i)]
    n = max(len(QA), len(C) + 1, len(QB) + 2)
    r = [0] * n
    for k, x in enumerate(QA): r[k] += x
    for k, x in enumerate(C): r[k + 1] += x
    for k, x in enumerate(QB): r[k + 2] += x
    print(trim(r) == trim(Q), "| CROSS =", factor(to_poly(C)),
          "Q' =", to_poly(trim(QA)), "Q'' =", to_poly(trim(QB)))


if __name__ == "__main__":
    rng = random.Random(9)
    which = sys.argv[1:] or ["H1", "H2", "H3", "S"]
    if "S" in which:
        symbolic_K4()
    exe = []
    if "H1" in which:
        exe += scan(4, 5, 8, "H1")
    if "H2" in which:
        exe += scan_multi(rng, 200, 7, 9, "H2")
    if "H3" in which:
        check_exe_Q(exe if exe else scan(4, 5, 8, "H1-pre"), "H3")
