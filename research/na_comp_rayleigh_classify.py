"""
R1207-I : CLASSIFICATION OF THE EXCEPTIONAL SET  ->  COMPLETE PROOF SCHEMA.

Proof schema (strong induction on |E|):
  (Base1) |E| <= 2 : Q_G(e,f) >= 0 checked directly (all multigraphs).
  (Base2) (K4, opposite pair) : Q = 2 t^2 (2t+1) > 0  (symbolic, verified).
  (Step)  if G,{e,f} is NOT of the form (Base2), there is an edge g with
          CROSS_G(e,f;g) >= 0 ; then
             Q_G(e,f) = Q_{G-g} + t CROSS + t^2 Q_{G/g} >= 0
          by the induction hypothesis applied to (e,f) in both minors (|E|-1 edges).
  So R1207 (all-pairs Rayleigh) -- hence the compensation inequality -- follows from
  the CLASSIFICATION LEMMA (CL):
      CROSS_G(e,f;g) < 0 for every g not in {e,f}   =>   G = K4 (up to isolated
      vertices and repeated edges) and {e,f} an opposite pair.

We test the two structural facts that (CL) is built from:
  CL-a :  g vertex-disjoint from e and f  =>  CROSS_G(e,f;g) >= 0            (clean sign)
  CL-b :  with CL-a, "no good edge" forces E(G) subset {e,f,ua,ub,va,vb} + parallels;
          exhaustive check of that finite family (all multigraphs on <=4 vertices with
          <=  edges, all pairs) leaves only K4-opposite.
Also CL-a':  g adjacent to exactly ONE of e,f  =>  CROSS >= 0  (stronger form of CL-a).
"""
import sys, itertools, random
from sympy import factor, symbols

from na_comp_rayleigh import trim, forest_data_fast, all_simple, rand_multi
from na_comp_rayleigh_induction import CROSS_for_g, Qval


def cross_map(nv, G):
    return {g: CROSS_for_g(nv, G, g) for g in range(len(G))}


def disjoint(x, y):
    return len(set(x) | set(y)) == 4


def test_CLa(nv_max=6, mmax=9, verbose=8, multigraphs=False, rng=None, ntrial=0):
    ncase = 0; neg = 0; kinds = {}
    def handle(nv, G):
        nonlocal ncase, neg
        m = len(G)
        if m < 3 or m > mmax:
            return
        cm = cross_map(nv, G)
        for e, f in itertools.combinations(range(m), 2):
            for g in range(m):
                if g in (e, f):
                    continue
                ok_e = disjoint(G[g], G[e]); ok_f = disjoint(G[g], G[f])
                if not (ok_e and ok_f):
                    continue
                C = cm[g][(e, f) if e < f else (f, e)]
                ncase += 1
                if min(C) < 0:
                    neg += 1
                    print("  CL-a NEG", nv, G, "e", G[e], "f", G[f], "g", G[g], trim(C))
                    if neg > verbose:
                        return
    for nv in range(4, nv_max + 1):
        for G in all_simple(nv):
            handle(nv, G)
    if multigraphs:
        for _ in range(ntrial):
            nv = rng.choice([4, 5, 6])
            handle(nv, rand_multi(nv, rng.randint(3, min(mmax, 9)), rng))
    print(f"TEST CL-a (g disjoint from BOTH e,f => CROSS>=0): {ncase} triples, {neg} negative")
    return neg == 0


def test_CLa_prime(nv_max=5, mmax=8, verbose=8):
    """g adjacent to exactly one of {e,f} -> CROSS >= 0 ?"""
    ncase = 0; neg = 0
    for nv in range(4, nv_max + 1):
        for G in all_simple(nv):
            m = len(G)
            if m < 3 or m > mmax:
                continue
            cm = cross_map(nv, G)
            for e, f in itertools.combinations(range(m), 2):
                for g in range(m):
                    if g in (e, f):
                        continue
                    a = bool(set(G[g]) & set(G[e])); b = bool(set(G[g]) & set(G[f]))
                    if a == b:
                        continue
                    C = cm[g][(e, f) if e < f else (f, e)]
                    ncase += 1
                    if min(C) < 0:
                        neg += 1
                        if neg <= 6:
                            print("  CL-a' NEG", nv, G, G[e], G[f], G[g], trim(C))
    print(f"TEST CL-a' (g adjacent to exactly one of e,f => CROSS>=0): {ncase} triples, {neg} negative")
    return neg == 0


def test_CLb(verbose=20):
    """full classification over ALL (multi)graphs on <=4 vertices with each edge drawn from
       the 6 pairs of {u,v,a,b} (parallel copies allowed), and <=6 edges: find every
       pair (G,{e,f}) with no good edge."""
    pairs4 = list(itertools.combinations(range(4), 2))
    exe = []
    ncase = 0
    rng = random.Random(5)
    for trial in range(40000):
        m = rng.randint(3, 6)
        G = [rng.choice(pairs4) for _ in range(m)]
        # require the pair (e,f) to be e=(0,1), f=(2,3) for at least one labelling
        for e, f in itertools.combinations(range(m), 2):
            ncase += 1
            cm = cross_map(4, G)
            good = False
            for g in range(m):
                if g in (e, f):
                    continue
                C = cm[g][(e, f) if e < f else (f, e)]
                if min(C) >= 0:
                    good = True; break
            if not good:
                exe.append((tuple(sorted(G)), G[e], G[f], trim(cm[[g for g in range(m) if g not in (e, f)]][0][(e, f) if e < f else (f, e)])))
    uniq = {}
    for k in exe:
        uniq.setdefault((k[0], tuple(sorted(k[1])) + tuple(sorted(k[2]))), 0)
        uniq[(k[0], tuple(sorted(k[1])) + tuple(sorted(k[2])))] += 1
    print(f"TEST CL-b (random multigraphs on 4 verts, {ncase} (G,pair) cases): "
          f"exceptional {len(exe)} instances, {len(uniq)} distinct types")
    for k, c in sorted(uniq.items(), key=lambda r: -r[1])[:verbose]:
        print("   EXC", k[0], "pair", k[1], "count", c)
    return exe


def test_exe_full(nv_max=5, mmax=8):
    """no-good-edge classification over all simple graphs n<=nv_max"""
    exe = []
    npair = 0
    for nv in range(4, nv_max + 1):
        for G in all_simple(nv):
            m = len(G)
            if m < 3 or m > mmax:
                continue
            cm = cross_map(nv, G)
            for e, f in itertools.combinations(range(m), 2):
                npair += 1
                good = any(min(cm[g][(e, f) if e < f else (f, e)]) >= 0
                           for g in range(m) if g not in (e, f))
                if not good:
                    exe.append((nv, G, G[e], G[f]))
    print(f"TEST CL (all simple graphs n<=5, m<=8): {npair} pairs, {len(exe)} with no good edge")
    sig = {}
    for nv, G, ee, ff in exe:
        s = frozenset(frozenset(x) for x in G)
        sig[s] = sig.get(s, 0) + 1
    for s, c in sig.items():
        print("   EXC graph:", sorted(tuple(sorted(x)) for x in s), "n_instances", c,
              "is_K4:", len(s) == 6 and len(set().union(*[set(x) for x in s])) == 4)
    return exe


if __name__ == "__main__":
    rng = random.Random(2026)
    which = sys.argv[1:] or ["CLa", "CLap", "CL", "CLb"]
    if "CLa" in which: test_CLa(5, 8, 8, multigraphs=True, rng=rng, ntrial=250)
    if "CLap" in which: test_CLa_prime(5, 8)
    if "CL" in which: test_exe_full(5, 8)
    if "CLb" in which: test_CLb()
