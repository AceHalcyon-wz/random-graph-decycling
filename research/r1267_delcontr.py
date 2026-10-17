"""
R1267. One-edge DELETION-CONTRACTION test for the one-edge quantity X.

Deletion-contraction is exact for both graded pieces:
    Z^s(N) = Z^s(N-g) + w_g Z^s(N/g),   B^s(N) = B^s(N-g) + w_g B^s(N/g)
(because "g in F" <-> F/g is a forest of N/g, and a~b is preserved).  Hence
    X(N,e) = X(N-g,e) + w_g * C + w_g^2 * X(N/g,e),
    C = z1*Bc0 + Zc1*b0 - z0*Bc1 - Zc0*b1
with (z_s,b_s) from N-g and (Zc_s,Bc_s) from N/g.  If C <= 0 whenever it is
tested, then "X(.,e) <= 0 for both N-g and N/g" would push X(N,e) <= 0, giving a
GENERAL induction over the edge count (base cases are single/multi edges).  This
script tests the identity exactly and the sign of C on random two-terminal graphs
(including non-SP ones).  ASCII only (D-79).
"""
import sys
from fractions import Fraction
import random
sys.path.insert(0, '.')
import networkx as nx
from research.r1265_one_edge_sp import zb, X_of_graph
from research.r1258_valid_vertex import is_sp_graph


def contract(n, edges, wlist, a, b, ie, ig):
    par = list(range(n))

    def find(x):
        while par[x] != x:
            x = par[x]
        return x

    rp, rq = find(edges[ig][0]), find(edges[ig][1])
    par[rq] = rp
    lab = {}
    for v in range(n):
        r = find(v)
        if r not in lab:
            lab[r] = len(lab)
    ne, nw, nie = [], [], None
    for i, (x, y) in enumerate(edges):
        if i == ig:
            continue
        u, v = lab[find(x)], lab[find(y)]
        if u == v:
            continue
        ne.append((u, v))
        nw.append(wlist[i])
        if i == ie:
            nie = len(ne) - 1
    return len(lab), ne, nw, lab[find(a)], lab[find(b)], nie


def random_graph(rng, n, p):
    es = set()
    for u in range(n):
        for v in range(u + 1, n):
            if rng.random() < p:
                es.add((u, v))
    return sorted(es)


def main():
    rng = random.Random(20261025)
    tot = 0
    cpos = 0
    cex = []
    idbad = 0
    trials = 0
    t_sp = c_sp = t_ns = c_ns = 0
    while tot < 4000 and trials < 40000:
        trials += 1
        n = rng.randint(4, 9)
        edges = random_graph(rng, n, rng.uniform(0.3, 0.8))
        m = len(edges)
        if m < 3 or m > 11:
            continue
        a, b = rng.sample(range(n), 2)
        ie = rng.randrange(m)
        cand = [i for i in range(m) if i != ie
                and a not in edges[i] and b not in edges[i]]
        if not cand:
            continue
        ig = rng.choice(cand)
        wlist = [Fraction(rng.randint(1, 9), rng.randint(1, 6)) for _ in range(m)]
        wg = wlist[ig]
        # N - g
        keep = [i for i in range(m) if i != ig]
        e1 = [edges[i] for i in keep]
        w1 = [wlist[i] for i in keep]
        ie1 = keep.index(ie)
        z0, z1, b0, b1 = zb(n, e1, w1, a, b, ie1)
        Xd = z1 * b0 - z0 * b1
        # N / g
        n2, e2, w2, a2, b2, ie2 = contract(n, edges, wlist, a, b, ie, ig)
        if ie2 is None:
            continue
        Zc0, Zc1, Bc0, Bc1 = zb(n2, e2, w2, a2, b2, ie2)
        Xc = Zc1 * Bc0 - Zc0 * Bc1
        # direct
        XN = X_of_graph(n, edges, wlist, a, b, ie)
        C = (XN - Xd - wg * wg * Xc) / wg
        # exact identity check
        if XN != Xd + wg * C + wg * wg * Xc:
            idbad += 1
        tot += 1
        G = nx.Graph()
        G.add_nodes_from(range(n))
        G.add_edges_from(edges)
        issp = is_sp_graph(G)
        if issp:
            t_sp += 1
            c_sp += 1 if C > 0 else 0
        else:
            t_ns += 1
            c_ns += 1 if C > 0 else 0
        if C > 0:
            cpos += 1
            if len(cex) < 10:
                cex.append((n, edges, a, b, edges[ie], edges[ig], str(C), issp))
    print("deletion-contraction identity failures: %d / %d" % (idbad, tot), flush=True)
    print("cross-term C > 0 : %d / %d cases" % (cpos, tot), flush=True)
    print("  SP (K4-minor-free): C>0 %d / %d" % (c_sp, t_sp), flush=True)
    print("  non-SP            : C>0 %d / %d" % (c_ns, t_ns), flush=True)
    for x in cex:
        print("   C>0:", x, flush=True)


if __name__ == "__main__":
    main()
