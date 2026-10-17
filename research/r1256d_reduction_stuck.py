"""
R1256d. Does the degree-2 suppression reduction always terminate on SP graphs?

R1254(b) + the "slice" observation: for a degree-2 vertex v (not an endpoint of
e,f) with neighbours a,b, put R = G - {av,vb}, h = (a,b).  D0, B, D1 are the
w_h^0, w_h^1, w_h^2 slices of Delta_{R+h}(e,f); hence
    Delta_{R+h}(e,f) coefficientwise >= 0  ==>  Delta_G(e,f) coefficientwise >= 0.
So the SP claim is proved by induction on |E| whenever at every stage a degree-2
vertex OUTSIDE the endpoints of e,f is available.  Leaf stripping is equally
safe (Delta multiplies by (1+w)^2).

This script runs the greedy reduction on SP graphs (atlas n<=7, m<=MMAX) for all
pairs e,f, stripping leaves and suppressing degree-2 vertices not touching e,f,
and reports the "stuck" graphs (where no such vertex exists).  A stuck graph is a
residual base case that must be closed separately.
ASCII only (D-79).
"""
import sys, itertools
from collections import Counter
sys.path.insert(0, '.')
import networkx as nx
from research.r1252_atlas_sp import is_sp
from research.r1256c_sp_exhaustive_b import is_sp_graph

MMAX = 10


def strip(edges, e, f):
    """Greedy: suppress a degree-2 vertex not touching e,f.
    Returns the residual edge list (may be a multigraph)."""
    cur = [tuple(sorted(g)) for g in edges]
    while True:
        deg = {}
        for (a, b) in cur:
            deg[a] = deg.get(a, 0) + 1
            deg[b] = deg.get(b, 0) + 1
        low = [v for v in deg if deg[v] == 2]
        cand = [v for v in low if v not in e and v not in f]
        if not cand:
            return cur
        v = cand[0]
        inc = [g for g in cur if v in g]
        a, b = [t for t in inc[0] if t != v][0], [t for t in inc[1] if t != v][0]
        nxt = [g for g in cur if g not in inc]
        nxt.append(tuple(sorted((a, b))))
        cur = nxt


def main():
    stuck = Counter()
    total = 0
    examples = []
    for G in nx.graph_atlas_g():
        n = G.number_of_nodes()
        if n < 4 or n > 7 or not nx.is_connected(G):
            continue
        edges = [tuple(sorted(e)) for e in G.edges()]
        if len(edges) > MMAX:
            continue
        if not is_sp_graph(G):
            continue
        for e, f in itertools.combinations(edges, 2):
            total += 1
            res = strip(edges, e, f)
            if len(res) <= 3:
                continue            # small: closed base cases (cycles / K23 / theta)
            # is there still a degree-2 vertex not touching e,f in the residual?
            deg = {}
            for (a, b) in res:
                deg[a] = deg.get(a, 0) + 1
                deg[b] = deg.get(b, 0) + 1
            lowok = [v for v in deg if deg[v] == 2 and v not in e and v not in f]
            if not lowok:
                key = (len(res), tuple(sorted(res)))
                stuck[key] += 1
                if len(examples) < 12:
                    examples.append((n, edges, e, f, res))
    print("SP pairs tested (atlas n in [4,7], m<=%d): %d" % (MMAX, total))
    print("distinct stuck residuals with >3 edges: %d" % len(stuck))
    print("pairs hitting a stuck residual: %d" % sum(stuck.values()))
    seen = set()
    for (sz, res), c in sorted(stuck.items()):
        if res in seen:
            continue
        seen.add(res)
        print("   stuck residual m=%d : %s" % (sz, list(res)))
        if len(seen) >= 12:
            break
    print("(examples, n/e/f origin)")
    for (n, edges, e, f, res) in examples[:6]:
        print("   n=%d e=%s f=%s -> residual %s" % (n, e, f, list(res)))


if __name__ == "__main__":
    main()
