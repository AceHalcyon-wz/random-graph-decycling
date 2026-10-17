"""
R1260. Does an ELEMENTARY reduction close the SP case?

Each of the following steps preserves coefficientwise nonnegativity of Delta_ef
(all elementary, no interval condition):
  (L) delete a loop  (Z unaffected; if e or f becomes a loop then Delta == 0);
  (D) merge a parallel pair (digon) g,g' -- NEITHER of them e or f:
      Z_G = Z_{G/h}[w_h := w_g + w_{g'}], and substituting a variable by a sum of
      two variables maps coefficientwise-nonneg polynomials to such;
  (S) strip a leaf vertex v (v not an endpoint of e,f): Delta -> (1+w)^2 Delta;
  (C) suppress a degree-2 vertex v (v not an endpoint of e,f): the R1254/R1256
      S-step identity, Delta_G = (1+x+y)^2 D0 + xy(1+x+y) B + x^2 y^2 D1 with
      D0,B,D1 the w_h-slices of Delta_{R+h}, which is coefficientwise nonneg by
      the induction hypothesis.

If (L),(D),(S),(C) alone reduce every SP (graph, pair e,f) to a small residual,
then the SP claim follows by induction once the finitely many residuals are
checked directly.  This script runs the reduction on all 2-connected SP graphs
(atlas n<=7, m<=MMAX and n=8, m<=MMAX) for all pairs and reports the residuals.
ASCII only (D-79).
"""
import sys, itertools
from collections import Counter, defaultdict
sys.path.insert(0, '.')
import networkx as nx
from research.r1252_atlas_sp import is_sp
from research.r1258_valid_vertex import is_sp_graph, graph_source


def reduce_pair(edges, tags):
    """Greedy (L),(D),(S),(C).  Returns ('ZERO',) or a sorted edge list."""
    E = [(tuple(sorted(e)), t) for e, t in zip(edges, tags)]
    while True:
        # (L) loops
        if any(e[0] == e[1] and t in (1, 2) for e, t in E):
            return ("ZERO",)
        E = [(e, t) for (e, t) in E if e[0] != e[1]]
        # (D) digon merge, both ordinary
        did = False
        for i in range(len(E)):
            for j in range(i + 1, len(E)):
                if E[i][1] == 0 and E[j][1] == 0 and E[i][0] == E[j][0]:
                    ne = [E[k] for k in range(len(E)) if k != j]
                    E = ne
                    did = True
                    break
            if did:
                break
        if did:
            continue
        deg = defaultdict(int)
        inc = defaultdict(list)
        for idx, (e, t) in enumerate(E):
            deg[e[0]] += 1; deg[e[1]] += 1
            inc[e[0]].append(idx); inc[e[1]].append(idx)
        ep = set()
        for (e, t) in E:
            if t in (1, 2):
                ep.add(e[0]); ep.add(e[1])
        # (S) leaf strip
        did = False
        for v in sorted(deg):
            if deg[v] == 1 and v not in ep:
                tgt = inc[v][0]
                E = [E[k] for k in range(len(E)) if k != tgt]
                did = True
                break
        if did:
            continue
        # (C) degree-2 suppress
        for v in sorted(deg):
            if deg[v] == 2 and v not in ep and len(inc[v]) == 2:
                i1, i2 = inc[v]
                a = E[i1][0][1] if E[i1][0][0] == v else E[i1][0][0]
                b = E[i2][0][1] if E[i2][0][0] == v else E[i2][0][0]
                rest = [E[k] for k in range(len(E)) if k not in (i1, i2)]
                rest.append((tuple(sorted((a, b))), 0))
                E = rest
                did = True
                break
        if did:
            continue
        return tuple(sorted(e for (e, t) in E))


def main():
    mode = sys.argv[1] if len(sys.argv) > 1 else "atlas"
    MMAX = int(sys.argv[2]) if len(sys.argv) > 2 else 10
    res_hist = Counter()
    residuals = Counter()
    n_pairs = 0
    others = 0
    for n, edges in graph_source(mode):
        if len(edges) > MMAX:
            continue
        G = nx.Graph(); G.add_nodes_from(range(n)); G.add_edges_from(edges)
        if not nx.is_biconnected(G) or not is_sp_graph(G):
            continue
        for ie, jf in itertools.combinations(range(len(edges)), 2):
            n_pairs += 1
            tags = [0] * len(edges)
            tags[ie] = 1; tags[jf] = 2
            r = reduce_pair(edges, tags)
            if r == ("ZERO",):
                res_hist["ZERO"] += 1
                others += 1
                continue
            k = len(r)
            res_hist[k] += 1
            if k > 4:
                others += 1
            residuals[r] += 1
    print("mode=%s m<=%d : 2-connected SP pairs reduced = %d" % (mode, MMAX, n_pairs),
          flush=True)
    print("residual edge-count histogram:")
    for k in sorted(res_hist, key=lambda x: (isinstance(x, str), x)):
        print("   m=%s : %d" % (k, res_hist[k]), flush=True)
    print("distinct residuals: %d ; residuals with >4 edges: %d"
          % (len(residuals), others - res_hist["ZERO"], ), flush=True)
    big = [(r, c) for r, c in residuals.items() if len(r) > 4]
    big.sort(key=lambda x: -x[1])
    for r, c in big[:15]:
        print("   BIG residual (m=%d, %d pairs): %s" % (len(r), c, list(r)), flush=True)


if __name__ == "__main__":
    main()
