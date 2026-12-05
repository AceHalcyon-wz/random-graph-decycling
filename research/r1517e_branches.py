# -*- coding: utf-8 -*-
"""R1517e: validate the branch-edge classification lemma for single-edge flips of (S,I)
colorings at m = 2n-4.

Lemma: Let (A,B) be an (S,I) coloring (so c(A)=3 with g,a,b in distinct components, c(B)=1,
B a spanning tree).  Let t be the median (Steiner point) of g,a,b in B.  For e in B with
endpoints in different A-components, the forward flip (A+e, B-e) is valid and has
c(A')=2, c(B')=2, and:
   B-e type = T2 / T1 / P / I  iff e lies on branch a-t / b-t / g-t / off the Steiner subtree;
   A' type  = T1 / T2 / P      iff e crosses the A-component pair (g,a) / (g,b) / (a,b).
Consequently the target class is the pair (pair-type, branch-type).
"""
import json, importlib.util


spec = importlib.util.spec_from_file_location("mt", "research/r1517b_matching.py")
mt = importlib.util.module_from_spec(spec)
spec.loader.exec_module(mt)

spec2 = importlib.util.spec_from_file_location("med", "research/r1517a_median.py")
med = importlib.util.module_from_spec(spec2)
spec2.loader.exec_module(med)


def tree_adj(n, E, maskB):
    adj = [[] for _ in range(n)]
    for i, (u, v) in enumerate(E):
        if maskB >> i & 1:
            adj[u].append((v, i))
            adj[v].append((u, i))
    return adj


def bfs_path(adj, s):
    n = len(adj)
    par = [(-1, -1)] * n
    par[s] = (s, -1)
    stack = [s]
    while stack:
        x = stack.pop()
        for (y, ei) in adj[x]:
            if par[y][0] == -1:
                par[y] = (x, ei)
                stack.append(y)
    return par


def path_edges(par, s, t):
    """edge indices on path s->t given parent arrays from root s."""
    out = []
    cur = t
    while cur != s:
        p, ei = par[cur]
        out.append(ei)
        cur = p
    return out


def branch_of_edges(n, E, maskB, g=0, a=1, b=2):
    """returns dict edge_index -> 'a'/'b'/'g'/'off' for B-tree edges."""
    adj = tree_adj(n, E, maskB)
    par = bfs_path(adj, g)  # rooted at g; B must be connected spanning (SI coloring)
    assert all(par[v][0] != -1 for v in range(n)), "B not connected"

    def up(v, stop):
        """edges from v up to stop (stop must be an ancestor of v)."""
        out = []
        cur = v
        while cur != stop:
            p, ei = par[cur]
            assert p != -1
            out.append(ei)
            cur = p
        return out

    path_ga = up(a, g)          # edges g->a
    path_gb = up(b, g)          # edges g->b
    # ancestors of a
    ancA = set()
    cur = a
    while True:
        ancA.add(cur)
        if cur == g:
            break
        cur = par[cur][0]
    # median: deepest ancestor of b that is also ancestor of a
    cur = b
    med = None
    while cur != -1:
        if cur in ancA:
            med = cur
            break
        cur = par[cur][0]
    assert med is not None
    seg_ma = set(up(a, med))    # edges med->a
    seg_mb = set(up(b, med))    # edges med->b
    out = {}
    setA = set(path_ga)
    setB = set(path_gb)
    for ei in range(len(E)):
        if not (maskB >> ei & 1):
            continue
        if ei in setA:
            out[ei] = "a" if ei in seg_ma else "g"
        elif ei in setB:
            out[ei] = "b" if ei in seg_mb else "g"
        else:
            out[ei] = "off"
    return out


def comps_of(n, E, mask):
    d, roots = med.comp_of(n, E, mask)
    return d, roots


def pair_type(d, u, v, g=0, a=1, b=2):
    """A' = A + (u,v): returns T1/T2/P based on terminal components joined, or None if same comp."""
    ru, rv = d.find(u), d.find(v)
    if ru == rv:
        return None
    lab = {}
    lab[ru] = "u"
    lab[rv] = "v"
    # identify terminal comps
    cg, ca, cb = d.find(g), d.find(a), d.find(b)
    S = {ru, rv}
    if cg in S and ca in S:
        return "T1"
    if cg in S and cb in S:
        return "T2"
    if ca in S and cb in S:
        return "P"
    return "??"


BRANCH_TO_TYPE = {"a": "T2", "b": "T1", "g": "P", "off": "I"}


def check_instance(n, E, g=0, a=1, b=2, verbose=False):
    lab = mt.classify(n, E, g, a, b)
    SI = [m for (m, tA, cA, tB, cB) in lab if tA == "S" and tB == "I"]
    mism = 0
    checked = 0
    comps_ok = True
    full = (1 << len(E)) - 1
    for m in SI:
        dA, _ = med.comp_of(n, E, m)
        br = branch_of_edges(n, E, full ^ m, g, a, b)
        for i, (u, v) in enumerate(E):
            if m >> i & 1:
                continue
            pt = pair_type(dA, u, v, g, a, b)
            if pt is None:
                continue
            tA2, cA2, tB2, cB2 = med.kind(m | (1 << i), n, E, g, a, b)
            pred = (pt, BRANCH_TO_TYPE[br[i]])
            checked += 1
            if pred != (tA2, tB2):
                mism += 1
                if verbose:
                    print("MISMATCH", m, i, (u, v), "pred", pred, "act", (tA2, tB2), "branch", br[i])
            if (cA2, cB2) != (2, 2):
                comps_ok = False
                if verbose:
                    print("COMPS", m, i, (cA2, cB2))
    return checked, mism, comps_ok


def main():
    rows = json.load(open("research/r1517d_simple.json"))
    tot = 0
    bad = 0
    comps_bad = 0
    inst = 0
    for r in rows:
        E = [tuple(e) for e in r["E"]]
        n = r["n"]
        checked, mism, cok = check_instance(n, E)
        if checked:
            inst += 1
            tot += checked
            bad += mism
            comps_bad += (0 if cok else 1)
        if mism or not cok:
            print("INSTANCE FAIL n", n, "mism", mism, "comps_ok", cok, flush=True)
    print("instances with SI:", inst, "checked flips:", tot, "mismatches:", bad, "comps violations:", comps_bad)


if __name__ == "__main__":
    main()