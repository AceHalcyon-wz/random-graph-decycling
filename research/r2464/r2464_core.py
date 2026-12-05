# R2464 core engine: bucket-level splits of a multigraph alpha into two forests,
# sets A, B (terminal classes), the w-side suffix map and structural queries.
import itertools
from collections import defaultdict


def find(par, x):
    while par[x] != x:
        par[x] = par[par[x]]
        x = par[x]
    return x


def union(par, a, b):
    ra, rb = find(par, a), find(par, b)
    if ra == rb:
        return False
    par[rb] = ra
    return True


def forest(n, edges):
    par = list(range(n))
    for i, j in edges:
        if not union(par, i, j):
            return None
    return par


def conn(n, edges):
    par = list(range(n))
    for i, j in edges:
        union(par, i, j)
    return par


def cl_of(par, u, v, w):
    lu, lv, lw = find(par, u), find(par, v), find(par, w)
    if lu != lv and lv != lw and lu != lw:
        return "n"
    if lu == lv and lv != lw:
        return "a"
    if lv == lw and lu != lv:
        return "b"
    if lu == lw and lu != lv:
        return "c"
    return "e"


def canonical_alpha(edges):
    cnt = defaultdict(int)
    for p in edges:
        cnt[(min(p), max(p))] += 1
    return tuple(sorted(cnt.items()))


class Alpha:
    """multigraph with items = sorted tuple of ((i,j), mult)."""

    def __init__(self, n, items, u, v, w):
        self.n = n
        self.items = list(items)
        self.u, self.v, self.w = u, v, w
        self.pairs = [p for p, _ in self.items]
        self.mults = [m for _, m in self.items]
        self.m = sum(self.mults)
        self.par = conn(n, [(i, j) for i, j in self.pairs])
        self.cl = cl_of(self.par, u, v, w)

    def edges_of(self, ks):
        """multiset of edge copies for assignment ks (tuple of ints per item)."""
        out = []
        for (p, _), k in zip(self.items, ks):
            out.extend([p] * k)
        return out

    def F(self, ks):
        return self.edges_of(ks)

    def G(self, ks):
        return self.edges_of([self.mults[i] - ks[i] for i in range(len(ks))])

    def splits(self):
        for ks in itertools.product(*[range(m + 1) for m in self.mults]):
            yield ks

    def info(self, ks):
        F, G = self.F(ks), self.G(ks)
        pF = forest(self.n, F)
        pG = forest(self.n, G)
        if pF is None or pG is None:
            return None
        cF = cl_of(pF, self.u, self.v, self.w)
        cG = cl_of(pG, self.u, self.v, self.w)
        vw = find(pG, self.v) == find(pG, self.w)
        return dict(F=F, G=G, pF=pF, pG=pG, cF=cF, cG=cG, vw=vw)

    def sets(self):
        S = {}
        for ks in self.splits():
            d = self.info(ks)
            if d is not None:
                S[ks] = d
        B = [ks for ks, d in S.items() if d["cF"] == "n"]
        A = [ks for ks, d in S.items() if not d["vw"]]   # u!~_F v automatic on B; for all S need both
        return S, A, B

    def path(self, edges, s, t):
        n = self.n
        adj = [[] for _ in range(n)]
        for idx, (i, j) in enumerate(edges):
            adj[i].append((j, idx))
            adj[j].append((i, idx))
        par = [-1] * n
        pe = [-1] * n
        par[s] = s
        dq = [s]
        for x in dq:
            for y, idx in adj[x]:
                if par[y] == -1:
                    par[y] = x
                    pe[y] = idx
                    dq.append(y)
        if par[t] == -1:
            return None
        verts = [t]
        eids = []
        x = t
        while x != s:
            eids.append(pe[x])
            x = par[x]
            verts.append(x)
        verts.reverse()
        eids.reverse()
        return verts, eids


def moved(ks, a, G_len, item_of_edge):
    """move G-edges with indices in range(a, b) from G to F; ks indexed by item."""
    pass


def suffix_data(al, ks):
    """For B-element ks with v ~_G w: path, labels, j*, first repeat index t."""
    d = al.info(ks)
    F, G, pF = d["F"], d["G"], d["pF"]
    verts, eids = al.path(G, al.v, al.w)
    labs = [find(pF, x) for x in verts]
    lu, lv, lw = find(pF, al.u), find(pF, al.v), find(pF, al.w)
    jstar = 0
    for j in range(len(verts) - 1):
        if labs[j] == lu or labs[j] == lv:
            jstar = j
    seg = labs[jstar:]
    t = 0
    seen = {seg[0]}
    for i in range(1, len(seg)):
        if seg[i] in seen:
            break
        seen.add(seg[i])
        t = i
    return dict(verts=verts, eids=eids, labs=labs, lu=lu, lv=lv, lw=lw, jstar=jstar, seg=seg, t=t,
                unblocked=(t == len(seg) - 1))


def apply_move(al, ks, G, eidx):
    """move the G-edges with list-indices eidx into F. Returns new ks or None if item mapping fails."""
    # map each edge copy to its item index: we need per-item counts. Rebuild by matching pairs.
    need = defaultdict(int)
    for k in eidx:
        need[G[k]] += 1
    ks2 = list(ks)
    for it, (p, m) in enumerate(al.items):
        # number of copies of pair p in G is m - ks[it]; move need[p] of them (need[p] <= m - ks[it])
        if need[p] > m - ks[it]:
            return None
        ks2[it] += need[p]
    return tuple(ks2)


def multigraphs(n, mmax, multmax):
    pairs = [(i, j) for i in range(n) for j in range(i + 1, n)]
    for m in range(1, mmax + 1):
        for combo in itertools.combinations_with_replacement(pairs, m):
            cnt = defaultdict(int)
            for p in combo:
                cnt[(min(p), max(p))] += 1
            if max(cnt.values()) > multmax:
                continue
            par = conn(n, list(cnt))
            if len({find(par, x) for x in range(n)}) > 1:
                continue
            yield tuple(sorted(cnt.items()))


def split_from_F(al, Fset):
    """ks for the split whose F-side is the multiset Fset (pairs); None if not a sub-multiset of alpha."""
    cnt = defaultdict(int)
    for p in Fset:
        cnt[(min(p), max(p))] += 1
    ks = []
    for (p, m) in al.items:
        if cnt[p] > m:
            return None
        ks.append(cnt[p])
    return tuple(ks)
