"""R2462: canonical suffix injection test for the (n,e) obstruction.

Objects: connected loopless multigraphs alpha (edge multiplicity <= multmax),
ordered terminal triples (u,v,w) with u<w (T_c is u<->w symmetric).

For each split (F,G) with F u G = alpha (both forests):
  class(F), class(G) in {n,a,b,c,e}
  Phi(P,Q) = 1_A(P)1_B(Q) + 1_A(Q)1_B(P) - 1[P=n] - 1[Q=n], A={n,b,c}, B={n,a,c}
  tau = sum Phi ;  A_cnt = #{(F,G): u!~_F v and v!~_G w}
                   B_cnt = #{(F,G): class(F)=n}
  identity tau = 2*(A_cnt-B_cnt), tau >= 0.

Canonical suffix map psi* on B* = {(F,G): class(F)=n, v~_G w}:
  P = v..w path in G; labels = F-component of path vertices;
  j* = max{j<m : label(p_j) in {label(u),label(v)}};
  R = path edges from j* to m-1.
Well-defined iff segment labels are pairwise distinct; image recorded otherwise.

Exit: JSON with counts, first collision witnesses, blocked statistics.
"""
import json, itertools, sys, os
from collections import defaultdict

sys.setrecursionlimit(10000)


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


class Multi:
    __slots__ = ("n", "edges")

    def __init__(self, n, edges):
        self.n = n
        self.edges = edges  # list of (i,j) copies

    def forest(self):
        par = list(range(self.n))
        for i, j in self.edges:
            if not union(par, i, j):
                return None
        return par

    def labels(self, par):
        return [find(par, x) for x in range(self.n)]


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


A_SET = {"n", "b", "c"}
B_SET = {"n", "a", "c"}


def phi(P, Q):
    return (1 if P in A_SET and Q in B_SET else 0) + \
           (1 if Q in A_SET and P in B_SET else 0) - \
           (1 if P == "n" else 0) - (1 if Q == "n" else 0)


def enumerate_splits(edges):
    """unique (F,G) as multisets: for each pair, choose k=0..mult copies for F."""
    cnt = defaultdict(int)
    for p in edges:
        cnt[p] += 1
    items = sorted(cnt.items())
    ranges = [range(m + 1) for _, m in items]
    for ks in itertools.product(*ranges):
        F, G = [], []
        for (p, m), k in zip(items, ks):
            F.extend([p] * k)
            G.extend([p] * (m - k))
        yield F, G


def path_in_forest(edges, n, s, t):
    adj = [[] for _ in range(n)]
    for idx, (i, j) in enumerate(edges):
        adj[i].append((j, idx))
        adj[j].append((i, idx))
    # BFS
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


def analyse(n, u,v,w, edges, rec):
    stats = dict(tau=0, A=0, B=0, Bstar=0, valid=0, blocked=0, land=0, badland=0)
    images = defaultdict(list)
    bad_examples = []
    blocked_examples = []
    for F, G in enumerate_splits(edges):
        parF = Multi(n, F).forest()
        parG = Multi(n, G).forest()
        if parF is None or parG is None:
            continue
        cF = cl_of(parF, u, v, w)
        cG = cl_of(parG, u, v, w)
        stats["tau"] += phi(cF, cG)
        condA = (find(parF, u) != find(parF, v)) and (find(parG, v) != find(parG, w))
        if condA:
            stats["A"] += 1
        if cF == "n":
            stats["B"] += 1
        if cF == "n" and find(parG, v) == find(parG, w):
            stats["Bstar"] += 1
            # canonical suffix
            pv = path_in_forest(G, n, v, w)
            if pv is None:
                stats["blocked"] += 1
                continue
            verts, eids = pv
            labs = [find(parF, x) for x in verts]
            lu, lv = find(parF, u), find(parF, v)
            jstar = 0
            for j in range(len(verts) - 1):
                if labs[j] == lu or labs[j] == lv:
                    jstar = j
            seg = set(labs[jstar:])
            if len(seg) != len(labs[jstar:]):
                stats["blocked"] += 1
                if len(blocked_examples) < 3:
                    blocked_examples.append(dict(F=F, G=G, verts=verts, labs=labs, j=jstar))
                continue
            R = [G[k] for k in eids[jstar:]]
            Rp = set(eids[jstar:])
            Fp = F + R
            Gp = [G[k] for k in range(len(G)) if k not in Rp]
            parFp = Multi(n, Fp).forest()
            parGp = Multi(n, Gp).forest()
            ok = (parFp is not None and parGp is not None
                  and find(parFp, u) != find(parFp, v)
                  and find(parGp, v) != find(parGp, w))
            if not ok:
                stats["badland"] += 1
                if len(bad_examples) < 3:
                    bad_examples.append(dict(F=F, G=G, verts=verts, labs=labs, j=jstar))
                continue
            stats["valid"] += 1
            if cl_of(parFp, u, v, w) == "n":
                stats["land"] += 1  # must be 0
            key = (tuple(sorted(Fp)), tuple(sorted(Gp)))
            images[key].append((tuple(sorted(F)), tuple(sorted(G))))
    coll = {k: v for k, v in images.items() if len(v) > 1}
    stats["distinct_images"] = len(images)
    stats["collisions"] = len(coll)
    if coll:
        first = list(coll.items())[:3]
        stats["collision_witness"] = [(list(k[0]), list(k[1]), [list(x) for x in v]) for k, v in first]
    if bad_examples:
        stats["bad_examples"] = bad_examples
    if blocked_examples:
        stats["blocked_examples"] = blocked_examples
    # checks
    rec.append(dict(n=n, u=u, v=v, w=w, m=len(edges), **stats))


def multigraphs(n, mmax, multmax):
    pairs = [(i, j) for i in range(n) for j in range(i + 1, n)]
    for m in range(1, mmax + 1):
        for combo in itertools.combinations_with_replacement(pairs, m):
            cnt = defaultdict(int)
            for p in combo:
                cnt[p] += 1
            if max(cnt.values()) > multmax:
                continue
            # connected?
            par = list(range(n))
            for p in cnt:
                union(par, *p)
            if len({find(par, x) for x in range(n)}) > 1:
                continue
            yield list(combo)


def main():
    recs = []
    # exhaustive n<=5, mult<=2, m<=2n-2
    for n in (3, 4, 5):
        mmax = 2 * n - 2
        cnt = 0
        for edges in multigraphs(n, mmax, 2):
            cnt += 1
            tris = [(u, v, w) for u in range(n) for v in range(n) for w in range(n)
                    if len({u, v, w}) == 3 and u < w]
            for (u, v, w) in tris:
                analyse(n, u, v, w, edges, recs)
        print("n", n, "graphs", cnt, flush=True)
    # summary
    tot = len(recs)
    bad_tau = [r for r in recs if 2 * (r["A"] - r["B"]) != r["tau"] or r["tau"] < 0]
    cB = [r for r in recs if r["Bstar"] > 0]
    viol_land = [r for r in recs if r["land"] > 0 or r["badland"] > 0]
    coll = [r for r in recs if r["collisions"] > 0]
    blocked = [r for r in recs if r["blocked"] > 0]
    summary = dict(records=tot, bad_identity=len(bad_tau), with_Bstar=len(cB),
                   bad_landing=len(viol_land), with_collision=len(coll),
                   with_blocked=len(blocked),
                   Bstar_total=sum(r["Bstar"] for r in recs),
                   valid_total=sum(r["valid"] for r in recs),
                   blocked_total=sum(r["blocked"] for r in recs))
    out = dict(summary=summary,
               collision_samples=[r for r in coll][:5],
               blocked_samples=[r for r in blocked][:3],
               bad_landing_samples=viol_land[:3],
               identity_samples=bad_tau[:3])
    print(json.dumps(summary, indent=2))
    with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "r2462_suffix_injection.json"),
              "w", encoding="utf-8") as f:
        json.dump(out, f, indent=1)
    # compact collision detail
    for r in coll[:3]:
        print("COLLISION at", {k: r[k] for k in ("n", "u", "v", "w", "m", "collisions")})
        print(" witness:", r.get("collision_witness"))


if __name__ == "__main__":
    main()
