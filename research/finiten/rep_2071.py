"""R2071: Steiner-arm repartition moves for the T >= 0 injection.

For (F in class 1, G in class 5):
  ARM_u  : F' = F + A_u , G' = G - A_u      (A_u = u-arm of G's Steiner tree)
           always has class(G') = vw exactly; need F' acyclic and
           class(F') in {uv,uw}.
  ARM_w  : symmetric, class(G') = uv exactly.
  plus single transfers / swaps from swap_2070.

Report per graph: coverage of bad pairs, and per-bucket augmenting matching.
"""
import sys
from collections import defaultdict
sys.path.insert(0, '.')


def forests(n, edges):
    m = len(edges)
    out = []
    for mask in range(1 << m):
        par = list(range(n))

        def find(x):
            while par[x] != x:
                par[x] = par[par[x]]
                x = par[x]
            return x
        ok = True
        for i, (a, b) in enumerate(edges):
            if (mask >> i) & 1:
                ra, rb = find(a), find(b)
                if ra == rb:
                    ok = False
                    break
                par[ra] = rb
        if ok:
            out.append(mask)
    return out


def acyclic(n, edges, mask):
    par = list(range(n))

    def find(x):
        while par[x] != x:
            par[x] = par[par[x]]
            x = par[x]
        return x
    for i, (a, b) in enumerate(edges):
        if (mask >> i) & 1:
            ra, rb = find(a), find(b)
            if ra == rb:
                return False
            par[ra] = rb
    return True


def clsmask(n, edges, mask, u, v, w, strict=False):
    if strict and not acyclic(n, edges, mask):
        return None
    par = list(range(n))

    def find(x):
        while par[x] != x:
            par[x] = par[par[x]]
            x = par[x]
        return x
    for i, (a, b) in enumerate(edges):
        if (mask >> i) & 1:
            ra, rb = find(a), find(b)
            if ra != rb:
                par[ra] = rb
    su, sv, sw = find(u), find(v), find(w)
    if su == sv == sw:
        return '5'
    if su == sv:
        return 'uv'
    if su == sw:
        return 'uw'
    if sv == sw:
        return 'vw'
    return '1'


OK = {('uv', 'vw'), ('vw', 'uv'), ('uv', 'uw'), ('uw', 'uv'),
      ('vw', 'uw'), ('uw', 'vw'), ('1', 'uw')}


def arm_edges(n, edges, G, a, b):
    """edge mask of the a-b path inside forest G (BFS on G)"""
    adj = defaultdict(list)
    for i, (x, y) in enumerate(edges):
        if (G >> i) & 1:
            adj[x].append((y, i))
            adj[y].append((x, i))
    # BFS
    prev = {a: None}
    dq = [a]
    while dq:
        x = dq.pop(0)
        if x == b:
            break
        for y, i in adj[x]:
            if y not in prev:
                prev[y] = (x, i)
                dq.append(y)
    if b not in prev:
        return None
    out = 0
    cur = b
    while prev[cur] is not None:
        p, i = prev[cur]
        out |= 1 << i
        cur = p
    return out


def median(n, edges, G, u, v, w):
    pu = arm_edges(n, edges, G, u, v)
    pw = arm_edges(n, edges, G, w, v)
    if pu is None or pw is None:
        return None
    # first common vertex of u-v path and w-v path
    pu_e = [i for i in range(len(edges)) if (pu >> i) & 1]
    # walk path u->v collecting vertices
    adj = defaultdict(list)
    for i, (x, y) in enumerate(edges):
        if (G >> i) & 1:
            adj[x].append((y, i))
            adj[y].append((x, i))
    prev = {u: None}
    dq = [u]
    while dq:
        x = dq.pop(0)
        if x == v:
            break
        for y, i in adj[x]:
            if y not in prev:
                prev[y] = (x, i)
                dq.append(y)
    path_v = []
    cur = v
    while cur is not None:
        path_v.append(cur)
        cur = prev[cur][0] if prev[cur] else None
    prevw = {w: None}
    dq = [w]
    while dq:
        x = dq.pop(0)
        if x in prevw and x in prev:
            pass
        for y, i in adj[x]:
            if y not in prevw:
                prevw[y] = (x, i)
                dq.append(y)
    setw = set(prevw)
    for x in path_v:
        if x in setw:
            return x
    return None


def moves(n, edges, F, G, u, v, w):
    out = []
    gf, fg = G & ~F, F & ~G
    # transfers and swaps
    for i in range(len(edges)):
        if not (gf >> i) & 1:
            continue
        Fp, Gp = F | (1 << i), G & ~(1 << i)
        if (clsmask(n, edges, Fp, u, v, w, True), clsmask(n, edges, Gp, u, v, w, True)) in OK:
            out.append((Fp, Gp))
        for j in range(len(edges)):
            if not (fg >> j) & 1:
                continue
            Fq, Gq = Fp & ~(1 << j), Gp | (1 << j)
            if (clsmask(n, edges, Fq, u, v, w, True), clsmask(n, edges, Gq, u, v, w, True)) in OK:
                out.append((Fq, Gq))
    # arm repartitions
    m = median(n, edges, G, u, v, w)
    if m is not None:
        for term in (u, w):
            A = arm_edges(n, edges, G, m, term)
            if A:
                Fp, Gp = F | A, G & ~A
                if (clsmask(n, edges, Fp, u, v, w, True), clsmask(n, edges, Gp, u, v, w, True)) in OK:
                    out.append((Fp, Gp))
    return list(set(out))


def analyse(name, n, edges, u, v, w):
    FS = forests(n, edges)
    cls = {mk: clsmask(n, edges, mk, u, v, w) for mk in FS}
    bycls = defaultdict(list)
    for mk in FS:
        bycls[cls[mk]].append(mk)
    n1, e5 = bycls['1'], bycls['5']
    neg = 0
    P = defaultdict(int)
    N = defaultdict(int)
    for c1, c2 in [('uv', 'vw'), ('uv', 'uw'), ('vw', 'uw'), ('1', 'uw')]:
        for F in bycls[c1]:
            for G in bycls[c2]:
                P[tuple(sorted([i for i in range(len(edges)) if (F >> i) & 1] + [i for i in range(len(edges)) if (G >> i) & 1]))] += 1
    for F in n1:
        for G in e5:
            N[tuple(sorted([i for i in range(len(edges)) if (F >> i) & 1] + [i for i in range(len(edges)) if (G >> i) & 1]))] += 1
    neg = sum(1 for k in set(P) | set(N) if P.get(k, 0) - N.get(k, 0) < 0)
    bad_by = defaultdict(list)
    nomove = 0
    for F in n1:
        for G in e5:
            key = tuple(sorted([i for i in range(len(edges)) if (F >> i) & 1] + [i for i in range(len(edges)) if (G >> i) & 1]))
            bad_by[key].append((F, G))
            if not moves(n, edges, F, G, u, v, w):
                nomove += 1
    fail = []
    for key, bs in bad_by.items():
        matchG = {}

        def aug(bi, seen):
            for gp in moves(n, edges, bi[0], bi[1], u, v, w):
                if gp in seen:
                    continue
                seen.add(gp)
                if gp not in matchG or aug(matchG[gp], seen):
                    matchG[gp] = bi
                    return True
            return False
        if not all(aug(bi, set()) for bi in bs):
            fail.append((key, len(bs)))
    print(f"{name}: negT={neg} bad={sum(len(b) for b in bad_by.values())} nomove={nomove} "
          f"unmatched={len(fail)}/{len(bad_by)}", fail[:2] if fail else "")
    return neg == 0, nomove == 0, not fail


C3 = [(0, 1), (1, 2), (2, 0)]
C4 = [(0, 1), (1, 2), (2, 3), (3, 0)]
C5 = [(0, 1), (1, 2), (2, 3), (3, 4), (4, 0)]
K4 = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]
W4 = [(0, 1), (1, 2), (2, 3), (3, 0), (0, 4), (1, 4), (2, 4), (3, 4)]
K33 = [(a, 3 + b) for a in range(3) for b in range(3)]
pent = [(0, 1), (1, 2), (2, 3), (3, 4), (4, 0), (0, 2)]
tests = [('C3', 3, C3, 0, 1, 2), ('C4', 4, C4, 0, 1, 2), ('C5', 5, C5, 0, 1, 2),
         ('K4', 4, K4, 0, 2, 3), ('W4', 5, W4, 0, 1, 2), ('K33', 6, K33, 0, 1, 3),
         ('K4b', 4, K4, 0, 1, 2), ('penta', 5, pent, 0, 1, 2)]
res = [analyse(*t) for t in tests]
print("T>=0:", sum(r[0] for r in res), "/", len(res), "| move always:", sum(r[1] for r in res), "/", len(res),
      "| matching:", sum(r[2] for r in res), "/", len(res))
