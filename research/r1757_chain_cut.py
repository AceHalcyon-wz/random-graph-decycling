# -*- coding: utf-8 -*-
"""R1757: chain-cut correction of the chain-core formula (R1755-A erratum test).

Two independent objects are tested here.

(A) LEMMA TEST.  For a connected multigraph C with x = max(0, e - v), is the
    pseudoforest vertex-deletion number  pdel(C) = min{|W|: C - W pseudoforest}
    always <= x ?  (Exhaustive simple graphs n<=7, random multigraphs.)

(B) CHAIN-CORE FORMULA.  G = K + chains (chain i = path with m_i internal
    vertices between two kernel vertices; K = branch-vertex multigraph with
    direct branch-branch edges).
      old (R1755-A):  kmax(G) =? sum m_i + max_A [ |A| - Exc_K(A) ],
                      Exc_K(A) = sum_comp (e_c - v_c)^+ of K[A].
      new:            tau(A) = sum_comp (e_c - v_c)^+ of M[A]  (M = K plus
                      every chain as an edge), admissible iff K[A] pseudoforest;
                      kmax(G) = ? sum m_i + max_A [ |A| - tau(A) ]
                              = ? sum m_i + kmax(M)   (additivity in M).

(C) TOP-LAYER COUNT.  N_kmax(G) =? sum over admissible A with |A|-tau(A)=k*
    of sum over minimum cut sets C (chains) of prod_{i in C} m_i.

usage: python research/r1757_chain_cut.py lemma|formula|count|all
"""
from __future__ import annotations
import io, json, os, random, sys, time
import numpy as np

OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                   'decycling_results', 'finiten')


# ---------------------------------------------------------------- utilities
class DSU:
    __slots__ = ('p',)
    def __init__(self, n):
        self.p = list(range(n))
    def find(self, a):
        p = self.p
        while p[a] != a:
            p[a] = p[p[a]]
            a = p[a]
        return a
    def union(self, a, b):
        ra, rb = self.find(a), self.find(b)
        if ra != rb:
            self.p[ra] = rb


def is_pf(n, edges):
    """pseudoforest test on vertices 0..n-1 by per-component e<=v (multigraph,
    loops allowed)."""
    d = DSU(n)
    for (u, v) in edges:
        if u != v:
            d.union(u, v)
    ev, vv = {}, {}
    for (u, v) in edges:
        r = d.find(u)
        ev[r] = ev.get(r, 0) + 1
    for w in range(n):
        r = d.find(w)
        vv[r] = vv.get(r, 0) + 1
    for r, e in ev.items():
        if e > vv.get(r, 0):
            return False
    return True


def excess_pf(n, edges):
    """sum_comp (e_c - v_c)^+ for the multigraph on vertices 0..n-1."""
    d = DSU(n)
    for (u, v) in edges:
        if u != v:
            d.union(u, v)
    ev, vv = {}, {}
    for (u, v) in edges:
        r = d.find(u)
        ev[r] = ev.get(r, 0) + 1
    for w in range(n):
        r = d.find(w)
        vv[r] = vv.get(r, 0) + 1
    tot = 0
    for r, v in vv.items():
        e = ev.get(r, 0)
        if e > v:
            tot += e - v
    return tot


def kmax_exact(nv, edges):
    """exact k_max and N_kmax of the induced-pseudoforest family (nv <= 24)."""
    N = 1 << nv
    g = np.zeros(N, dtype=np.int16)
    for (u, v) in edges:
        if u == v:
            g[1 << u] += 1
        else:
            g[(1 << u) | (1 << v)] += 1
    for i in range(nv):
        bit = 1 << i
        idx = np.arange(N)
        has = (idx & bit) != 0
        g[has] += g[idx[has] ^ bit]
    pc = np.zeros(N, dtype=np.int16)
    for i in range(1, N):
        pc[i] = pc[i >> 1] + (i & 1)
    f = (g - pc).astype(np.int16)
    for i in range(nv):
        bit = 1 << i
        idx = np.arange(N)
        has = (idx & bit) != 0
        f[has] = np.maximum(f[has], f[idx[has] ^ bit])
    ok = f <= 0
    k = int(pc[ok].max())
    return k, int((pc[ok] == k).sum()), int(ok.astype(np.int64).sum())


def er_graph(n, c, rng):
    es = set()
    while len(es) < int(round(c * n / 2)):
        u = rng.randrange(n); v = rng.randrange(n)
        if u == v:
            continue
        es.add((min(u, v), max(u, v)))
    return sorted(es)


def core_two(n, es):
    adj = {v: set() for v in range(n)}
    for (u, v) in es:
        adj[u].add(v); adj[v].add(u)
    alive = set(range(n))
    stack = [v for v in alive if len(adj[v]) <= 1]
    while stack:
        v = stack.pop()
        if v not in alive:
            continue
        alive.discard(v)
        for w in list(adj[v]):
            adj[w].discard(v)
            if len(adj[w]) <= 1 and w in alive:
                stack.append(w)
        adj[v].clear()
    E = [(u, v) for (u, v) in es if u in alive and v in alive]
    return sorted(alive), E


def decompose(nv, edges):
    """-> branch list, kernel edges (multi), chains [(x,y,m)], sum_m.
    chain = maximal degree-2 path between branch vertices (x may equal y)."""
    adj = {v: [] for v in range(nv)}
    for i, (u, v) in enumerate(edges):
        adj[u].append((v, i)); adj[v].append((u, i))
    deg = {v: len(adj[v]) for v in adj}
    branch = sorted(v for v in adj if deg[v] >= 3)
    if not branch:
        return None
    bset = set(branch)
    used = set()
    kedge, chains = [], []
    sum_m = 0
    for s in branch:
        for (w, ei) in adj[s]:
            if ei in used:
                continue
            used.add(ei)
            cur, m = w, 0
            okend = True
            while cur not in bset:
                m += 1
                nxt = None
                for (z, ej) in adj[cur]:
                    if ej != ei:
                        nxt = (z, ej)
                        break
                if nxt is None:
                    okend = False
                    break
                used.add(nxt[1])
                cur, ei = nxt[0], nxt[1]
            if not okend:
                continue
            if m == 0:
                kedge.append((s, cur))
            else:
                chains.append((s, cur, m))
                sum_m += m
    return branch, kedge, chains, sum_m


def build_G(nK, kedge, chains):
    """subdivided graph: kernel vertices 0..nK-1, chain interiors appended."""
    E = list(kedge)
    n = nK
    for (x, y, m) in chains:
        prev = x
        for _ in range(m):
            E.append((prev, n)); prev = n; n += 1
        E.append((prev, y))
    return n, E


def formula_values(nK, kedge, chains):
    """old Exc_K formula, corrected tau formula, and kmax(M)."""
    # M = kernel edges + chains as single edges
    Medges = list(kedge) + [(x, y) for (x, y, m) in chains]
    kM, nkM, _ = kmax_exact(nK, Medges)
    best_old, best_new = -10 ** 9, -10 ** 9
    arg_old, arg_new = 0, 0
    lo = [1 << i for i in range(nK)]
    for A in range(1 << nK):
        verts = [i for i in range(nK) if (A >> i) & 1]
        na = len(verts)
        idx = {v: k for k, v in enumerate(verts)}
        Ke = [(idx[u], idx[v]) for (u, v) in kedge if (A >> u) & 1 and (A >> v) & 1]
        Ce = [(idx[u], idx[v]) for (u, v, m) in chains if (A >> u) & 1 and (A >> v) & 1]
        Me = Ke + Ce
        o = na - excess_pf(na, Ke)
        if o > best_old:
            best_old, arg_old = o, 1
        elif o == best_old:
            arg_old += 1
        nw = -10 ** 9
        if is_pf(na, Ke):
            nw = na - excess_pf(na, Me)
        if nw > best_new:
            best_new, arg_new = nw, 1
        elif nw == best_new:
            arg_new += 1
    return dict(kM=kM, NkM=nkM, old=best_old, new=best_new,
                arg_old=arg_old, arg_new=arg_new)


def top_count(nK, kedge, chains, kstar):
    """exact top-layer count via the minimum-cut-set identity."""
    tot = 0
    for A in range(1 << nK):
        verts = [i for i in range(nK) if (A >> i) & 1]
        na = len(verts)
        idx = {v: k for k, v in enumerate(verts)}
        Ke = [(idx[u], idx[v]) for (u, v) in kedge if (A >> u) & 1 and (A >> v) & 1]
        if not is_pf(na, Ke):
            continue
        Cins = [(idx[u], idx[v], m) for (u, v, m) in chains
                if (A >> u) & 1 and (A >> v) & 1]
        Me = Ke + [(u, v) for (u, v, m) in Cins]
        tau = excess_pf(na, Me)
        if na - tau != kstar:
            continue
        # enumerate cut sets of chains of size tau
        q = len(Cins)
        for S in range(1 << q):
            if bin(S).count('1') != tau:
                continue
            rest = [Me[j] for j in range(len(Ke))] + \
                   [Cins[j][:2] for j in range(q) if not (S >> j) & 1]
            if is_pf(na, rest):
                w = 1
                for j in range(q):
                    if (S >> j) & 1:
                        w *= Cins[j][2]
                tot += w
    return tot


# ---------------------------------------------------------------- (A) lemma
def pdel(n, edges):
    """min |W| with C-W pseudoforest (brute force)."""
    if is_pf(n, edges):
        return 0
    for k in range(1, n + 1):
        idxs = list(range(n))
        for W in _subsets(idxs, k):
            ws = set(W)
            rem = [i for i in range(n) if i not in ws]
            mp = {v: j for j, v in enumerate(rem)}
            E2 = [(mp[u], mp[v]) for (u, v) in edges if u not in ws and v not in ws]
            if is_pf(len(rem), E2):
                return k
    return n


def _subsets(xs, k):
    import itertools
    return itertools.combinations(xs, k)


def lemma_scan(nmax=6, samples=0, seed=1, rand_simple=0):
    """exhaustive simple connected graphs n<=nmax; then random multigraphs."""
    rep = dict(simple=[], multi=[], viol=0, tested=0)
    for n in range(1, nmax + 1):
        pairs = [(i, j) for i in range(n) for j in range(i + 1, n)]
        bad = 0; tested = 0; worst = 0
        Conn = None
        for mask in range(1 << len(pairs)):
            E = [pairs[k] for k in range(len(pairs)) if (mask >> k) & 1]
            if n > 1 and not _connected(n, E):
                continue
            tested += 1
            x = max(0, len(E) - n)
            p = pdel(n, E)
            worst = max(worst, p - x)
            if p > x:
                bad += 1
                if len(rep['simple']) < 8:
                    rep['simple'].append(dict(n=n, E=E, x=x, pdel=p))
                rep['viol'] += 1
        rep['tested'] += tested
        print('  simple n=%d: connected=%d  violations=%d  max(pdel-x)=%d'
              % (n, tested, bad, worst), flush=True)
    if rand_simple:
        rng = random.Random(seed + 5)
        for n in (7, 8):
            bad = 0; tested = 0
            for _ in range(rand_simple):
                pairs = [(i, j) for i in range(n) for j in range(i + 1, n)]
                p = rng.uniform(0.15, 0.6)
                E = [e for e in pairs if rng.random() < p]
                if not _connected(n, E):
                    continue
                tested += 1
                x = max(0, len(E) - n)
                q = pdel(n, E)
                if q > x:
                    bad += 1
                    if len(rep['simple']) < 8:
                        rep['simple'].append(dict(n=n, E=E, x=x, pdel=q))
                    rep['viol'] += 1
            rep['tested'] += tested
            print('  random simple n=%d: %d  violations=%d' % (n, tested, bad), flush=True)
    # random multigraphs
    if samples:
        rng = random.Random(seed)
        bad = 0
        for it in range(samples):
            n = rng.randint(2, 6)
            m = rng.randint(n - 1, n + 4)
            E = []
            for _ in range(m):
                u = rng.randrange(n); v = rng.randrange(n)
                E.append((u, v) if u != v else (u, u))
            if not _connected_m(n, E):
                continue
            x = max(0, len(E) - n)
            p = pdel(n, E)
            if p > x:
                bad += 1
                if len(rep['multi']) < 8:
                    rep['multi'].append(dict(n=n, E=E, x=x, pdel=p))
                rep['viol'] += 1
        print('  random multigraphs: %d  violations=%d' % (samples, bad), flush=True)
    return rep


def _connected(n, E):
    if n == 0:
        return True
    d = DSU(n)
    for (u, v) in E:
        d.union(u, v)
    return len({d.find(i) for i in range(n)}) == 1


def _connected_m(n, E):
    d = DSU(n)
    for (u, v) in E:
        d.union(u, v)
    return len({d.find(i) for i in range(n)}) == 1


# ---------------------------------------------------------------- (B)/(C)
def run_structured():
    """explicit witnesses and structured kernels."""
    rep = dict(cases=[])
    # R1736-B witness: K4 + chain(0,3) m=1 + chain(1,2) m=2
    tests = []
    tests.append(('R1736B', 4, [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)],
                  [(0, 3, 1), (1, 2, 2)]))
    tests.append(('K4chain', 4, [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)],
                  [(0, 3, 2)]))
    tests.append(('K33chain', 6,
                  [(0, 3), (0, 4), (0, 5), (1, 3), (1, 4), (1, 5), (2, 3), (2, 4), (2, 5)],
                  [(0, 1, 1), (3, 4, 2)]))
    tests.append(('K5', 5,
                  [(i, j) for i in range(5) for j in range(i + 1, 5)],
                  [(0, 1, 1), (2, 3, 1)]))
    tests.append(('merge2', 8,
                  [(i, j) for i in range(4) for j in range(i + 1, 4)] +
                  [(4 + i, 4 + j) for i in range(4) for j in range(i + 1, 4)] +
                  [(0, 4)],
                  [(1, 5, 1)]))
    tests.append(('lollipop', 4,
                  [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)],
                  [(0, 0, 2)]))
    tests.append(('W4', 5,
                  [(0, 1), (0, 2), (0, 3), (0, 4), (1, 2), (1, 3), (1, 4), (2, 3)],
                  [(2, 4, 1), (3, 4, 2)]))
    for (tag, nK, kedge, chains) in tests:
        nG, EG = build_G(nK, kedge, chains)
        kG, NG, _ = kmax_exact(nG, EG)
        sum_m = sum(m for (_, _, m) in chains)
        fv = formula_values(nK, kedge, chains)
        kstar = kG - sum_m
        tc = top_count(nK, kedge, chains, kstar) if nK <= 8 and len(chains) <= 8 else None
        rec = dict(tag=tag, nK=nK, nG=nG, mG=len(EG), sum_m=sum_m, kG=kG, NG=NG,
                   old=fv['old'], new=fv['new'], kmaxM=fv['kM'], NkM=fv['NkM'],
                   pred_old=sum_m + fv['old'], pred_new=sum_m + fv['new'],
                   pred_M=sum_m + fv['kM'], kstar=kstar,
                   arg_old=fv['arg_old'], arg_new=fv['arg_new'], top_count=tc)
        rep['cases'].append(rec)
        print('  %-9s nG=%2d mG=%2d sum_m=%2d | kG=%2d  pred_old=%2d pred_new=%2d predM=%2d'
              ' | NkmaxG=%d  top_id=%s  #arg_new=%d'
              % (tag, nG, len(EG), sum_m, kG, rec['pred_old'], rec['pred_new'],
                 rec['pred_M'], NG, tc, fv['arg_new']), flush=True)
    return rep


def run_random_core(n_target=22, ncases=8, seed=20261028):
    rng = random.Random(seed)
    rep = dict(cases=[])
    done = 0
    while done < ncases:
        G = er_graph(n_target + 2, 3.0, rng)
        al, E = core_two(n_target + 2, G)
        nv = len(al)
        if nv < 9 or nv > 24:
            continue
        mp = {v: i for i, v in enumerate(al)}
        Em = [(mp[u], mp[v]) for (u, v) in E]
        dec = decompose(nv, Em)
        if dec is None:
            continue
        branch, kedge, chains, sum_m = dec
        nK = len(branch)
        if nK > 16 or len(chains) > 30:
            continue
        km = {v: i for i, v in enumerate(branch)}
        Ke = [(km[u], km[v]) for (u, v) in kedge]
        Ch = [(km[u], km[v], m) for (u, v, m) in chains]
        t0 = time.time()
        kG, NG, _ = kmax_exact(nv, Em)
        fv = formula_values(nK, Ke, Ch)
        kstar = kG - sum_m
        rec = dict(n_core=nv, m_core=len(Em), nK=nK, mK=len(Ke), nch=len(Ch),
                   sum_m=sum_m, kG=kG, NG=NG, old=fv['old'], new=fv['new'],
                   kmaxM=fv['kM'], NkM=fv['NkM'],
                   ok_old=(sum_m + fv['old'] == kG),
                   ok_new=(sum_m + fv['new'] == kG),
                   ok_M=(sum_m + fv['kM'] == kG),
                   kstar=kstar, arg_old=fv['arg_old'], arg_new=fv['arg_new'],
                   top_id=(top_count(nK, Ke, Ch, kstar) if (nK <= 7 and len(Ch) <= 9) else None))
        rep['cases'].append(rec)
        print('  core n=%2d m=%2d | K n=%2d m=%2d ch=%d sum_m=%2d | kG=%2d old=%s '
              'new=%s M=%s | NkmaxG=%2d NkmaxM=%2d #arg_new=%d top=%s (%.1fs)'
              % (nv, len(Em), nK, len(Ke), len(Ch), sum_m, kG,
                 'OK' if rec['ok_old'] else 'NO', 'OK' if rec['ok_new'] else 'NO',
                 'OK' if rec['ok_M'] else 'NO', NG, fv['NkM'], fv['arg_new'],
                 str(rec['top_id']), time.time() - t0), flush=True)
        done += 1
    ok = [c['ok_new'] for c in rep['cases']]
    print('\n[CORRECTED FORMULA] ok_new %d/%d ; ok_old %d/%d ; ok_M %d/%d'
          % (sum(ok), len(ok), sum(c['ok_old'] for c in rep['cases']), len(ok),
             sum(c['ok_M'] for c in rep['cases']), len(ok)), flush=True)
    return rep


def run_identity(nmax=5, nsets=6, seed=11):
    """exhaustive small kernels x sampled chain sets: exact top-layer identity
    N_kmax(G) == sum over A* of weighted minimum cut sets, and additivity."""
    rng = random.Random(seed)
    rep = dict(cases=[], ok_id=0, ok_add=0, ok_new=0, bad=[])
    for nK in range(3, nmax + 1):
        pairs = [(i, j) for i in range(nK) for j in range(i + 1, nK)]
        for mask in range(1 << len(pairs)):
            Ke = [pairs[k] for k in range(len(pairs)) if (mask >> k) & 1]
            if nK > 1 and not _connected(nK, Ke):
                continue
            for _ in range(nsets):
                q = rng.randint(0, min(3, len(pairs)))
                Ch = []
                for (u, v) in rng.sample(pairs, q):
                    Ch.append((u, v, rng.choice((1, 1, 2))))
                nG, EG = build_G(nK, Ke, Ch)
                if nG > 20:
                    continue
                kG, NG, _ = kmax_exact(nG, EG)
                sum_m = sum(m for (_, _, m) in Ch)
                fv = formula_values(nK, Ke, Ch)
                tc = top_count(nK, Ke, Ch, kG - sum_m)
                okid = (tc == NG)
                okadd = (sum_m + fv['kM'] == kG)
                oknew = (sum_m + fv['new'] == kG)
                rep['ok_id'] += okid
                rep['ok_add'] += okadd
                rep['ok_new'] += oknew
                if not (okid and okadd and oknew) and len(rep['bad']) < 6:
                    rep['bad'].append(dict(nK=nK, K=Ke, chains=Ch, kG=kG, NG=NG,
                                           top=tc, add=sum_m + fv['kM'], new=sum_m + fv['new']))
                rep['cases'].append(dict(nK=nK, ch=len(Ch), kG=kG, NG=NG, top=tc,
                                         ok=bool(okid and okadd and oknew)))
    n = len(rep['cases'])
    print('[IDENTITY] cases=%d  id=%d  add=%d  new=%d' % (n, rep['ok_id'], rep['ok_add'], rep['ok_new']))
    if rep['bad']:
        print('  first failures:', rep['bad'][:2], flush=True)
    return rep


if __name__ == '__main__':
    mode = sys.argv[1] if len(sys.argv) > 1 else 'all'
    payload = {}
    if mode in ('lemma', 'all'):
        print('[A] lemma scan', flush=True)
        payload['lemma'] = lemma_scan(nmax=6, samples=3000, seed=7, rand_simple=1200)
    if mode in ('identity', 'all'):
        print('[C] exhaustive top-layer identity', flush=True)
        payload['identity'] = run_identity(5, 6, 11)
    if mode in ('formula', 'all'):
        print('[B] structured witnesses', flush=True)
        payload['struct'] = run_structured()
        print('[B] random ER cores', flush=True)
        payload['cores'] = run_random_core(22, 8, 20261028)
    os.makedirs(OUT, exist_ok=True)
    p = os.path.join(OUT, 'r1757_chain_cut.json')
    old = {}
    if os.path.exists(p):
        try:
            old = json.loads(io.open(p, encoding='utf-8').read())
        except Exception:
            old = {}
    old.update(payload)
    io.open(p, 'w', encoding='utf-8').write(json.dumps(old, indent=1))
    print('saved ->', p)
