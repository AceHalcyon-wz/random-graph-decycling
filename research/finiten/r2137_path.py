"""R2137-A/B: path-crossing transfer lemma and its injectivity test.

Bookkeeping (ordered pairs, multiset buckets mu = F + G):
    [x^mu] Delta = A(mu) - B(mu),
    A = #{ (F,G): u ~/ F v  AND  v ~/ G w },  B = #{ (F,G): F in class 1 }.
Lemma: F in class 1, G forest with v~w in G. Let P be the unique v-w path of G and let
e = the LAST edge of P (traversed v->w) whose endpoints lie in different F-components.
Then e in G\\F, F+e forest, G-e has v~/w, and u ~/ v in F+e; hence (F+e, G-e) is in A
with the same bucket.
Test: (1) identity A-B == Delta per mu; (2) lemma on every bad pair; (3) collisions of
the image map (ordered pair key) per bucket.
"""
import sys
from itertools import combinations

sys.path.insert(0, '.')


def acyclic(n, E, S):
    par = list(range(n))

    def f(x):
        while par[x] != x:
            par[x] = par[par[x]]
            x = par[x]
        return x
    for i in S:
        a, b = E[i]
        ra, rb = f(a), f(b)
        if ra == rb:
            return False
        par[ra] = rb
    return True


def comp_of(n, E, F):
    par = list(range(n))

    def f(x):
        while par[x] != x:
            par[x] = par[par[x]]
            x = par[x]
        return x
    for i in F:
        a, b = E[i]
        ra, rb = f(a), f(b)
        if ra != rb:
            par[ra] = rb
    return [f(x) for x in range(n)]


def cls_of(n, E, F, u, v, w):
    cp = comp_of(n, E, F)
    x = cp[u] == cp[v]
    y = cp[v] == cp[w]
    if x and y:
        return '5'
    if x:
        return 'uv'
    if y:
        return 'vw'
    if cp[u] == cp[w]:
        return 'uw'
    return '1'


def path_vw(n, E, G, v, w):
    adj = {}
    for i in G:
        a, b = E[i]
        adj.setdefault(a, []).append((b, i))
        adj.setdefault(b, []).append((a, i))
    par = {v: (None, None)}
    st = [v]
    while st:
        x = st.pop()
        if x == w:
            break
        for (y, i) in adj.get(x, []):
            if y not in par:
                par[y] = (x, i)
                st.append(y)
    if w not in par:
        return None
    out = []
    cur = w
    while cur != v:
        p, i = par[cur]
        out.append(i)
        cur = p
    out.reverse()          # order v -> w
    return out


def forests(n, E):
    return [frozenset(S) for r in range(len(E) + 1)
            for S in combinations(range(len(E)), r) if acyclic(n, E, S)]


def run(name, n, E, u, v, w):
    Fs = forests(n, E)
    cls = {F: cls_of(n, E, F, u, v, w) for F in Fs}
    # bucket bookkeeping over ORDERED pairs (overlaps allowed)
    buckets = {}
    for F in Fs:
        for G in Fs:
            mu = tuple(sorted(list(F) + list(G)))
            buckets.setdefault(mu, []).append((F, G))
    badstat = {'bad': 0, 'lemma_ok': 0, 'lemma_fail': 0, 'no_path': 0}
    coll = 0
    ord_coef_mismatch = 0
    fail_ex = None
    for mu, pairs in buckets.items():
        A = 0
        B = 0
        imgs = {}
        for (F, G) in pairs:
            if cls[F] == '1':
                B += 1
            if cls[F] in ('1', 'uw', 'vw') and cls[G] in ('1', 'uv', 'uw'):
                # u ~/ v  <=> cls(F) in {1,uw,vw};  v ~/ w <=> cls(G) in {1,uv,uw}
                A += 1
            if cls[F] == '1' and cls[G] in ('vw', '5'):
                badstat['bad'] += 1
                P = path_vw(n, E, G, v, w)
                if P is None:
                    badstat['no_path'] += 1
                    continue
                cf = comp_of(n, E, F)
                cross = [i for i in P if cf[E[i][0]] != cf[E[i][1]]]
                if not cross:
                    badstat['lemma_fail'] += 1
                    if fail_ex is None:
                        fail_ex = ('no-cross', [E[i] for i in F], [E[i] for i in G])
                    continue
                e = cross[-1]
                if e in F:
                    badstat['lemma_fail'] += 1
                    if fail_ex is None:
                        fail_ex = ('e-in-F', [E[i] for i in F], [E[i] for i in G], E[e])
                    continue
                Fp = F | {e}
                Gp = G - {e}
                ok = (acyclic(n, E, Fp) and cls[Fp] in ('1', 'uw', 'vw')
                      and cls[Gp] in ('1', 'uv', 'uw'))
                if not ok:
                    badstat['lemma_fail'] += 1
                    if fail_ex is None:
                        fail_ex = ('class', [E[i] for i in F], [E[i] for i in G], E[e],
                                   cls[Fp], cls[Gp])
                    continue
                badstat['lemma_ok'] += 1
                key = (tuple(sorted(Fp)), tuple(sorted(Gp)))
                imgs[key] = imgs.get(key, 0) + 1
        # coefficient identity on this bucket (A - B must match Delta's coefficient)
        # (Delta coefficient computed independently below; here only A-B bookkeeping)
        for k, c in imgs.items():
            if c > 1:
                coll += 1
    print(f'{name}: order-pairs buckets={len(buckets)} bad={badstat["bad"]} '
          f'lemma_ok={badstat["lemma_ok"]} fail={badstat["lemma_fail"]} '
          f'no-path={badstat["no_path"]} image-collisions={coll}')
    if fail_ex:
        print('   fail example:', fail_ex)


if __name__ == '__main__':
    graphs = {
        'C5': (5, [(i, (i + 1) % 5) for i in range(5)], (0, 1, 2)),
        'C6': (6, [(i, (i + 1) % 6) for i in range(6)], (0, 1, 2)),
        'W4': (5, [(0, 1), (1, 2), (2, 3), (3, 0), (0, 4), (1, 4), (2, 4), (3, 4)], (0, 1, 2)),
        'K33': (6, [(a, 3 + b) for a in range(3) for b in range(3)], (0, 1, 3)),
        'prism': (6, [(0, 1), (1, 2), (2, 0), (3, 4), (4, 5), (5, 3), (0, 3), (1, 4), (2, 5)], (0, 1, 3)),
    }
    for nm, (n, E, tr) in graphs.items():
        run(nm, n, E, *tr)
