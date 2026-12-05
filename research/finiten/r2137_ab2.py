"""R2137-B v2: A/B bookkeeping (fixed A count), per-bucket conflict and tightness statistics.

Per bucket mu:
  coef = A - B  (= [x^mu] Delta, must be >= 0),
  bad  = #{ (F,G): F in 1, v~w in G }  (need to be re-routed),
  apt  = #{ (F,G): u~|/F v, v~|/G w }  (slots),
  claimed = identity images of B cap A  union  path images of bad pairs;
  tight  = (coef == 0).
Report: conflicts (duplicate claims), tight buckets, and whether claimed >= B holds per bucket.
"""
import sys
from itertools import combinations

sys.path.insert(0, '.')
from r2137_path import acyclic, comp_of, cls_of, path_vw, forests


def pmul(P, Q):
    R = {}
    for a, ca in P.items():
        for b, cb in Q.items():
            k = tuple(sorted(a + b))
            R[k] = R.get(k, 0) + ca * cb
    return R


def padd(*Ps):
    R = {}
    for P in Ps:
        for k, c in P.items():
            R[k] = R.get(k, 0) + c
    return {k: c for k, c in R.items() if c}


def run(name, n, E, u, v, w, verbose=False):
    Fs = forests(n, E)
    cls = {F: cls_of(n, E, F, u, v, w) for F in Fs}
    sums = {c: {} for c in ('1', 'uv', 'vw', 'uw', '5')}
    for F in Fs:
        m = tuple(sorted(F))
        sums[cls[F]][m] = sums[cls[F]].get(m, 0) + 1
    z10 = padd(sums['1'], sums['uw'], sums['vw'])
    z01 = padd(sums['1'], sums['uv'], sums['uw'])
    z00 = padd(*sums.values())
    Delta = padd(pmul(z10, z01), {k: -c for k, c in pmul(z00, sums['1']).items()})
    buckets = {}
    for F in Fs:
        for G in Fs:
            mu = tuple(sorted(list(F) + list(G)))
            buckets.setdefault(mu, []).append((F, G))
    st = dict(buckets=len(buckets), coefbad=0, tight=0, tight_conflict=0, conflict=0,
              slack=0, min_slack=10**9, totalB=0, totalA=0, tightB=0)
    worst = []
    for mu, pairs in buckets.items():
        A = B = 0
        claims = {}
        nb = 0
        for (F, G) in pairs:
            cf, cg = cls[F], cls[G]
            inA = cf in ('1', 'uw', 'vw') and cg in ('1', 'uv', 'uw')
            if cf == '1':
                B += 1
                if inA:
                    A += 1
                    claims[(F, G)] = claims.get((F, G), 0) + 1
                else:
                    nb += 1
                    P = path_vw(n, E, G, v, w)
                    cc = comp_of(n, E, F)
                    cross = [i for i in P if cc[E[i][0]] != cc[E[i][1]]]
                    e = cross[-1]
                    img = (frozenset(F | {e}), frozenset(G - {e}))
                    claims[img] = claims.get(img, 0) + 1
                    A += 1
            elif inA:
                A += 1
        coef = Delta.get(mu, 0)
        if A - B != coef:
            st['coefbad'] += 1
        dup = sum(c - 1 for c in claims.values() if c > 1)
        st['conflict'] += dup
        st['totalB'] += B
        st['totalA'] += A
        st['slack'] += coef
        st['min_slack'] = min(st['min_slack'], coef)
        if coef == 0:
            st['tight'] += 1
            st['tightB'] += B
            if dup:
                st['tight_conflict'] += 1
                if len(worst) < 6:
                    worst.append((mu, B, A, nb, dup, pairs[:3]))
    print(f'{name}: buckets={st["buckets"]} coefbad={st["coefbad"]} B={st["totalB"]} A={st["totalA"]} '
          f'coef-sum={st["slack"]} min-coef={st["min_slack"]} | tight-buckets={st["tight"]} '
          f'(B in tight={st["tightB"]}) tight-with-conflict={st["tight_conflict"]} '
          f'all-conflict-dup={st["conflict"]}')
    if verbose:
        for t in worst:
            print('   tight conflict: mu=', [E[i] for i in t[0]], 'B,A,bad,dup=', t[1:5])


if __name__ == '__main__':
    graphs = {
        'C5': (5, [(i, (i + 1) % 5) for i in range(5)], (0, 1, 2)),
        'C6': (6, [(i, (i + 1) % 6) for i in range(6)], (0, 1, 2)),
        'W4': (5, [(0, 1), (1, 2), (2, 3), (3, 0), (0, 4), (1, 4), (2, 4), (3, 4)], (0, 1, 2)),
        'K33': (6, [(a, 3 + b) for a in range(3) for b in range(3)], (0, 1, 3)),
        'prism': (6, [(0, 1), (1, 2), (2, 0), (3, 4), (4, 5), (5, 3), (0, 3), (1, 4), (2, 5)], (0, 1, 3)),
    }
    for nm, (n, E, tr) in graphs.items():
        run(nm, n, E, *tr, verbose=(nm in ('W4', 'K33')))
