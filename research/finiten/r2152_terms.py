"""R2152: certificate-space scan over term subsets.

Delta = pq + rp + rq + r^2 + rx - xD   (monomial form; single negative xD).
For each subset S of the positive monomials, test the exact polynomial
inequality  sum_{m in S} m  >=  xD   (coefficient-wise, then value-wise).
A subset that works everywhere gives a two-block certificate for Delta >= 0.
"""
import sys
from itertools import combinations

sys.path.insert(0, 'research/finiten')
from r2150_sep import class_arrays
from r2151_split import check  # noqa  (reused only for imports; not run)


def pmul(a, b):
    o = [0] * (len(a) + len(b) - 1)
    for i, ai in enumerate(a):
        if ai:
            for j, bj in enumerate(b):
                if bj:
                    o[i + j] += ai * bj
    return o


def padd(*terms):
    l = max(len(t) for t in terms)
    o = [0] * l
    for t in terms:
        for i, c in enumerate(t):
            o[i] += c
    return o


def psub(a, b):
    l = max(len(a), len(b))
    o = [0] * l
    for i, c in enumerate(a):
        o[i] += c
    for i, c in enumerate(b):
        o[i] -= c
    return o


def peval(a, t):
    s = 0.0
    for c in reversed(a):
        s = s * t + c
    return s


CANDS = {
    'pq': lambda x, p, q, r, D, Z: pmul(p, q),
    'rx': lambda x, p, q, r, D, Z: pmul(r, x),
    'r(p+q+r)': lambda x, p, q, r, D, Z: pmul(r, padd(p, q, r)),
    'pq+r(p+q+r)': lambda x, p, q, r, D, Z: padd(pmul(p, q), pmul(r, padd(p, q, r))),
    'r(Z-D)+pq': lambda x, p, q, r, D, Z: padd(pmul(p, q), pmul(r, psub(Z, D))),
    'r(Z-D)': lambda x, p, q, r, D, Z: pmul(r, psub(Z, D)),
    'rx+pq': lambda x, p, q, r, D, Z: padd(pmul(r, x), pmul(p, q)),
    'rx+r(p+q+r)': lambda x, p, q, r, D, Z: padd(pmul(r, x), pmul(r, padd(p, q, r))),
}

TVALS = (0.5, 1.0, 2.0, 3.0)


def run(n, E, st):
    for (u, v, w) in combinations(range(n), 3):
        x, p, q, r, D = class_arrays(n, E, u, v, w)
        Z = [x[i] + p[i] + q[i] + r[i] + D[i] for i in range(len(x))]
        if all(c == 0 for c in r):
            continue
        st['kernel'] += 1
        bad = pmul(x, D)
        for name, f in CANDS.items():
            d = psub(f(x, p, q, r, D, Z), bad)
            st[name]['n'] += 1
            if any(c < 0 for c in d):
                st[name]['coef'] += 1
                if st[name]['wit'] is None and len(E) <= 4:
                    st[name]['wit'] = (n, E, (u, v, w), d)
                if any(peval(d, t) < -1e-9 for t in TVALS):
                    st[name]['val'] += 1


if __name__ == '__main__':
    import random
    rng = random.Random(20261102)
    st = {'kernel': 0}
    for name in CANDS:
        st[name] = {'n': 0, 'coef': 0, 'val': 0, 'wit': None}
    for n in range(3, 5):
        pairs = list(combinations(range(n), 2))
        for s in range(1 << len(pairs)):
            E = [pairs[i] for i in range(len(pairs)) if s >> i & 1]
            run(n, E, st)
    for n, cnt, mmax in ((5, 120, 10), (6, 50, 12), (7, 15, 13)):
        for _ in range(cnt):
            pairs = list(combinations(range(n), 2))
            idx = rng.sample(range(len(pairs)), min(mmax, len(pairs)))
            E = [pairs[i] for i in idx]
            run(n, E, st)
    print('kernel triples:', st['kernel'], flush=True)
    for name in CANDS:
        s = st[name]
        print(f'  {name:16s}: coef-fail {s["coef"]:5d}/{s["n"]:5d} '
              f'({100.0 * s["coef"] / max(1, s["n"]):5.1f}%), '
              f'val-fail {s["val"]:5d}', flush=True)
        if s['wit'] is not None:
            print(f'      witness n={s["wit"][0]} E={s['wit'][1]} tri={s['wit'][2]} '
                  f'diff={s["wit"][3]}', flush=True)
