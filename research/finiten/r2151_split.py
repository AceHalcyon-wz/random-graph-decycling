"""R2151: the r-vs-u split of the kernel case.

Exact identities (all coefficient-wise, t-graded):
  Delta = p*q + r*(Z-u) - x*u
        = p*q + r*p + r*q + r^2 + x*(r-u)
        = p*q + u*(p+q+r) + (Z-u)*(r-u) .
Hence if r >= u coefficient-wise then Delta >= 0 coefficient-wise (all terms
monomial-positive), i.e. a one-line certificate.  This script measures how much
of the kernel (r > 0) is covered by that certificate and dumps minimal failures.
"""
import sys
from itertools import combinations

sys.path.insert(0, 'research/finiten')
from r2150_sep import class_arrays, acyclic, conn, random_graph  # noqa


def is_sep(n, E, u, v, w):
    E2 = [(a, b) for (a, b) in E if v not in (a, b)]
    par = {x: x for x in range(n) if x != v}

    def f(x):
        while par[x] != x:
            par[x] = par[par[x]]
            x = par[x]
        return x
    for (a, b) in E2:
        if a in par and b in par:
            ra, rb = f(a), f(b)
            if ra != rb:
                par[ra] = rb
    return f(u) != f(w)


def check(n, E, tag, st):
    for (u, v, w) in combinations(range(n), 3):
        x, p, q, r, t3 = class_arrays(n, E, u, v, w)
        Z = [x[i] + p[i] + q[i] + r[i] + t3[i] for i in range(len(x))]
        if all(c == 0 for c in r):
            continue                      # separator case: Delta == 0 (R2150-A)
        st['kernel'] += 1
        # identity check: p*q + r*(Z-u) - x*u  ==  p*q + u*(p+q+r) + (Z-u)*(r-u)
        def pmul(a, b):
            o = [0] * (len(a) + len(b) - 1)
            for i, ai in enumerate(a):
                if ai:
                    for j, bj in enumerate(b):
                        if bj:
                            o[i + j] += ai * bj
            return o

        def padd(a, b, s=1, l=None):
            l = max(len(a), len(b)) if l is None else l
            o = [0] * l
            for i, ai in enumerate(a):
                o[i] += ai
            for i, bi in enumerate(b):
                o[i] += s * bi
            return o
        A1 = padd(pmul(p, q), pmul(r, padd(Z, t3, -1)))
        A1 = padd(A1, pmul(x, t3), -1)
        A2 = padd(pmul(p, q), pmul(t3, padd(padd(p, q), r)))
        A2 = padd(A2, pmul(padd(Z, t3, -1), padd(r, t3, -1)))
        assert A1 == A2, ('identity mismatch', tag, u, v, w, A1, A2)
        st['id_ok'] += 1
        # does r >= u hold coefficient-wise?
        m = max(len(r), len(t3))
        rr = r + [0] * (m - len(r))
        uu = t3 + [0] * (m - len(t3))
        if all(a >= b for a, b in zip(rr, uu)):
            st['cert_ok'] += 1
        else:
            st['cert_fail'] += 1
            if len(st['witness']) < 4:
                st['witness'].append((tag, n, E, (u, v, w), rr, uu))


if __name__ == '__main__':
    import random
    rng = random.Random(20261102)
    st = {'kernel': 0, 'id_ok': 0, 'cert_ok': 0, 'cert_fail': 0, 'witness': []}
    for n in range(3, 5):
        pairs = list(combinations(range(n), 2))
        for s in range(1 << len(pairs)):
            E = [pairs[i] for i in range(len(pairs)) if s >> i & 1]
            check(n, E, f'exh n={n}', st)
    for n, cnt, mmax in ((5, 150, 10), (6, 60, 12), (7, 20, 13)):
        for _ in range(cnt):
            E = random_graph(n, rng.randint(n - 1, mmax), rng)
            check(n, E, f'rnd n={n}', st)
    print(f"kernel triples: {st['kernel']}; identity ok: {st['id_ok']}; "
          f"r>=u certificate holds: {st['cert_ok']} "
          f"({100.0 * st['cert_ok'] / max(1, st['kernel']):.1f}%); "
          f"fails: {st['cert_fail']}", flush=True)
    for wt in st['witness'][:3]:
        print('  WITNESS', wt[0], 'n=%d' % wt[1], wt[2], wt[3], 'r=', wt[4], 'u=', wt[5],
              flush=True)
