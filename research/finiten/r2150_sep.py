"""R2150: the separator case of T_c >= 0.

Key reduction (exact, for t > 0):
  v separates u from w in H  <=>  r := C_uw - C_uvw = 0
  =>  Delta = p*q - x*u
     (x = #forests with u,v,w all separated, p = (u~v only), q = (v~w only),
      u = C_uvw = #forests connecting all three)
So in the separator case T_c >= 0 becomes the "middle dominates extremes"
inequality p*q >= x*u.

This script gates:
 (a) the reduction itself (r == 0  <=>  v separates u,w),
 (b) p*q - x*u >= 0 value-wise at several t,
 (c) p*q - x*u >= 0 coefficient-wise (stronger).
"""
import sys
from itertools import combinations

T_VALUES = (0.5, 1.0, 2.0, 3.0)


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


def conn(n, E, S, z, w):
    par = list(range(n))

    def f(x):
        while par[x] != x:
            par[x] = par[par[x]]
            x = par[x]
        return x
    for i in S:
        a, b = E[i]
        ra, rb = f(a), f(b)
        if ra != rb:
            par[ra] = rb
    return f(z) == f(w)


def sep_in_graph(n, E, u, v, w):
    """is u disconnected from w after deleting v?"""
    E2 = [(a, b) for (a, b) in E if v not in (a, b)]
    n2 = n
    idx = [i for i in range(n2) if i != v]
    par = {x: x for x in idx}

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


def class_arrays(n, E, u, v, w):
    m = len(E)
    x = [0] * (m + 1)
    p = [0] * (m + 1)
    q = [0] * (m + 1)
    r = [0] * (m + 1)
    t3 = [0] * (m + 1)
    for sz in range(m + 1):
        for S in combinations(range(m), sz):
            if not acyclic(n, E, S):
                continue
            uv = conn(n, E, S, u, v)
            vw = conn(n, E, S, v, w)
            uw = conn(n, E, S, u, w)
            if uv and vw:
                t3[sz] += 1
            elif uv:
                p[sz] += 1
            elif vw:
                q[sz] += 1
            elif uw:
                r[sz] += 1
            else:
                x[sz] += 1
    return x, p, q, r, t3


def poly_mul(a, b):
    out = [0] * (len(a) + len(b) - 1)
    for i, ai in enumerate(a):
        if ai:
            for j, bj in enumerate(b):
                if bj:
                    out[i + j] += ai * bj
    return out


def poly_eval(a, t):
    s = 0.0
    for c in reversed(a):
        s = s * t + c
    return s


def check(n, E, tag, stats):
    for (u, v, w) in combinations(range(n), 3):
        primal = sep_in_graph(n, E, u, v, w)
        x, p, q, r, t3 = class_arrays(n, E, u, v, w)
        sep_by_r = all(c == 0 for c in r)
        if primal != sep_by_r:
            stats['red_bad'] += 1
            if stats['red_bad'] <= 3:
                print(f'   RED-MISMATCH {tag} {u,v,w} primal={primal} r={r}', flush=True)
            continue
        if not primal:
            continue
        stats['sep'] += 1
        diff = [a - b for a, b in zip(poly_mul(p, q), poly_mul(x, t3))]
        if all(c == 0 for c in diff):
            stats['zero'] += 1
        else:
            stats['nonzero'] += 1
            if stats['nonzero'] <= 3:
                print(f'   NONZERO-DIFF {tag} {u,v,w} p*q-x*u={diff}', flush=True)
        # (c) coefficient-wise
        if any(c < 0 for c in diff):
            stats['coef_bad'] += 1
            if stats['coef_bad'] <= 3:
                print(f'   COEF-FAIL {tag} {u,v,w} p*q-x*u={diff}', flush=True)
        # (b) value-wise
        for t in T_VALUES:
            if poly_eval(diff, t) < -1e-9:
                stats['val_bad'] += 1
                if stats['val_bad'] <= 3:
                    print(f'   VAL-FAIL {tag} {u,v,w} t={t} val={poly_eval(diff,t):.3f}',
                          flush=True)
                break


def random_graph(n, m, rng):
    pairs = list(combinations(range(n), 2))
    idx = rng.sample(range(len(pairs)), min(m, len(pairs)))
    return [pairs[i] for i in idx]


if __name__ == '__main__':
    import random
    rng = random.Random(20261102)
    stats = {'sep': 0, 'red_bad': 0, 'coef_bad': 0, 'val_bad': 0,
             'zero': 0, 'nonzero': 0}
    # exhaustive n <= 4, sampled n = 5..7
    for n in range(3, 5):
        pairs = list(combinations(range(n), 2))
        for s in range(1 << len(pairs)):
            E = [pairs[i] for i in range(len(pairs)) if s >> i & 1]
            check(n, E, f'exh n={n}', stats)
    for n, cnt, mmax in ((5, 200, 10), (6, 60, 12), (7, 25, 13)):
        for t in range(cnt):
            E = random_graph(n, rng.randint(n - 1, mmax), rng)
            check(n, E, f'rnd n={n} m={len(E)}', stats)
    print(f"separator triples tested: {stats['sep']}; "
          f"reduction mismatches: {stats['red_bad']}; "
          f"coefficient-wise failures of p*q-x*u: {stats['coef_bad']}; "
          f"value-wise failures: {stats['val_bad']}; "
          f"IDENTICALLY ZERO: {stats['zero']}, nonzero: {stats['nonzero']}",
          flush=True)
