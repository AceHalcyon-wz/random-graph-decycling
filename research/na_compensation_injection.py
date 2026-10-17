"""R1195 (corrected) -- greedy (matroid) construction + exhaustive check.

Fix of the R1194 claim "F1 u R is automatically a forest": WRONG.  Forest-ness
needs every SUBPATH of R to have its endpoints in different F1-components;
a not~ b only rules out the full path.  Correct approach: add the edges of R
to F1 one at a time, keeping forest-ness (matroid greedy), and stop before
u and v get joined.

Greedy rule (deterministic):
  R' := empty
  for e in R (ordered from the a-end):
      if F1 u R' u {e} is a forest AND u not~ v in it:  R' := R' u {e}
  output (F1 u R', F2 \ R')

Checks: (1) both outputs are forests, (2) sizes conserved, (3) F1' in notX and
F2' in notY (the range of N's form-2 decomposition), (4) injectivity.
"""
import sys

from na_compensation import cycle_patterns, theta_patterns, threeconn_patterns


def comps(n, es):
    par = list(range(n))

    def f(x):
        r = x
        while par[r] != r:
            r = par[r]
        while par[x] != r:
            par[x], x = r, par[x]
        return r
    for (i, j) in es:
        ri, rj = f(i), f(j)
        if ri != rj:
            par[ri] = rj
    return f


def is_forest(n, es):
    par = list(range(n))

    def f(x):
        r = x
        while par[r] != r:
            r = par[r]
        while par[x] != r:
            par[x], x = r, par[x]
        return r
    for (i, j) in es:
        ri, rj = f(i), f(j)
        if ri == rj:
            return False
        par[ri] = rj
    return True


def path(n, es, s, t):
    adj = {}
    for e in es:
        adj.setdefault(e[0], []).append((e[1], e))
        adj.setdefault(e[1], []).append((e[0], e))
    prev = {s: None}
    st = [s]
    while st:
        x = st.pop()
        for (y, e) in adj.get(x, []):
            if y not in prev:
                prev[y] = (x, e)
                st.append(y)
    if t not in prev:
        return None
    out, cur = [], t
    while prev[cur] is not None:
        x, e = prev[cur]
        out.append(e)
        cur = x
    out.reverse()
    return out


def notX(f, u, v):
    return f(u) != f(v)


def notY(f, a, b):
    return f(a) != f(b)


def inBAD(n, es, u, v, a, b):
    f = comps(n, es)
    if f(u) == f(v) or f(a) == f(b):
        return False
    d1 = f(u) == f(a) and f(v) == f(b)
    d2 = f(u) == f(b) and f(v) == f(a)
    return not d1 and not d2


def phi(n, u, v, a, b, F1, F2):
    R = path(n, F2, a, b)
    if R is None:
        return F1, F2
    Rp = []
    for e in R:
        if e in F1:                    # only edges NOT already in F1 keep the count
            continue
        t1 = F1 | {e} | set(Rp)
        if not is_forest(n, t1):
            continue
        f = comps(n, t1)
        if f(u) == f(v):
            continue
        Rp.append(e)
    return F1 | set(Rp), F2 - set(Rp)


def main():
    pats = [p for p in (cycle_patterns() + threeconn_patterns())
            if p[0].startswith(('C4', 'C3', 'K4', 'W4'))]
    pats += [p for p in theta_patterns() if len(p[2]) <= 6][:20]
    tot = 0
    bad_forest = bad_size = bad_range = noninj = 0
    ex = []
    for (label, n, esym, terms) in pats:
        u, v, a, b = terms
        E = [(e[0], e[1]) for e in esym]
        m = len(E)
        fors = []
        for mask in range(1 << m):
            es = frozenset(E[k] for k in range(m) if (mask >> k) & 1)
            if is_forest(n, list(es)):
                fors.append(es)
        Bs = [F for F in fors if inBAD(n, list(F), u, v, a, b)]
        img = {}
        for F1 in Bs:
            for F2 in fors:
                tot += 1
                A1, A2 = phi(n, u, v, a, b, F1, F2)
                if not is_forest(n, list(A1)) or not is_forest(n, list(A2)):
                    bad_forest += 1
                    if len(ex) < 3:
                        ex.append(('NF', label, sorted(F1), sorted(F2)))
                if len(A1) + len(A2) != len(F1) + len(F2):
                    bad_size += 1
                f1, f2 = comps(n, list(A1)), comps(n, list(A2))
                if not notX(f1, u, v) or not notY(f2, a, b):
                    bad_range += 1
                    if len(ex) < 6:
                        ex.append(('RANGE', label, sorted(F1), sorted(F2),
                                   sorted(A1), sorted(A2)))
                if (A1, A2) in img:
                    noninj += 1
                img[(A1, A2)] = (F1, F2)
        print('%-34s |F|=%-4d |B|=%-4d |D|=%6d |R|=%6d  bad: forest=%d size=%d range=%d inj=%d'
              % (label, len(fors), len(Bs), len(Bs) * len(fors),
                 sum(1 for F in fors if notX(comps(n, list(F)), u, v))
                 * sum(1 for F in fors if notY(comps(n, list(F)), a, b)),
                 bad_forest, bad_size, bad_range, noninj))
    print()
    print('TOTAL pairs=%d  non-forest=%d  size-error=%d  out-of-range=%d  collisions=%d'
          % (tot, bad_forest, bad_size, bad_range, noninj))
    for e in ex:
        print('  ', e)


if __name__ == '__main__':
    main()
