# -*- coding: utf-8 -*-
"""R2158: A/B-coordinate Hall test for T_c >= 0.

Per bucket mu:
  B3 = {(F,G): cl(F)=1, cl(G)=5}          (the only pairs not matched by identity/transpose)
  A  = {(F,G): u !~_F v and v !~_G w}
  A2 = transpose({cl(F)=1, cl(G)=vw})     (free images, subset of A)
  B1 = {cl(F)=1, cl(G) in {1,uv,uw}}      (identity images, subset of A)
  leftover = A \\ (A2 u B1)
Identity (checked): per bucket  Delta-coef = |leftover| - |B3|.
Hall test: B3 -> leftover by legal single transfers A <= G\\F with |A| <= width,
F u A forest, G \\ A forest (target pair must lie in leftover).
"""
import sys
from itertools import combinations
sys.path.insert(0, '.')


def acyclic(n, E, msk):
    par = list(range(n))

    def f(x):
        while par[x] != x:
            par[x] = par[par[x]]
            x = par[x]
        return x
    for i in range(len(E)):
        if msk >> i & 1:
            a, b = E[i]
            ra, rb = f(a), f(b)
            if ra == rb:
                return False
            par[ra] = rb
    return True


def comp(n, E, msk):
    par = list(range(n))

    def f(x):
        while par[x] != x:
            par[x] = par[par[x]]
            x = par[x]
        return x
    for i in range(len(E)):
        if msk >> i & 1:
            a, b = E[i]
            ra, rb = f(a), f(b)
            if ra != rb:
                par[ra] = rb
    return [f(x) for x in range(n)]


def cls(cp, u, v, w):
    x = cp[u] == cp[v]
    y = cp[v] == cp[w]
    z = cp[u] == cp[w]
    if x and y:
        return '5'
    if x:
        return 'uv'
    if y:
        return 'vw'
    if z:
        return 'uw'
    return '1'


def match(adjs, nbad, nslot):
    mt = [-1] * nslot

    def try_k(i, seen):
        for j in adjs[i]:
            if seen[j]:
                continue
            seen[j] = True
            if mt[j] == -1 or try_k(mt[j], seen):
                mt[j] = i
                return True
        return False
    ok = 0
    for i in range(nbad):
        if try_k(i, [False] * nslot):
            ok += 1
    return ok == nbad


def run(name, n, E, u, v, w, widths=(1, 2), lim=3):
    m = len(E)
    N = 1 << m
    Fs = [x for x in range(N) if acyclic(n, E, x)]
    Fs_set = set(Fs)
    cp = {x: comp(n, E, x) for x in Fs}
    c = {x: cls(cp[x], u, v, w) for x in Fs}
    buckets = {}
    for F in Fs:
        for G in Fs:
            mu = (F | G, F & G)
            buckets.setdefault(mu, set()).add((F, G))
    tot_b3 = tot_left = 0
    mism = 0
    fails = {wd: 0 for wd in widths}
    nwith = 0
    fail_ex = []
    for mu, pairs in buckets.items():
        B3 = []
        A = set()
        A2 = set()
        B1 = set()
        for (F, G) in pairs:
            cf, cg = c[F], c[G]
            if cf == '1' and cg == '5':
                B3.append((F, G))
            if cp[F][u] != cp[F][v] and cp[G][v] != cp[G][w]:
                A.add((F, G))
            if cf == '1' and cg == 'vw':
                A2.add((G, F))
            if cf == '1' and cg in ('1', 'uv', 'uw'):
                B1.add((F, G))
        left = A - A2 - B1
        # identity check on |left| - |B3| vs coefficient (computed from A-B)
        coef = len(A) - sum(1 for (F, G) in pairs if c[F] == '1')
        if len(left) - len(B3) != coef:
            mism += 1
        tot_b3 += len(B3)
        tot_left += len(left)
        if not B3:
            continue
        nwith += 1
        slots = sorted(left)
        slot_id = {s: i for i, s in enumerate(slots)}
        for wd in widths:
            adjs = []
            for (F, G) in B3:
                nb = []
                diff = G & ~F
                bits = [i for i in range(m) if diff >> i & 1]
                for r in range(1, min(wd, len(bits)) + 1):
                    for comb in combinations(bits, r):
                        Amsk = 0
                        for i in comb:
                            Amsk |= 1 << i
                        Fp = F | Amsk
                        Gp = G & ~Amsk
                        if Fp not in Fs_set or Gp not in Fs_set:
                            continue
                        if (Fp, Gp) in slot_id:
                            nb.append(slot_id[(Fp, Gp)])
                adjs.append(sorted(set(nb)))
            ok = match(adjs, len(B3), len(slots))
            if not ok:
                fails[wd] += 1
                if len(fail_ex) < lim and wd == widths[-1]:
                    fail_ex.append((mu, len(B3), len(left)))
    print(f'{name}: buckets={len(buckets)} with-B3={nwith} |B3|={tot_b3} '
          f'|leftover|={tot_left} identity-mismatch={mism} '
          + ' '.join(f'Hall(w={wd}) fails={fails[wd]}' for wd in widths))
    for ex in fail_ex:
        print('   FAIL bucket', ex[0], 'B3=', ex[1], 'left=', ex[2])


if __name__ == '__main__':
    graphs = {
        'C5': (5, [(i, (i + 1) % 5) for i in range(5)], (0, 1, 2)),
        'C6': (6, [(i, (i + 1) % 6) for i in range(6)], (0, 1, 2)),
        'C7': (7, [(i, (i + 1) % 7) for i in range(7)], (0, 1, 2)),
        'W4': (5, [(0, 1), (1, 2), (2, 3), (3, 0), (0, 4), (1, 4), (2, 4), (3, 4)], (0, 1, 2)),
        'K33': (6, [(a, 3 + b) for a in range(3) for b in range(3)], (0, 1, 3)),
        'prism': (6, [(0, 1), (1, 2), (2, 0), (3, 4), (4, 5), (5, 3), (0, 3), (1, 4), (2, 5)], (0, 1, 3)),
    }
    for nm, (n, E, tr) in graphs.items():
        run(nm, n, E, *tr)
