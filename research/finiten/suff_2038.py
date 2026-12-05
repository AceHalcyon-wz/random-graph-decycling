"""R2038b: sufficient conditions for the T-form.
T = Zuv*Zvw + Zuw*(Z-Z5) - Z5*Z1.
Since Z-Z5 >= Z1+Zuv+Zuw+Zvw, T >= [Zuv*Zvw + Zuw^2 + Zuw*(Z1+Zuv+Zvw)] - Z5*Z1
  >= (Zuv+Zuw)*(Zvw+Zuw) - Z5*Z1      (S2)
and also T >= Zuv*Zvw + Zuw^2 - Z5*Z1   (S1, weaker than S2? S2 = S1 + Zuw*(Zuv+Zvw) >= S1).
Test S1 and S2.
"""
import sys, random, itertools
from collections import defaultdict
sys.path.insert(0, '.')
from mtp_2012 import pmul_dict, psub_dict, forests_masks


def five(n, E, u, v, w):
    nv = len(E)
    Zp = defaultdict(int)
    cls = {t: defaultdict(int) for t in ['1', 'uv', 'uw', 'vw', '5']}
    m = nv
    for mask in forests_masks(n, E):
        key = [0] * nv
        for i in range(m):
            if (mask >> i) & 1:
                key[i] += 1
        k = tuple(key)
        par = list(range(n))
        def find(x):
            while par[x] != x:
                par[x] = par[par[x]]
                x = par[x]
            return x
        for i in range(m):
            if (mask >> i) & 1:
                a, b = E[i]
                ra, rb = find(a), find(b)
                if ra != rb:
                    par[ra] = rb
        su = {cc: find(cc) for cc in (u, v, w)}
        same = (su[u] == su[v], su[u] == su[w], su[v] == su[w])
        tag = ('5' if same == (True, True, True) else
               'uv' if same == (True, False, False) else
               'uw' if same == (False, True, False) else
               'vw' if same == (False, False, True) else '1')
        Zp[k] += 1
        cls[tag][k] += 1
    Z = dict(Zp)
    out = {t: dict(cls[t]) for t in ['1', 'uv', 'uw', 'vw', '5']}
    out['d'] = psub_dict(Z, dict(cls['5']))
    return out


def nonneg(P):
    return all(x >= 0 for x in P.values()), (min(P.values()) if P else 0)


def sub(A, B):
    o = {}
    for k in set(A) | set(B):
        x = A.get(k, 0) - B.get(k, 0)
        if x:
            o[k] = x
    return o


def add(*As):
    o = {}
    for A in As:
        for k, x in A.items():
            o[k] = o.get(k, 0) + x
    return {k: x for k, x in o.items() if x}


if __name__ == '__main__':
    rng = random.Random(2468)
    cases = s1ok = s2ok = tok = 0
    m1 = m2 = 10 ** 9
    for trial in range(20):
        n = rng.randint(4, 7)
        allE = [(a, b) for a in range(n) for b in range(a + 1, n)]
        rng.shuffle(allE)
        mm = rng.randint(3, 8)
        E = allE[:mm]
        ES = set(tuple(sorted(e)) for e in E)
        cand = [(u, v, w) for (u, v, w) in itertools.permutations(range(n), 3)
                if tuple(sorted((u, v))) not in ES and tuple(sorted((v, w))) not in ES]
        if not cand:
            continue
        rng.shuffle(cand)
        for (a, b, c) in cand[:2]:
            f = five(n, E, a, b, c)
            S1 = sub(add(pmul_dict(f['uv'], f['vw']), pmul_dict(f['uw'], f['uw'])),
                     pmul_dict(f['5'], f['1']))
            S2 = sub(pmul_dict(add(f['uv'], f['uw']), add(f['vw'], f['uw'])),
                     pmul_dict(f['5'], f['1']))
            T = sub(add(pmul_dict(f['uv'], f['vw']), pmul_dict(f['uw'], f['d'])),
                    pmul_dict(f['5'], f['1']))
            o1, v1 = nonneg(S1)
            o2, v2 = nonneg(S2)
            oT, vT = nonneg(T)
            cases += 1
            s1ok += o1
            s2ok += o2
            tok += oT
            m1 = min(m1, v1)
            m2 = min(m2, v2)
            print('n=%d m=%d tp=(%d,%d,%d) S1=%s(%d) S2=%s(%d) T=%s' %
                  (n, mm, a, b, c, o1, v1, o2, v2, oT), flush=True)
    print('TOTALS cases=%d  S1 %d (min %d)  S2 %d (min %d)  T %d' %
          (cases, s1ok, m1, s2ok, m2, tok), flush=True)
