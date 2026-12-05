"""R2038: test the symmetric strengthening  Z_uv * Z_vw  >=  Z_5 * Z_1  (LC2).
If true it implies the T-form target (since Z_uw (Z - Z_5) >= 0), and it is u<->w symmetric.
Also report the T-form (should be >= 0) as sanity, and the failed LC (Z_uw^2 >= Z_5 Z_1).
"""
import sys, random, itertools
from collections import defaultdict
sys.path.insert(0, '.')
from mtp_2012 import pmul_dict, psub_dict, forests_masks
from conn_2035 import conn_sums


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
    out['Z'] = Z
    return out


def dlt(f, key1, key2, key3, key4):
    a = pmul_dict(f[key1], f[key2])
    b = pmul_dict(f[key3], f[key4])
    out = {}
    for k in set(a) | set(b):
        v = a.get(k, 0) - b.get(k, 0)
        if v:
            out[k] = v
    return out


if __name__ == '__main__':
    rng = random.Random(9091)
    cases = 0
    lc2 = 0
    tform = 0
    lc = 0
    mins = []
    for trial in range(22):
        n = rng.randint(4, 7)
        allE = [(a, b) for a in range(n) for b in range(a + 1, n)]
        rng.shuffle(allE)
        m = rng.randint(3, 8)
        E = allE[:m]
        ES = set(tuple(sorted(e)) for e in E)
        cand = [(u, v, w) for (u, v, w) in itertools.permutations(range(n), 3)
                if tuple(sorted((u, v))) not in ES and tuple(sorted((v, w))) not in ES]
        if not cand:
            continue
        rng.shuffle(cand)
        for (u, v, w) in cand[:2]:
            f = five(n, E, u, v, w)
            D2 = dlt(f, 'uv', 'vw', '5', '1')
            ok2 = all(x >= 0 for x in D2.values())
            DT = dlt(f, 'uv', 'vw', '5', '1')  # same object
            # T-form: uv*vw + uw*d - 5*1
            T1 = pmul_dict(f['uv'], f['vw'])
            T2 = pmul_dict(f['uw'], f['d'])
            T3 = pmul_dict(f['5'], f['1'])
            T = {}
            for k in set(T1) | set(T2) | set(T3):
                v = T1.get(k, 0) + T2.get(k, 0) - T3.get(k, 0)
                if v:
                    T[k] = v
            okT = all(x >= 0 for x in T.values())
            Le = dlt(f, 'uw', 'uw', '5', '1')
            okL = all(x >= 0 for x in Le.values())
            cases += 1
            lc2 += ok2
            tform += okT
            lc += okL
            mins.append(min(D2.values()) if D2 else 0)
            print('n=%d m=%d tp=(%d,%d,%d) LC2=%s(min %d) T=%s LC=%s' %
                  (n, m, u, v, w, ok2, min(D2.values()) if D2 else 0, okT, okL), flush=True)
    print('TOTALS cases=%d  LC2 %d  Tform %d  LC %d  min-of-LC2-mins=%d' %
          (cases, lc2, tform, lc, min(mins)), flush=True)
