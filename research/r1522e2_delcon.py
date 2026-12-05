# -*- coding: utf-8 -*-
"""R1522-E2: 非零 S 的删除-收缩拟合（聚焦 S != 0 的实例）。"""
import importlib.util, os, random, json

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location('med1522e2', os.path.join(HERE, 'r1517a_median.py'))
med = importlib.util.module_from_spec(spec)
spec.loader.exec_module(med)


def S_of(n, E, g, a, b):
    tot = 0
    for x in med.enumerate_colorings(n, E):
        tA, cA, tB, cB = med.kind(x, n, E, g, a, b)
        tot += med.eta(tA, tB)
    return tot


def norm(E):
    return [tuple(sorted(e)) for e in E]


def attempt(rng, n, m, want_nonzero=True):
    allp = [(i, j) for i in range(n) for j in range(i + 1, n)]
    rng.shuffle(allp)
    E = allp[:m]
    while len(E) < m:
        u, v = rng.sample(range(n), 2)
        if u > v:
            u, v = v, u
        E.append((u, v))
    E = norm(E)
    g, a, b = rng.sample(range(n), 3)
    S = S_of(n, E, g, a, b)
    if want_nonzero and S == 0:
        return None
    # 选一条边：优先非终端边
    cand = [e for e in set(E) if e[0] not in (g, a, b) and e[1] not in (g, a, b)]
    if not cand:
        cand = list(set(E))
    rng.shuffle(cand)
    for e in cand[:4]:
        E_m = list(E)
        E_m.remove(e)
        S_m = S_of(n, norm(E_m), g, a, b)
        # 收缩
        mp = {}
        nxt = 0
        for v in range(n):
            if v == e[1]:
                continue
            mp[v] = nxt
            nxt += 1
        mp[e[1]] = mp[e[0]]
        E_d = []
        bad = False
        for f in E:
            if f == e:
                continue
            u2, v2 = mp[f[0]], mp[f[1]]
            if u2 == v2:
                bad = True
                break
            E_d.append((u2, v2))
        if bad:
            continue
        S_d = S_of(nxt, norm(E_d), mp[g], mp[a], mp[b])
        return (S, S_m, S_d, n, m, e, (g, a, b))
    return None


def main():
    rng = random.Random(555111)
    rows = []
    tries = 0
    while len(rows) < 40 and tries < 20000:
        tries += 1
        n = rng.choice([6, 7, 8])
        m = rng.choice([n, n + 1, n + 2, 2 * n - 5, 2 * n - 4])
        r = attempt(rng, n, m, True)
        if r is not None:
            rows.append(r)
    hits = {}
    for (S, Sm, Sd, n, m, e, tr) in rows:
        for A in range(-2, 5):
            for B in range(-2, 5):
                if S == A * Sm + B * Sd:
                    hits[(A, B)] = hits.get((A, B), 0) + 1
        print('n=%d m=%d S=%d S-= %d S/= %d e=%s tr=%s' % (n, m, S, Sm, Sd, e, tr))
    print('HITS(all rows, any (A,B) in [-2,4]^2):')
    for k, v in sorted(hits.items(), key=lambda kv: -kv[1])[:12]:
        print(k, v, '/', len(rows))
    # 排除零行
    nz = [r for r in rows if r[0] != 0]
    hits2 = {}
    for (S, Sm, Sd, n, m, e, tr) in nz:
        for A in range(-2, 5):
            for B in range(-2, 5):
                if S == A * Sm + B * Sd:
                    hits2[(A, B)] = hits2.get((A, B), 0) + 1
    print('nonzero rows:', len(nz))
    for k, v in sorted(hits2.items(), key=lambda kv: -kv[1])[:12]:
        print(k, v, '/', len(nz))
    json.dump({'rows': [[r[0], r[1], r[2], r[3], r[4], r[5], r[6]] for r in rows],
               'hits_all': {'%s,%s' % k: v for k, v in hits.items()},
               'hits_nonzero': {'%s,%s' % k: v for k, v in hits2.items()}},
              open(os.path.join(HERE, 'r1522e2_delcon.json'), 'w', encoding='utf-8'),
              ensure_ascii=False, indent=1)
    print('WROTE research/r1522e2_delcon.json')


if __name__ == '__main__':
    main()