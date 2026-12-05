# -*- coding: utf-8 -*-
"""R1522-E: 删除-收缩（非终端边）实验。
对随机多重图 U 与非终端边 e=(x,y)（x,y 都不是终端）：
  S(U), S(U-e), S(U/e) 精确计算，检验候选递归
  (i)   S(U) = S(U-e) + S(U/e)
  (ii)  S(U) = 2S(U-e) + S(U/e)
  (iii) S(U) = S(U-e) + 2S(U/e)
  (iv)  S(U) = 2S(U-e)
并输出 (S, S-, S/) 三元组以便拟合。
"""
import importlib.util, os, random, json, itertools

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location('med1522e', os.path.join(HERE, 'r1517a_median.py'))
med = importlib.util.module_from_spec(spec)
spec.loader.exec_module(med)


def S_of(n, E, g, a, b):
    tot = 0
    for x in med.enumerate_colorings(n, E):
        tA, cA, tB, cB = med.kind(x, n, E, g, a, b)
        tot += med.eta(tA, tB)
    return tot


def contract(n, E, e, keep):
    """收缩边 e=(x,y)（保留 keep 标签），返回 (n2, E2)。"""
    x, y = e
    mp = {}
    nxt = 0
    for v in range(n):
        if v == y:
            continue
        mp[v] = nxt
        nxt += 1
    E2 = []
    for f in E:
        if f == e:
            continue
        u, v = f
        u2 = mp[u]
        v2 = mp[v]
        if u2 != v2:
            E2.append((u2, v2))
        # 自环丢弃（收缩后自环不影响森林性，但双森林染色中自环非法；
        # 由于 A,B 都必须是森林，自环在任何类中都非法 -> 该染色不存在，
        # 所以收缩图里不能丢自环而保持计数——这里返回 None 标记不可用）
    # 检查是否产生自环（平行边可保留）
    return nxt, E2


def norm_edges(E):
    return [tuple(sorted(e)) for e in E]


def try_instance(rng, n, m):
    allp = [(i, j) for i in range(n) for j in range(i + 1, n)]
    rng.shuffle(allp)
    E = allp[:m]
    while len(E) < m:
        u, v = rng.sample(range(n), 2)
        if u > v:
            u, v = v, u
        E.append((u, v))
    E = norm_edges(E)
    terminals = rng.sample(range(n), 3)
    g, a, b = terminals
    # 找到一条两端都非终端且不属于终端边的边
    cand = []
    for e in set(E):
        x, y = e
        if x not in terminals and y not in terminals:
            cand.append(e)
    if not cand:
        return None
    e = rng.choice(cand)
    S_all = S_of(n, E, g, a, b)

    # 删边
    E_m = list(E)
    E_m.remove(e)
    n_m, E_m = n, norm_edges(E_m)
    S_m = S_of(n_m, E_m, g, a, b)

    # 收缩：合并 y 到 x
    mp = {}
    nxt = 0
    for v in range(n):
        if v == e[1]:
            continue
        mp[v] = nxt
        nxt += 1
    mp[e[1]] = mp[e[0]]
    E_d = []
    loop = False
    for f in E:
        if f == e:
            continue
        u, v = f
        u2, v2 = mp[u], mp[v]
        if u2 == v2:
            loop = True
            break
        E_d.append((u2, v2))
    if loop:
        return None
    E_d = norm_edges(E_d)
    g2, a2, b2 = mp[g], mp[a], mp[b]
    S_d = S_of(nxt, E_d, g2, a2, b2)
    return (S_all, S_m, S_d, n, m, E, e, (g, a, b))


def main():
    rng = random.Random(20261023)
    got = []
    tries = 0
    while len(got) < 60 and tries < 3000:
        tries += 1
        n = rng.choice([6, 7, 8])
        m = rng.choice([n, n + 1, 2 * n - 5, 2 * n - 4, 2 * n - 3])
        r = try_instance(rng, n, m)
        if r is None:
            continue
        got.append(r)
    cnt = {'i': 0, 'ii': 0, 'iii': 0, 'iv': 0}
    tot = 0
    for (S, Sm, Sd, n, m, E, e, tr) in got:
        tot += 1
        if S == Sm + Sd:
            cnt['i'] += 1
        if S == 2 * Sm + Sd:
            cnt['ii'] += 1
        if S == Sm + 2 * Sd:
            cnt['iii'] += 1
        if S == 2 * Sm:
            cnt['iv'] += 1
        print('n=%d m=%d S=%d S-= %d S/= %d  e=%s tr=%s' % (n, m, S, Sm, Sd, e, tr))
    print('HITS', cnt, 'of', tot)
    json.dump({'hits': cnt, 'total': tot,
               'rows': [[r[0], r[1], r[2], r[3], r[4], r[6], r[7]] for r in got]},
              open(os.path.join(HERE, 'r1522e_delcon.json'), 'w', encoding='utf-8'),
              ensure_ascii=False, indent=1)
    print('WROTE research/r1522e_delcon.json')


if __name__ == '__main__':
    main()