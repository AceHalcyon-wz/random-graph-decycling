# -*- coding: utf-8 -*-
"""R1527-A: (CL′) 削弱版族命题的多 t 检验。
对随机图（含多重边）枚举 (e,f)，检查 t ∈ {10,100,1000} 下「全部 g 的 CROSS<0」的
异常对是否都满足有限族结构：
  (F1) {u,v,a,b} 是顶点覆盖（每条边与四个端点之一相交）
  (F2) 四端点导出子图 = K4（6 条边）
  (F3) 其余外部点各度>=2 且只连四端点，外部点之间无边
输出各 t 的异常对数、族内率、违例明细。
"""
import importlib.util, os, json, random, collections

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location('v1527', os.path.join(HERE, 'r1526d_cl_verify.py'))
v = importlib.util.module_from_spec(spec)
spec.loader.exec_module(v)

TS = (10, 100, 1000)


def family_check(n, E, e, f):
    S = set(e) | set(f)
    E = [tuple(sorted(x)) for x in E]
    cover = all((set(x) & S) for x in E)
    core = [x for x in E if set(x) <= S]
    allv = set()
    for x in E:
        allv |= set(x)
    outside = allv - S
    att_ok = True
    for w in outside:
        nb = [x for x in E if w in x]
        if len(nb) < 2 or any(not (set(x) & S) for x in nb):
            att_ok = False
    no_outer = all(not set(x) <= outside for x in E)
    return {'cover': cover, 'core6': len(core) == 6, 'att': att_ok, 'no_outer': no_outer,
            'family': cover and len(core) == 6 and att_ok and no_outer,
            'n_vertices': len(allv)}


def rand_graph(n, m, rng):
    allp = [(i, j) for i in range(n) for j in range(i + 1, n)]
    rng.shuffle(allp)
    E = allp[:m] if m <= len(allp) else allp
    while len(E) < m:
        u, v = rng.sample(range(n), 2)
        if u > v:
            u, v = v, u
        E.append((u, v))
    return [tuple(sorted(x)) for x in E]


def main():
    rng = random.Random(555777)
    stats = {t: {'pairs': 0, 'exc': 0, 'family': 0, 'viol': []} for t in TS}
    seen = set()
    for n in (5, 6, 7):
        for trial in range(60):
            for m in (n, n + 2, 2 * n - 2, 2 * n):
                if not (n <= m <= min(12, n * (n - 1) // 2 + 2)):
                    continue
                E = rand_graph(n, m, rng)
                key = (n, tuple(E))
                if key in seen:
                    continue
                seen.add(key)
                edges = list(dict.fromkeys(E))
                if len(edges) > 12:
                    continue
                for i in range(len(edges)):
                    for j in range(i + 1, len(edges)):
                        e, f = edges[i], edges[j]
                        gs = [g for g in edges if g not in (e, f)]
                        if not gs:
                            continue
                        try:
                            C = {g: v.cross_poly(n, E, e, f, g) for g in gs}
                        except Exception:
                            continue
                        for t in TS:
                            stats[t]['pairs'] += 1
                            if all(v.pval(C[g], t) < 0 for g in gs):
                                stats[t]['exc'] += 1
                                fc = family_check(n, E, e, f)
                                if fc['family']:
                                    stats[t]['family'] += 1
                                else:
                                    if len(stats[t]['viol']) < 6:
                                        stats[t]['viol'].append({'n': n, 'E': E,
                                                                 'e': e, 'f': f, **fc})
    out = {}
    for t in TS:
        s = stats[t]
        print('t=%d pairs=%d exceptions=%d family=%d violations=%d'
              % (t, s['pairs'], s['exc'], s['family'], len(s['viol'])))
        for x in s['viol'][:4]:
            print('   VIOL', x)
        out[str(t)] = {'pairs': s['pairs'], 'exceptions': s['exc'],
                       'family': s['family'], 'viol': s['viol']}
    json.dump(out, open(os.path.join(HERE, 'r1527a_cl_family.json'), 'w', encoding='utf-8'),
              ensure_ascii=False, indent=1)
    print('WROTE research/r1527a_cl_family.json')


if __name__ == '__main__':
    main()