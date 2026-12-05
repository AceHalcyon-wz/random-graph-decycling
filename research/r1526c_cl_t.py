# -*- coding: utf-8 -*-
"""R1526-C: (CL) 分类引理在大 t 下的反例搜索。
(CL) 断言：若 CROSS_G(e,f;g)<0 对一切 g 成立，则 G=K4(+孤立点) 且 {e,f} 为其对边。
在 t=1 与 t=100（精确整数）下分别对随机图搜索例外（所有 g 均 CROSS<0）。
"""
import importlib.util, os, json, random, itertools

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location('cl', os.path.join(HERE, 'r1526a_cl_a.py'))
cl = importlib.util.module_from_spec(spec)
spec.loader.exec_module(cl)


def polyval(p, t):
    return sum(c * (t ** i) for i, c in enumerate(p))


def find_cross_cache(n, E):
    """返回 dict[(e,f)][g] = CROSS 多项式（g 可为任意边，只要 e,f 仍在 G-g 中）。"""
    E = cl.norm(E)
    edges = list(dict.fromkeys(E))  # 去重（简单图）
    cache = {}
    for e in edges:
        for f in edges:
            if e >= f:
                continue
            key = (e, f)
            if key not in cache:
                cache[key] = {}
            for g in edges:
                if g in (e, f):
                    continue
                c = cl.CROSSpoly(n, E, e, f, g)
                if c is None or c == 'FAIL':
                    continue
                cache[key][g] = c
    return cache


def rand_graph(n, p, rng):
    E = []
    for i in range(n):
        for j in range(i + 1, n):
            if rng.random() < p:
                E.append((i, j))
    return E


def is_k4_opposite(n, E, e, f):
    """检查 G（去孤立点）是否 K4 / K4 去边，且 e,f 为对边。"""
    vs = set()
    for (u, v) in E:
        vs.add(u)
        vs.add(v)
    return (len(vs) == 4 and len(E) == 6 and not (set(e) & set(f)))


def main():
    rng = random.Random(2718)
    found = {'t1': [], 't100': []}
    tested = 0
    for n in (5, 6, 7):
        seen = set()
        for trial in range(150):
            p = rng.choice([0.5, 0.7, 0.85])
            E = rand_graph(n, p, rng)
            key = tuple(sorted(cl.norm(E)))
            if key in seen or len(E) < 3 or len(E) > 12:
                continue
            seen.add(key)
            cache = find_cross_cache(n, E)
            for (e, f), d in cache.items():
                if len(d) == 0:
                    continue
                tested += 1
                for t, tag in ((1, 't1'), (100, 't100')):
                    if all(polyval(c, t) < 0 for c in d.values()):
                        if not is_k4_opposite(n, E, e, f):
                            found[tag].append({'n': n, 'E': E, 'e': list(e),
                                               'f': list(f),
                                               'ng': len(d)})
    print('tested pairs', tested)
    for tag in ('t1', 't100'):
        print(tag, 'non-K4 exceptions:', len(found[tag]))
        for x in found[tag][:8]:
            print('  ', x)
    json.dump({'tested': tested, 'found': found},
              open(os.path.join(HERE, 'r1526c_cl_t.json'), 'w', encoding='utf-8'),
              ensure_ascii=False, indent=1)
    print('WROTE research/r1526c_cl_t.json')


if __name__ == '__main__':
    main()