# -*- coding: utf-8 -*-
"""R1522 独立复核：单边翻转分量的「类型多重集 tau-对称」是否逐分量成立。
不 import r1520a（独立重算），并与全图全局对称性对照。
"""
import importlib.util, os, random, json, collections

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location('med1522', os.path.join(HERE, 'r1517a_median.py'))
med = importlib.util.module_from_spec(spec)
spec.loader.exec_module(med)

TYPES = ('S', 'T1', 'T2', 'P', 'I')


def comps(n, E, masks):
    """mask 集合的单边翻转邻接（B->A 与 A->B 都是「移一条边」）。返回分量列表。"""
    m = len(E)
    maskset = set(masks)
    adj = {x: [] for x in masks}
    for x in masks:
        for i in range(m):
            y = x ^ (1 << i)      # 移边 i 到另一色类
            if y in maskset:
                adj[x].append(y)
    seen = set()
    out = []
    for s in masks:
        if s in seen:
            continue
        stack = [s]
        seen.add(s)
        comp = []
        while stack:
            u = stack.pop()
            comp.append(u)
            for w in adj[u]:
                if w not in seen:
                    seen.add(w)
                    stack.append(w)
        out.append(comp)
    return out, adj


def tau(x, m):
    return ((1 << m) - 1) ^ x


def run(n, E, g, a, b):
    masks = med.enumerate_colorings(n, E)
    cs, adj = comps(n, E, masks)
    info = {}
    for x in masks:
        tA, cA, tB, cB = med.kind(x, n, E, g, a, b)
        info[x] = (tA, tB)
    sym = asym = 0
    tau_closed = tau_open = 0
    tau_stay = tau_out = 0
    bad_examples = []
    comp_of_mask = {}
    for ci, comp in enumerate(cs):
        for x in comp:
            comp_of_mask[x] = ci
    glob = collections.Counter(info.values())
    for comp in cs:
        c = collections.Counter(info[x] for x in comp)
        ok = all(c[(t, s)] == c[(s, t)] for t in TYPES for s in TYPES)
        if ok:
            sym += 1
        else:
            asym += 1
            if len(bad_examples) < 3:
                bad_examples.append({'size': len(comp), 'types': dict(
                    ('%s|%s' % k, v) for k, v in c.items()),
                    'asym_pairs': {('%s|%s' % k): (c[k], c[(k[1], k[0])])
                                   for k in c if c[k] != c[(k[1], k[0])]}})
        cl = all(comp_of_mask[tau(x, len(E))] == comp_of_mask[x] for x in comp)
        if cl:
            tau_closed += 1
        else:
            tau_open += 1
        for x in comp:
            if comp_of_mask[tau(x, len(E))] == comp_of_mask[x]:
                tau_stay += 1
            else:
                tau_out += 1
    glob_ok = all(glob[(t, s)] == glob[(s, t)] for t in TYPES for s in TYPES)
    return {'n': n, 'm': len(E), 'ncolor': len(masks), 'ncomp': len(cs),
            'comp_sym': sym, 'comp_asym': asym, 'global_sym': glob_ok,
            'tau_closed': tau_closed, 'tau_open': tau_open,
            'tau_stay': tau_stay, 'tau_out': tau_out, 'bad': bad_examples}


def rand_multigraph(n, m, rng):
    allp = [(i, j) for i in range(n) for j in range(i + 1, n)]
    rng.shuffle(allp)
    E = allp[:m]
    while len(E) < m:
        u, v = rng.sample(range(n), 2)
        if u > v:
            u, v = v, u
        E.append((u, v))
    return E


def main():
    rng = random.Random(777)
    res = []
    tot = collections.Counter()
    for n in (7, 8, 9):
        for m in (2 * n - 4, 2 * n - 5):
            for t in range(6):
                E = rand_multigraph(n, m, rng)
                g, a, b = rng.sample(range(n), 3)
                r = run(n, E, g, a, b)
                res.append(r)
                for k in ('comp_sym', 'comp_asym', 'tau_closed', 'tau_open',
                          'tau_stay', 'tau_out'):
                    tot[k] += r[k]
                print('n=%d m=%d ncolor=%d ncomp=%d sym=%d asym=%d glob=%s '
                      'tau_closed=%d open=%d stay=%d out=%d'
                      % (n, m, r['ncolor'], r['ncomp'], r['comp_sym'], r['comp_asym'],
                         r['global_sym'], r['tau_closed'], r['tau_open'],
                         r['tau_stay'], r['tau_out']))
                if r['comp_asym']:
                    print('   BAD:', json.dumps(r['bad'], ensure_ascii=False)[:600])
    print('TOTAL', dict(tot))
    json.dump({'instances': res, 'totals': dict(tot)},
              open(os.path.join(HERE, 'r1522a_symmetry.json'), 'w', encoding='utf-8'),
              ensure_ascii=False, indent=1)
    print('WROTE research/r1522a_symmetry.json')


if __name__ == '__main__':
    main()