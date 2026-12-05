# -*- coding: utf-8 -*-
"""R1521-A: m=2n-4 时 (S,I) 染色的前向翻转结构（纸面可证 + 数值核验）。

理论（见推导）：
  m=2n-4 且 (cA,cB)=(3,1) 的 (S,I) 染色：B 为生成树，A 的三个分量恰含 g/a/b。
  B 跨 A 分量的边数 = 2（收缩三块后商图连通且有 n-1-((n-3))=2 条边 => 一条 3-点路径）。
  两块前向翻转（把跨界 B 边移入 A）合法。其目标类型只由"哪一块是路径中点"决定：
    中点含 a => 目标 (P,T1)（eta=-1）；中点含 b => 目标 (P,T2)（eta=-1）；
    中点含 g => 两条目标均为 (T1,P) / (T2,T1) 型（eta=0）=> 无负类邻居。
断言：
  A1: 每个 (S,I) 的 fwd 度恰为 2。
  A2: fwd 目标类型 = 上表（按中点终端）。
  A3: 中点=g 的 (S,I) 无负类邻居；中点=a/b 的恰有 1 个负类邻居。
  A4: 负类染色 (T1,T2)/(P,T1)/(P,T2)/(P,P) 的反向 (A->B) flips 给出 (S,I) 的个数分布。
"""
import importlib.util, os, random, json, itertools

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location('med1521', os.path.join(HERE, 'r1517a_median.py'))
med = importlib.util.module_from_spec(spec)
spec.loader.exec_module(med)

TERMS = ('g', 'a', 'b')


def parts_of(n, E, mask, side):
    """side=1: A 分量 (bit 1)；side=0: B 分量 (bit 0)。返回 list[frozenset] 与 par 表。"""
    ds = med.DSU(n)
    for i, (u, v) in enumerate(E):
        bit = (mask >> i) & 1
        if bit == side:
            ds.union(u, v)
    groups = {}
    for v in range(n):
        groups.setdefault(ds.find(v), []).append(v)
    comps = [frozenset(c) for c in groups.values()]
    par = {}
    for ci, c in enumerate(comps):
        for v in c:
            par[v] = ci
    return comps, par


def analyze_instance(n, E, g, a, b, rng, max_col=200000):
    cols = med.enumerate_colorings(n, E)
    if len(cols) > max_col:
        return None
    info = []
    for mask in cols:
        tA, cA, tB, cB = med.kind(mask, n, E, g, a, b)
        info.append([mask, tA, cA, tB, cB, med.eta(tA, tB)])
    SI = [x for x in info if x[1] == 'S' and x[3] == 'I']
    NEG = [x for x in info if x[5] < 0]
    res = {'n': n, 'm': len(E), 'nSI': len(SI), 'nneg': len(NEG),
           'type_hist': {}, 'A1_bad': 0, 'A2_bad': 0, 'A3_bad': 0, 'A4': {},
           'middle_hist': {}, 'fwd_target_hist': {}, 'neg_pred_hist': {},
           'SI_layer_hist': {}, 'neg_layer_hist': {}}
    for x in info:
        key = '%s|%s|%d,%d' % (x[1], x[3], x[2], x[4])
        res['type_hist'][key] = res['type_hist'].get(key, 0) + 1
    for x in SI:
        res['SI_layer_hist']['%d,%d' % (x[2], x[4])] = \
            res['SI_layer_hist'].get('%d,%d' % (x[2], x[4]), 0) + 1
    for x in NEG:
        res['neg_layer_hist']['%d,%d' % (x[2], x[4])] = \
            res['neg_layer_hist'].get('%d,%d' % (x[2], x[4]), 0) + 1

    negmasks = set(x[0] for x in NEG)
    inv_par = {}   # negative mask -> list of predecessor (S,I) masks
    fwd_data = {}
    for x in SI:
        mask = x[0]
        ac, apar = parts_of(n, E, mask, 1)
        bc, bpar = parts_of(n, E, mask, 0)
        assert len(ac) == 3 and len(bc) == 1, (len(ac), len(bc))
        cross = [i for i, (u, v) in enumerate(E)
                 if not ((mask >> i) & 1) and apar[u] != apar[v]]
        # 物理自环：u==v 的边若在 B 中不可能是森林，enumerate 已排除；此处安全
        if len(cross) != 2:
            res['A1_bad'] += 1
            continue
        # 中点块：在两个 crossover 边中度数为 2 的 A 块
        degc = {}
        for i in cross:
            u, v = E[i]
            degc[apar[u]] = degc.get(apar[u], 0) + 1
            degc[apar[v]] = degc.get(apar[v], 0) + 1
        mids = [c for c, d in degc.items() if d == 2]
        if len(mids) != 1:
            res['A1_bad'] += 1
            continue
        midpart = ac[mids[0]]
        mterm = [t for t, tv in (('g', g), ('a', a), ('b', b)) if tv in midpart]
        mterm = mterm[0] if mterm else '?'
        res['middle_hist'][mterm] = res['middle_hist'].get(mterm, 0) + 1
        targ = []
        for i in cross:
            m2 = mask | (1 << i)
            t2A, c2A, t2B, c2B = med.kind(m2, n, E, g, a, b)
            targ.append((t2A, t2B, med.eta(t2A, t2B)))
        res['fwd_target_hist'][','.join('%s|%s' % (t[0], t[1]) for t in targ)] = \
            res['fwd_target_hist'].get(','.join('%s|%s' % (t[0], t[1]) for t in targ), 0) + 1
        # A2/A3 判据
        negt = [t for t in targ if t[2] < 0]
        if mterm == 'g':
            ok = len(negt) == 0
        elif mterm in ('a', 'b'):
            expect = (('P', 'T1') if mterm == 'a' else ('P', 'T2'))
            ok = len(negt) == 1 and (negt[0][0], negt[0][1]) == expect
        else:
            ok = False
        if not ok:
            res['A2_bad'] += 1
        fwd_data[mask] = [i for i in cross]
        # 记录负类目标的反向前驱
        for i, t in zip(cross, targ):
            if t[2] < 0:
                inv_par.setdefault(mask | (1 << i), []).append(mask)

    # A4：每个负类染色的 SI 前驱个数
    preds = []
    for x in NEG:
        mask = x[0]
        # 反向：把 A 边移入 B，若 A-e 分离终端（tA'=S）且 tB'=I 则前驱是 SI
        cnt = 0
        for i, (u, v) in enumerate(E):
            if not ((mask >> i) & 1):
                continue
            m2 = mask & ~(1 << i)
            if m2 not in set(x0[0] for x0 in SI):
                continue
            cnt += 1
        preds.append(cnt)
    hist = {}
    for c in preds:
        hist[str(c)] = hist.get(str(c), 0) + 1
    res['A4'] = hist
    res['A4_mean'] = (sum(preds) / len(preds)) if preds else None
    # 交叉校验：A4 总数 = #(middle != g)
    res['sum_pred'] = sum(preds)
    res['nSI_mid_non_g'] = res['nSI'] - res['middle_hist'].get('g', 0)
    return res


def rand_multigraph(n, m, rng, forbid_loops=True):
    """简单图优先，边数 m 允许平行边（简单图不足时）。"""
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
    rng = random.Random(20261023)
    out = []
    tried = 0
    for n in (8, 9, 10):
        m = 2 * n - 4
        for t in range(14):
            E = rand_multigraph(n, m, rng)
            g, a, b = rng.sample(range(n), 3)
            tried += 1
            r = analyze_instance(n, E, g, a, b, rng)
            if r is None:
                continue
            r['E'] = E
            r['terms'] = [g, a, b]
            out.append(r)
            print('n=%d m=%d SI=%d neg=%d A1bad=%d A2bad=%d mid=%s fwd=%d sum_pred=%d nSImid!=g=%d'
                  % (n, m, r['nSI'], r['nneg'], r['A1_bad'], r['A2_bad'],
                     r['middle_hist'], len(r['fwd_target_hist']), r['sum_pred'], r['nSI_mid_non_g']))
    agg = {'instances': len(out), 'tried': tried,
           'A1_bad': sum(r['A1_bad'] for r in out),
           'A2_bad': sum(r['A2_bad'] for r in out),
           'nSI': sum(r['nSI'] for r in out), 'nneg': sum(r['nneg'] for r in out),
           'middle_hist': {}, 'fwd_target_hist': {}, 'A4': {},
           'cross_check_ok': 0, 'cross_check_bad': 0, 'delta_zero': 0, 'delta_nonzero': 0}
    for r in out:
        for k, v in r['middle_hist'].items():
            agg['middle_hist'][k] = agg['middle_hist'].get(k, 0) + v
        for k, v in r['fwd_target_hist'].items():
            agg['fwd_target_hist'][k] = agg['fwd_target_hist'].get(k, 0) + v
        for k, v in r['A4'].items():
            agg['A4'][k] = agg['A4'].get(k, 0) + v
        if r['sum_pred'] == r['nSI_mid_non_g']:
            agg['cross_check_ok'] += 1
        else:
            agg['cross_check_bad'] += 1
        if r['nSI'] - r['nneg'] == 0:
            agg['delta_zero'] += 1
        else:
            agg['delta_nonzero'] += 1
    print(json.dumps(agg, ensure_ascii=False, indent=1))
    with open(os.path.join(HERE, 'r1521a_middle.json'), 'w', encoding='utf-8') as f:
        json.dump({'agg': agg, 'instances': out}, f, ensure_ascii=False, indent=1)
    print('WROTE research/r1521a_middle.json')


if __name__ == '__main__':
    main()