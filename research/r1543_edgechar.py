# -*- coding: utf-8 -*-
"""R1543: 好边的结构刻画（数值数据集 + 候选判据检验 + 坏边结构数据）。

引擎只读引用 research/r1531a_Rrec.py。
约定：终端 TERMS=(0,1,2,3)；可用边 = 至多一个终端端点（收缩后仍 4 个互异终端）；
好边: M = (R(H) - R(H-e) - t^2 R(H/e))/t 系数全非负（先断言 num[0]==0 再取 num[1:]）。

关键恒等式（本文件已数值复核）：
  R = Q(v) 为固定二次型；v(H) = v(H-e) + t v(H/e)（可用边）
  =>  M_R(e) = Psym(x,y),  x=v(H-e), y=v(H/e),
      Psym = sum_{a<=b} C_ab (x_a y_b + x_b y_a).
  R1542-C 负项恰 10 个（(ALL,s),(P,s), s in S5, 各 -1），故
     M_R(e) = POS - sum_{s in S5} [ x_s (y_ALL + y_P) + y_s (x_ALL + x_P) ].
  R1540-A: M_N = M_R + 2 X(H-e) X(H/e)；M_N 系数非负是 N-版本的好边，不必成立。

注意：零多项式有 [] 与 [0] 两种表示，比较必须用 norm()。

stages: probe | build | analyze | all
"""
import os, sys, json, itertools, random, time
HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)
from r1531a_Rrec import (partition_polys, N_X_R, contract, remove,
                         padd, psub, pmul, trim, nonneg)

TERMS = (0, 1, 2, 3)
JSON_PATH = os.path.join(HERE, 'r1543_edgechar.json')


def norm(p):
    """规整零多项式表示：[] -> [0]。"""
    p = trim(list(p))
    return p if p else [0]


def parts4():
    out = []

    def rec(i, cur, mx):
        if i == 4:
            out.append(tuple(cur))
            return
        for b in range(mx + 2):
            cur.append(b)
            rec(i + 1, cur, max(mx, b))
            cur.pop()
    rec(0, [], -1)
    return out


PARTS = parts4()
assert len(PARTS) == 15
ALL = (0, 0, 0, 0)
P0123 = (0, 0, 1, 1)
D1 = (0, 1, 0, 1)   # {0,2}|{1,3}
D2 = (0, 1, 1, 0)   # {0,3}|{1,2}
SET_A = set(p for p in PARTS if p[0] != p[1])
SET_B = set(p for p in PARTS if p[2] != p[3])
S5 = [p for p in PARTS if p in SET_A and p in SET_B and p not in (D1, D2)]
assert len(S5) == 5


def psum(ps):
    out = [0]
    for p in ps:
        out = padd(out, p)
    return trim(out)


def pneg(p):
    return [-c for c in p]


def forest_polys(n, E, terms=TERMS):
    """快速枚举所有森林（递归节点数 = 森林数），返回 划分 -> 系数列表。"""
    m = len(E)
    parent = list(range(n))
    polys = {}

    def find(x):
        while parent[x] != x:
            x = parent[x]
        return x

    def add(k):
        mp = {}
        key = []
        for t in terms:
            r = find(t)
            j = mp.get(r)
            if j is None:
                j = len(mp)
                mp[r] = j
            key.append(j)
        key = tuple(key)
        p = polys.get(key)
        if p is None:
            polys[key] = [0] * k + [1]
        else:
            while len(p) <= k:
                p.append(0)
            p[k] += 1

    def rec(i, k):
        add(k)
        for j in range(i, m):
            a, b = E[j]
            ra, rb = find(a), find(b)
            if ra != rb:
                parent[ra] = rb
                rec(j + 1, k + 1)
                parent[ra] = ra
    rec(0, 0)
    return polys


def polys_nxr(polys):
    v = {p: trim(list(polys.get(p, [0]))) for p in PARTS}
    Z = psum([v[p] for p in PARTS])
    ZnotX = psum([v[p] for p in PARTS if p in SET_A])
    ZnotY = psum([v[p] for p in PARTS if p in SET_B])
    ZBAD = psum([v[p] for p in S5])
    N = trim(psub(pmul(ZnotX, ZnotY), pmul(Z, ZBAD)))
    X = trim(psub(v[D1], v[D2]))
    R = trim(psub(N, pmul(X, X)))
    return v, N, X, R


CACHE = {}


def graph_data(n, E):
    """返回 (v, N, X, R)；按 (n,边集) 缓存。"""
    key = (n, tuple(sorted(tuple(sorted(e)) for e in E)))
    r = CACHE.get(key)
    if r is None:
        polys = forest_polys(n, list(key[1]))
        r = polys_nxr(polys)
        CACHE[key] = r
    return r


def Mmat():
    def chi(x):
        return (1 if x == D1 else 0) - (1 if x == D2 else 0)
    C = {}
    for a in PARTS:
        for b in PARTS:
            if a > b:
                continue
            if a == b:
                c = (1 if (a in SET_A and a in SET_B) else 0) - (1 if a in S5 else 0) - chi(a) ** 2
            else:
                c = ((1 if (a in SET_A and b in SET_B) else 0) +
                     (1 if (b in SET_A and a in SET_B) else 0) -
                     (1 if a in S5 else 0) - (1 if b in S5 else 0) -
                     2 * chi(a) * chi(b))
            C[(a, b)] = c
    return C


CQ = Mmat()   # R = sum_{a<=b} CQ[a,b] v_a v_b
NEG_KEYS = [(a, b) for (a, b), c in CQ.items() if c < 0]
POS_KEYS = [(a, b) for (a, b), c in CQ.items() if c > 0]
assert len(NEG_KEYS) == 10, len(NEG_KEYS)


def Qform(v):
    out = [0]
    for (a, b) in POS_KEYS + NEG_KEYS:
        c = CQ[(a, b)]
        out = padd(out, [c * z for z in pmul(v[a], v[b])])
    return trim(out)


def Psym(x, y):
    """M_R = sum_{a<=b} CQ_ab (x_a y_b + x_b y_a)."""
    out = [0]
    for (a, b) in POS_KEYS + NEG_KEYS:
        c = CQ[(a, b)]
        t = padd(pmul(x[a], y[b]), pmul(x[b], y[a]))
        out = padd(out, [c * z for z in t])
    return trim(out)


def negpart(x, y):
    """M_R 的负部分（取正）：sum_{s in S5}[x_s(y_ALL+y_P) + y_s(x_ALL+x_P)]."""
    yA = padd(y[ALL], y[P0123])
    xA = padd(x[ALL], x[P0123])
    out = [0]
    for s in S5:
        out = padd(out, pmul(x[s], yA))
        out = padd(out, pmul(y[s], xA))
    return trim(out)


def pospart(x, y):
    out = [0]
    for (a, b) in POS_KEYS:
        c = CQ[(a, b)]
        t = padd(pmul(x[a], y[b]), pmul(x[b], y[a]))
        out = padd(out, [c * z for z in t])
    return trim(out)


def term_partition(n, E, terms=TERMS):
    par = list(range(n))

    def find(x):
        while par[x] != x:
            par[x] = par[par[x]]
            x = par[x]
        return x
    for a, b in E:
        ra, rb = find(a), find(b)
        if ra != rb:
            par[ra] = rb
    mp = {}
    out = []
    for t in terms:
        r = find(t)
        if r not in mp:
            mp[r] = len(mp)
        out.append(mp[r])
    return tuple(out)


def ncomp(n, E):
    if n == 0:
        return 0
    par = list(range(n))

    def find(x):
        while par[x] != x:
            par[x] = par[par[x]]
            x = par[x]
        return x
    for a, b in E:
        ra, rb = find(a), find(b)
        if ra != rb:
            par[ra] = rb
    return len({find(i) for i in range(n)})


def degs(n, E):
    d = [0] * n
    for a, b in E:
        d[a] += 1
        d[b] += 1
    return d


def avail_edges(n, E):
    out = []
    for e in E:
        e2 = tuple(sorted(e))
        if sum(1 for u in e2 if u in TERMS) <= 1:
            out.append(e2)
    return sorted(set(out))


def edge_M(n, E, e):
    """返回 (M, x, y, X1, X2) 或 None；x=v(H-e), y=v(H/e)。"""
    e = tuple(sorted(e))
    v, N, X, R = graph_data(n, E)
    ne, Er, _ = remove(n, E, e)
    v1, N1, X1, R1 = graph_data(ne, Er)
    nc, Ec, tc = contract(n, E, e, TERMS)
    if len(set(tc)) != 4:
        return None
    v2, N2, X2, R2 = graph_data(nc, Ec)
    num = trim(psub(psub(R, R1), [0, 0] + list(R2)))
    num = norm(num)
    if num[0] != 0:
        return ('SHIFT_FAIL', num)
    M = norm(num[1:])
    return (M, v1, v2, X1, X2)


def neg_info(M):
    return [[i, c] for i, c in enumerate(norm(M)) if c < 0]


def graph_features(n, E):
    d = degs(n, E)
    nt = [x for x in range(n) if x not in TERMS]
    nt_deg = [d[x] for x in nt]
    T = [tuple(sorted(e)) for e in E if e[0] in TERMS and e[1] in TERMS]
    return {
        'n': n, 'm': len(E),
        'E': [list(e) for e in E],
        'T': [list(e) for e in T],
        'tau': list(term_partition(n, E)),
        'degs': d,
        'min_nt_deg': (min(nt_deg) if nt_deg else 99),
        'max_nt_deg': (max(nt_deg) if nt_deg else 0),
        'has_nt_leaf': any(x <= 1 for x in nt_deg),
        'has_nt_deg2': any(x <= 2 for x in nt_deg),
        'nc': ncomp(n, E),
        'R': graph_data(n, E)[3],
    }


def build_graphs(seed=20261023, n5=True, counts=None, mmax=12):
    graphs = []
    if n5:
        V5 = list(itertools.combinations(range(5), 2))
        for mask in range(1, 1 << len(V5)):
            E = [tuple(sorted(V5[i])) for i in range(len(V5)) if mask >> i & 1]
            graphs.append((5, E))
    if counts is None:
        counts = {6: 320, 7: 320, 8: 320, 9: 280, 10: 280}
    rng = random.Random(seed)
    for n, cnt in counts.items():
        Vn = list(itertools.combinations(range(n), 2))
        nt = [x for x in range(n) if x not in TERMS]
        made = 0
        tries = 0
        while made < cnt and tries < cnt * 800:
            tries += 1
            if made < cnt // 2:
                m = rng.randint(n - 1, mmax)
                E = sorted(rng.sample(Vn, m))
            else:
                m = rng.randint(max(n - 1, (3 * (n - 4) + 1) // 2), mmax)
                E = sorted(rng.sample(Vn, m))
                dd = [0] * n
                for a, b in E:
                    dd[a] += 1
                    dd[b] += 1
                if min(dd[x] for x in nt) < 3:
                    continue
            graphs.append((n, E))
            made += 1
    return graphs


def build_one(n, E):
    E = [tuple(sorted(e)) for e in E]
    g = graph_features(n, E)
    d = g['degs']
    U = avail_edges(n, E)
    rows = []
    for e in U:
        r = edge_M(n, E, e)
        if r is None:
            continue
        if r[0] == 'SHIFT_FAIL':
            g.setdefault('shift_fail', []).append(list(e))
            continue
        M, x, y, X1, X2 = r
        good = nonneg(M)
        tt = sum(1 for u in e if u in TERMS)
        t = e[0] if e[0] in TERMS else (e[1] if e[1] in TERMS else -1)
        nts = [z for z in e if z not in TERMS]
        ne, Er, _ = remove(n, E, e)
        rec = {
            'e': list(e), 'tt': tt, 't': t,
            'good': bool(good),
            'M': trim(list(M)),
            'X1': trim(list(X1)), 'X2': trim(list(X2)),
            'neg': neg_info(M),
            'deg_nt': [d[z] for z in nts],
            'deg_t': (d[t] if t >= 0 else None),
            'tnb_nt': [[x2 for x2 in TERMS if tuple(sorted((z, x2))) in E] for z in nts],
            'x': {str(list(p)): trim(list(x[p])) for p in PARTS},
            'y': {str(list(p)): trim(list(y[p])) for p in PARTS},
            'X1_zero': norm(X1) == [0],
            'X2_zero': norm(X2) == [0],
        }
        rows.append(rec)
    ngood = sum(1 for r in rows if r['good'])
    g['edges_avail'] = len(rows)
    g['n_good'] = ngood
    g['n_bad'] = len(rows) - ngood
    g['has_good'] = (ngood > 0)
    g['rows'] = rows
    return g


def build(graphs=None, verbose=True):
    t0 = time.time()
    if graphs is None:
        graphs = build_graphs()
    data = []
    stats = {'graphs': 0, 'with_avail': 0, 'edges': 0, 'good': 0, 'bad': 0,
             'nogood_graphs': [], 'Rneg_graphs': [], 'shift_fails': 0}
    for gi, (n, E) in enumerate(graphs):
        g = build_one(n, E)
        rows = g['rows']
        stats['graphs'] += 1
        if rows:
            stats['with_avail'] += 1
        stats['edges'] += len(rows)
        stats['good'] += g['n_good']
        stats['bad'] += g['n_bad']
        stats['shift_fails'] += len(g.get('shift_fail', []))
        if rows and g['n_good'] == 0:
            stats['nogood_graphs'].append({'n': n, 'E': g['E'],
                                           'bad': [[r['e'], r['M']] for r in rows]})
        if not nonneg(g['R']):
            stats['Rneg_graphs'].append({'n': n, 'E': g['E'], 'R': g['R']})
        data.append(g)
        if verbose and (gi + 1) % 200 == 0:
            print('  built %d/%d  (%.1fs)' % (gi + 1, len(graphs), time.time() - t0), flush=True)
    stats['time_s'] = round(time.time() - t0, 1)
    return {'graphs': data, 'stats': stats}


def load_slim(data):
    """去掉 x,y 大字段后的版本（用于 JSON 输出）。"""
    out = []
    for g in data['graphs']:
        gg = {k: v for k, v in g.items() if k != 'rows'}
        rr = []
        for r in g['rows']:
            r2 = {k: v for k, v in r.items() if k not in ('x', 'y')}
            rr.append(r2)
        gg['rows'] = rr
        out.append(gg)
    return {'graphs': out, 'stats': data['stats']}


def check_identities(ngraphs=60, seed=1234, verbose=True):
    rng = random.Random(seed)
    f = {'add': 0, 'psym': 0, 'negpos': 0, 'Q': 0, 'edges': 0}
    for trial in range(ngraphs):
        n = rng.randint(5, 9)
        V = list(itertools.combinations(range(n), 2))
        k = rng.randint(1, min(len(V), 11))
        E = [tuple(sorted(e)) for e in rng.sample(V, k)]
        v, N, X, R = graph_data(n, E)
        if norm(Qform(v)) != norm(R):
            f['Q'] += 1
        for e in avail_edges(n, E):
            r = edge_M(n, E, e)
            if r is None or r[0] == 'SHIFT_FAIL':
                continue
            f['edges'] += 1
            M, x, y, X1, X2 = r
            add = all(norm(padd(x[p], [0] + list(y[p]))) == norm(v[p]) for p in PARTS)
            if not add:
                f['add'] += 1
            if norm(Psym(x, y)) != norm(M):
                f['psym'] += 1
            if norm(psub(pospart(x, y), negpart(x, y))) != norm(M):
                f['negpos'] += 1
    if verbose:
        print('[identities] edges=%d  add-fail=%d  Psym-fail=%d  POS-NEG-fail=%d  Q-form-fail=%d'
              % (f['edges'], f['add'], f['psym'], f['negpos'], f['Q']))
    return f


def probe():
    check_identities(60, 1234)
    # 已知反例
    cases = [(5, [(0, 3), (0, 4), (1, 3), (1, 4), (2, 3), (2, 4)]),
             (5, [(0, 2), (0, 4), (1, 2), (1, 4), (2, 3), (3, 4)])]
    for n, E in cases:
        E = [tuple(sorted(e)) for e in E]
        v, N, X, R = graph_data(n, E)
        print('  case E=%s' % (E,))
        print('    R=%s X=%s tau=%s' % (trim(R), trim(X), term_partition(n, E)))
        for e in avail_edges(n, E):
            r = edge_M(n, E, e)
            if r is None or r[0] == 'SHIFT_FAIL':
                continue
            M, x, y, X1, X2 = r
            print('    e=%-8s %s M=%s X1=%s X2=%s' % (e, 'good' if nonneg(M) else 'BAD ', trim(M), trim(X1), trim(X2)))
    print('[probe done]')



PARTNER = {0: 1, 1: 0, 2: 3, 3: 2}


def neighbors(g, v):
    out = []
    for a, b in g['E']:
        if a == v:
            out.append(b)
        elif b == v:
            out.append(a)
    return out


def comp_count(n, E):
    return ncomp(n, [tuple(x) for x in E])


def cut_vertex(g, v):
    """v 是否是割点（只对 deg>=2 有意义）。"""
    n = g['n']
    E = [tuple(x) for x in g['E']]
    if len(neighbors(g, v)) < 2:
        return False
    vs = [x for x in range(n) if x != v]
    par = {x: x for x in vs}

    def find(x):
        while par[x] != x:
            par[x] = par[par[x]]
            x = par[x]
        return x
    for a, b in E:
        if a == v or b == v:
            continue
        ra, rb = find(a), find(b)
        if ra != rb:
            par[ra] = rb
    # v 原连通分量内（去掉 v 后）的连通块数
    nbc = set(neighbors(g, v))
    roots = {find(x) for x in nbc if x in par}
    return len(roots) >= 2


def row_features(g, r):
    E = [tuple(e) for e in g['E']]
    d = g['degs']
    e = tuple(r['e'])
    t = r['t']
    zs = [x for x in e if x not in TERMS]
    f = {'good': r['good'], 'tt': r['tt'], 'e': e, 't': t,
         'X1z': r['X1_zero'], 'X2z': r['X2_zero'], 'M': r['M'],
         'X1': r['X1'], 'X2': r['X2']}
    c0 = comp_count(g['n'], E)
    c1 = comp_count(g['n'], [x for x in E if x != e])
    f['bridge'] = (c1 > c0)
    f['ncomp'] = c0
    if r['tt'] == 1:
        z = zs[0]
        p = PARTNER[t]
        nbz = neighbors(g, z)
        nbt = neighbors(g, t)
        f['d_t'] = len(nbt)
        f['d_z'] = len(nbz)
        f['dn_t'] = sum(1 for x in nbt if x not in TERMS)
        f['dn_z'] = sum(1 for x in nbz if x not in TERMS)
        f['tnb_size'] = sum(1 for x in nbz if x in TERMS)
        f['partner_in_tnb'] = (p in nbz)
        f['t_pair'] = 'X' if t in (0, 1) else 'Y'
        f['dT_t'] = sum(1 for x in nbt if x in TERMS)
        f['t_leaf'] = (len(nbt) == 1)
        f['z_cut'] = cut_vertex(g, z)
        f['t_cut'] = cut_vertex(g, t)
        f['t_deg1_nt'] = (f['dn_t'] == 1)
    else:
        z, w = zs[0], zs[1]
        f['d_z'] = d[z]
        f['d_w'] = d[w]
        f['dn_z'] = sum(1 for x in neighbors(g, z) if x not in TERMS)
        f['dn_w'] = sum(1 for x in neighbors(g, w) if x not in TERMS)
        f['tnb_size'] = sum(1 for x in neighbors(g, z) + neighbors(g, w) if x in TERMS)
        f['z_cut'] = cut_vertex(g, z)
        f['w_cut'] = cut_vertex(g, w)
        f['min_d'] = min(d[z], d[w])
        f['max_d'] = max(d[z], d[w])
    return f


def all_rows(D):
    G = [g for g in D['graphs'] if g['rows']]
    rows = []
    for g in G:
        for r in g['rows']:
            f = row_features(g, r)
            f['g'] = g
            rows.append(f)
    return G, rows


CERT_PREDS = {
    't_leaf (deg t = 1)': lambda f: f['tt'] == 1 and f['t_leaf'],
    'd_t == 1 (same)': lambda f: f['tt'] == 1 and f.get('d_t') == 1,
    'dn_t == 1 (t 只连 z 一个非终端)': lambda f: f['tt'] == 1 and f.get('dn_t') == 1,
    'tnb_size == 1 (z 只连 t 一个终端)': lambda f: f.get('tnb_size') == 1,
    'z leaf (d_z == 1)': lambda f: f.get('d_z') == 1,
    'dn_z == 0 (z 只连终端)': lambda f: f['tt'] == 1 and f.get('dn_z') == 0,
    'bridge': lambda f: f['bridge'],
    'X1z': lambda f: f['X1z'],
    'X2z': lambda f: f['X2z'],
    'X1z and X2z': lambda f: f['X1z'] and f['X2z'],
    'tt==0': lambda f: f['tt'] == 0,
    'tt==0 and min_d==2': lambda f: f['tt'] == 0 and f.get('min_d') == 2,
    'tt==0 and not bridge': lambda f: f['tt'] == 0 and not f['bridge'],
    'tt==1 and not partner_in_tnb': lambda f: f['tt'] == 1 and not f['partner_in_tnb'],
    'tt==1 and tnb_size==1': lambda f: f['tt'] == 1 and f.get('tnb_size') == 1,
    'tt==1 and tnb_size<=2 and not partner_in_tnb': lambda f: f['tt'] == 1 and f.get('tnb_size', 9) <= 2 and not f['partner_in_tnb'],
    'z_cut false': lambda f: not f['z_cut'],
}


def cert_scan(rows):
    print('=== 充分条件扫描（P => good）: 失败(FP)=P 成立却坏; 覆盖=TP ===')
    out = []
    for name, P in CERT_PREDS.items():
        tp = fp = 0
        for f in rows:
            if P(f):
                if f['good']:
                    tp += 1
                else:
                    fp += 1
        out.append((fp, tp, name))
    for fp, tp, name in sorted(out):
        print('  FP=%-5d TP=%-6d  %s' % (fp, tp, name))
    return out


NUM_FEATS = ['d_t', 'd_z', 'd_w', 'dn_t', 'dn_z', 'tnb_size', 'dT_t', 'min_d', 'max_d']


def rule_scan(G):
    print('=== 选边规则扫描: 每个图按特征 argmin/argmax 选边，统计选中坏边的图数 ===')
    res = []
    for feat in NUM_FEATS:
        for sign in (+1, -1):
            for tie in ('lex', 'rev'):
                fails = []
                for g in G:
                    fs = [row_features(g, r) for r in g['rows']]
                    fs = [f for f in fs if feat in f]
                    if not fs:
                        continue
                    def key(f):
                        v = sign * f[feat]
                        return (v, f['e']) if tie == 'lex' else (v, tuple(-x for x in f['e']))
                    pick = min(fs, key=key)
                    if not pick['good']:
                        fails.append((g, fs, pick))
                res.append((len(fails), feat, sign, tie, fails))
    res.sort(key=lambda z: z[0])
    for cnt, feat, sign, tie, fails in res[:14]:
        print('  fails=%-4d  %s %s  tie=%s' % (cnt, 'min' if sign > 0 else 'max', feat, tie))
    return res



# ---------- 覆盖与组合规则搜索 ----------

def row_vec(g, r):
    """用于规则搜索的紧凑特征元组。"""
    E = [tuple(x) for x in g['E']]
    e = tuple(r['e'])
    t = r['t']
    zs = [x for x in e if x not in TERMS]
    br = 0
    if comp_count(g['n'], E) < comp_count(g['n'], [x for x in E if x != e]):
        br = 1
    f = row_features(g, r)
    if r['tt'] == 1:
        z = zs[0]
        d_t = f['d_t']; d_z = f['d_z']
        tleaf = 1 if d_t == 1 else 0
        zleaf = 1 if d_z == 1 else 0
        mn = d_t
        mx = d_t
        tnb = f['tnb_size']
        dw = 999
    else:
        d_z = f['d_z']; d_w = f['d_w']
        tleaf = 0
        zleaf = 1 if (d_z == 1 or d_w == 1) else 0
        mn = min(d_z, d_w); mx = max(d_z, d_w)
        tnb = f['tnb_size']
        dw = d_w
    return {'good': r['good'], 'e': e, 'tt': r['tt'], 'bridge': br,
            'tleaf': tleaf, 'zleaf': zleaf, 'min_d': mn, 'max_d': mx,
            'd_z': d_z, 'd_w': dw, 'd_t': f.get('d_t', 999),
            'tnb': tnb, 'M': r['M'], 'g': g}


def vecs(G):
    out = []
    for g in G:
        out.append([row_vec(g, r) for r in g['rows']])
    return out


def cover_scan(V):
    """FP=0 候选证书的覆盖（每图是否存在满足证书的可用边）。"""
    print('=== 证书覆盖（图级）===')
    certs = dict([
        ('bridge', lambda v: v['bridge'] == 1),
        ('tleaf', lambda v: v['tleaf'] == 1),
        ('zleaf', lambda v: v['zleaf'] == 1),
        ('ntnt_min_d==2', lambda v: v['tt'] == 0 and v['min_d'] == 2),
        ('X1z&X2z', None),
    ])
    tot = len(V)
    for name, P in certs.items():
        if P is None:
            continue
        c = sum(1 for vs in V if any(P(v) for v in vs))
        fp = sum(1 for vs in V for v in vs if P(v) and not v['good'])
        print('  %-18s 覆盖图=%d/%d  FP边=%d' % (name, c, tot, fp))
    # 并集覆盖
    def any_cert(v):
        return (v['bridge'] == 1 or v['tleaf'] == 1 or v['zleaf'] == 1
                or (v['tt'] == 0 and v['min_d'] == 2))
    unc = [vs for vs in V if not any(any_cert(v) for v in vs)]
    print('  UNION 未覆盖图=%d' % len(unc))
    for vs in unc[:6]:
        g = vs[0]['g']
        print('   uncov n=%d m=%d E=%s' % (g['n'], g['m'], g['E']))
        for v in vs:
            print('      e=%s tt=%d bridge=%d tleaf=%d zleaf=%d min_d=%d tnb=%d good=%s' %
                  (v['e'], v['tt'], v['bridge'], v['tleaf'], v['zleaf'], v['min_d'], v['tnb'], v['good']))
    return unc


def rule_eval(V, keyf):
    fails = []
    for vs in V:
        pick = min(vs, key=keyf)
        if not pick['good']:
            fails.append((vs[0]['g'], vs, pick))
    return fails


def combo_search(V):
    print('=== 组合规则搜索（优先级序列） ===')
    # 惩罚项：数值越小越优先
    base = {
        'br0': lambda v: 0 if v['bridge'] else 1,
        'tl0': lambda v: 0 if v['tleaf'] else 1,
        'zl0': lambda v: 0 if v['zleaf'] else 1,
        'm2': lambda v: 0 if (v['tt'] == 0 and v['min_d'] == 2) else 1,
        'min_d': lambda v: v['min_d'],
        'd_w': lambda v: v['d_w'],
        'd_z': lambda v: v['d_z'],
        'd_t': lambda v: v['d_t'],
        'tnb': lambda v: v['tnb'],
        'max_d': lambda v: v['max_d'],
    }
    hand = [
        ['br0', 'tl0', 'zl0', 'm2', 'min_d', 'd_w'],
        ['br0', 'tl0', 'zl0', 'm2', 'd_w', 'min_d'],
        ['br0', 'tl0', 'm2', 'd_w'],
        ['br0', 'tl0', 'zl0', 'd_w'],
        ['br0', 'tl0', 'm2', 'min_d'],
        ['br0', 'zl0', 'tl0', 'm2', 'min_d'],
    ]
    best = None
    for names in hand:
        for tie in ('lex', 'rev'):
            def keyf(v, names=names, tie=tie):
                k = tuple(base[nm](v) for nm in names)
                return k + ((v['e'],) if tie == 'lex' else (tuple(-x for x in v['e']),))
            fails = rule_eval(V, keyf)
            print('  fails=%-4d  %s tie=%s' % (len(fails), '+'.join(names), tie))
            if best is None or len(fails) < len(best[0]):
                best = (fails, names, tie)
    if best[0]:
        g, vs, pick = best[0][0]
        print('  best rule first failure: n=%d E=%s pick=%s M=%s good=%s' %
              (g['n'], g['E'], pick['e'], pick['M'], pick['good']))
    return best



def cert_bad_coverage(V):
    """在"含坏边的图"上检查各证书的覆盖，找最小充分证书组。"""
    badG = [vs for vs in V if any(not v['good'] for v in vs)]
    print('=== 含坏边图数=%d；证书在坏边图上的覆盖 ===' % len(badG))
    certs = {
        'C1 bridge': lambda v: v['bridge'] == 1,
        'C2 t_leaf(d_t=1)': lambda v: v['tleaf'] == 1,
        'C3 z_leaf(d_z=1)': lambda v: v['zleaf'] == 1,
        'C4 NTNT min_d=2': lambda v: v['tt'] == 0 and v['min_d'] == 2,
        'C5 NT-T d_z=2&tnb=2': lambda v: v['tt'] == 1 and v['d_z'] == 2 and v['tnb'] == 2,
        'C6 NT-T d_z=2': lambda v: v['tt'] == 1 and v['d_z'] == 2,
        'C7 NTNT tnb<=2': lambda v: v['tt'] == 0 and v['tnb'] <= 2,
        'C8 NT-T tnb=1': lambda v: v['tt'] == 1 and v['tnb'] == 1,
    }
    for nm, P in certs.items():
        cov = sum(1 for vs in badG if any(P(v) for v in vs))
        fp = sum(1 for vs in V for v in vs if P(v) and not v['good'])
        tp = sum(1 for vs in V for v in vs if P(v) and v['good'])
        print('  %-22s badG覆盖=%-4d/%d  FP=%-3d TP=%d' % (nm, cov, len(badG), fp, tp))
    # 并集 C1..C4
    def U(vs):
        return any(v['bridge'] == 1 or v['tleaf'] == 1 or v['zleaf'] == 1
                   or (v['tt'] == 0 and v['min_d'] == 2) for v in vs)
    unc = [vs for vs in badG if not U(vs)]
    print('  UNION C1-C4 未覆盖坏边图=%d' % len(unc))
    for vs in unc:
        g = vs[0]['g']
        print('   n=%d m=%d E=%s' % (g['n'], g['m'], g['E']))
        for v in vs:
            print('     e=%s tt=%d br=%d tl=%d zl=%d min_d=%d d_z=%d d_w=%d tnb=%d good=%s M=%s' %
                  (v['e'], v['tt'], v['bridge'], v['tleaf'], v['zleaf'], v['min_d'], v['d_z'], v['d_w'], v['tnb'], v['good'], v['M']))
    return badG, unc


def list_bad_edges(V):
    """输出所有坏边的特征（结构数据），并按有无桥排序。"""
    rows = []
    for vs in V:
        for v in vs:
            if not v['good']:
                rows.append(v)
    print('=== 坏边总数=%d ===' % len(rows))
    rows.sort(key=lambda v: (v['g']['n'], v['g']['m'], v['e']))
    cnt = {}
    for v in rows:
        key = (v['tt'], v['bridge'], v['tleaf'], v['zleaf'], v['tnb'], v['min_d'])
        cnt[key] = cnt.get(key, 0) + 1
    for k in sorted(cnt):
        print('   tt=%d br=%d tleaf=%d zleaf=%d tnb=%d min_d=%d : %d' % (k[0], k[1], k[2], k[3], k[4], k[5], cnt[k]))



def vfeat(g, r):
    """扩展特征：用于证书与选边规则搜索。"""
    E = [tuple(x) for x in g['E']]
    e = tuple(r['e'])
    t = r['t']
    zs = [x for x in e if x not in TERMS]
    d = g['degs']
    c0 = comp_count(g['n'], E)
    c1 = comp_count(g['n'], [x for x in E if x != e])
    fx = {'good': r['good'], 'e': e, 'tt': r['tt'], 'M': r['M'],
          'X1z': r['X1_zero'], 'X2z': r['X2_zero'],
          'bridge': 1 if c1 > c0 else 0}
    TTdeg = {x: 0 for x in TERMS}
    for a, b in E:
        if a in TERMS and b in TERMS:
            TTdeg[a] += 1
            TTdeg[b] += 1
    if r['tt'] == 1:
        z = zs[0]
        nbz = neighbors(g, z)
        nbt = neighbors(g, t)
        fx['d_t'] = len(nbt)
        fx['d_z'] = len(nbz)
        fx['d_nt_t'] = sum(1 for x in nbt if x not in TERMS)
        fx['d_nt_z'] = sum(1 for x in nbz if x not in TERMS)
        fx['tnb'] = sum(1 for x in nbz if x in TERMS)
        fx['pnb'] = 1 if PARTNER[t] in nbz else 0
        fx['tleaf'] = 1 if len(nbt) == 1 else 0
        fx['nleaf'] = 1 if len(nbz) == 1 else 0
        fx['dT_t'] = TTdeg[t]
        fx['dT_partner'] = TTdeg[PARTNER[t]]
        fx['min_d'] = len(nbt)
        fx['dsum'] = len(nbt) + len(nbz)
    else:
        z, w = zs[0], zs[1]
        fx['d_z'] = d[z]; fx['d_w'] = d[w]
        fx['d_t'] = 999
        fx['tnb'] = sum(1 for x in neighbors(g, z) + neighbors(g, w) if x in TERMS)
        fx['tleaf'] = 0
        fx['nleaf'] = 1 if (d[z] == 1 or d[w] == 1) else 0
        fx['min_d'] = min(d[z], d[w])
        fx['max_d'] = max(d[z], d[w])
        fx['dsum'] = d[z] + d[w]
        fx['d_nt_t'] = 999
        fx['d_nt_z'] = 0
        fx['dT_t'] = 0
        fx['dT_partner'] = 0
        fx['pnb'] = 0
    return fx


def preds():
    P = {}
    P['bridge'] = lambda f: f['bridge'] == 1
    P['tleaf (d_t=1)'] = lambda f: f['tleaf'] == 1
    P['nonterm_leaf'] = lambda f: f['nleaf'] == 1
    P['NTNT min_d=2'] = lambda f: f['tt'] == 0 and f['min_d'] == 2
    P['NTNT tnb<=2'] = lambda f: f['tt'] == 0 and f['tnb'] <= 2
    P['NT-T tnb=1'] = lambda f: f['tt'] == 1 and f['tnb'] == 1
    P['NT-T d_z=2&tnb=2'] = lambda f: f['tt'] == 1 and f['d_z'] == 2 and f['tnb'] == 2
    P['NT-T d_z=2'] = lambda f: f['tt'] == 1 and f['d_z'] == 2
    P['NT-T not pnb'] = lambda f: f['tt'] == 1 and f['pnb'] == 0
    P['NT-T not pnb & tnb=2'] = lambda f: f['tt'] == 1 and f['pnb'] == 0 and f['tnb'] == 2
    P['NT-T d_t=2'] = lambda f: f['tt'] == 1 and f['d_t'] == 2
    P['NT-T d_t=2 & tnb=2'] = lambda f: f['tt'] == 1 and f['d_t'] == 2 and f['tnb'] == 2
    P['NT-T d_t=2 & d_z=3'] = lambda f: f['tt'] == 1 and f['d_t'] == 2 and f['d_z'] == 3
    P['NT-T d_nt_t=1'] = lambda f: f['tt'] == 1 and f['d_nt_t'] == 1
    P['NTNT min_d=3'] = lambda f: f['tt'] == 0 and f['min_d'] == 3
    P['X1z&X2z'] = lambda f: f['X1z'] and f['X2z']
    P['X1z'] = lambda f: f['X1z']
    P['X2z'] = lambda f: f['X2z']
    # 组合
    P['LOOSE: bridge|tleaf|nleaf'] = lambda f: f['bridge'] or f['tleaf'] or f['nleaf']
    return P


def pred_scan(V):
    badG = [vs for vs in V if any(not v['good'] for v in vs)]
    print('=== predicate scan: badgraphs=%d ===' % len(badG))
    P = preds()
    res = []
    for nm, F in P.items():
        fp = tp = 0
        for vs in V:
            for v in vs:
                f = vfeat_from(v)
        break
    # 需要把 vfeat 存到 V 中：见 pred_scan2


def build_V(G):
    V = []
    for g in G:
        V.append([dict(vfeat(g, r), g=g) for r in g['rows']])
    return V


def pred_scan2(V):
    badG = [vs for vs in V if any(not v['good'] for v in vs)]
    print('=== predicate scan: graphs=%d rows=%d badgraphs=%d ===' %
          (len(V), sum(len(vs) for vs in V), len(badG)))
    P = preds()
    res = []
    for nm, F in P.items():
        fp = tp = cov = 0
        for vs in V:
            hitg = False
            for v in vs:
                if F(v):
                    hitg = True
                    if v['good']:
                        tp += 1
                    else:
                        fp += 1
            if hitg:
                cov += 1
        covbad = sum(1 for vs in badG if any(F(v) for v in vs))
        res.append((fp, -covbad, nm, tp, cov))
    for fp, ncb, nm, tp, cov in sorted(res):
        print('  FP=%-4d TP=%-5d covG=%-5d covBadG=%-4d  %s' % (fp, tp, cov, -ncb, nm))
    return res



def clause_scan(V):
    badG = [vs for vs in V if any(not v['good'] for v in vs)]
    C = {
        'A bridge': lambda f: f['bridge'] == 1,
        'B NT-T d_t=1': lambda f: f['tt'] == 1 and f['d_t'] == 1,
        'C NT-T d_z<=2': lambda f: f['tt'] == 1 and f['d_z'] <= 2,
        'D NT-NT min_d<=2': lambda f: f['tt'] == 0 and f['min_d'] <= 2,
    }
    print('=== clause scan (union coverage on bad graphs) ===')
    for nm, F in C.items():
        fp = sum(1 for vs in V for v in vs if F(v) and not v['good'])
        cov = sum(1 for vs in badG if any(F(v) for v in vs))
        print('  %-20s FP=%-3d covBadG=%d/%d' % (nm, fp, cov, len(badG)))
    def U(vs):
        return any(C['A bridge'](v) or C['B NT-T d_t=1'](v)
                   or C['C NT-T d_z<=2'](v) or C['D NT-NT min_d<=2'](v) for v in vs)
    unc = [vs for vs in badG if not U(vs)]
    print('  UNION A-D: uncovered bad graphs=%d' % len(unc))
    for vs in unc:
        g = vs[0]['g']
        print('  UNC n=%d m=%d E=%s' % (g['n'], g['m'], g['E']))
        for v in vs:
            print('     e=%s tt=%d br=%d d_t=%d d_z=%d min_d=%d tnb=%d good=%s' %
                  (v['e'], v['tt'], v['bridge'], v['d_t'], v['d_z'], v['min_d'], v['tnb'], v['good']))
    return unc


def clause_variants(V):
    """尝试更多候选 clause，找能覆盖剩余坏边图的组合。"""
    badG = [vs for vs in V if any(not v['good'] for v in vs)]
    cand = {
        'NT-T d_z=3': lambda f: f['tt'] == 1 and f['d_z'] == 3,
        'NT-T tnb=1': lambda f: f['tt'] == 1 and f['tnb'] == 1,
        'NT-T tnb=2': lambda f: f['tt'] == 1 and f['tnb'] == 2,
        'NT-T d_t=2': lambda f: f['tt'] == 1 and f['d_t'] == 2,
        'NT-T d_t<=2': lambda f: f['tt'] == 1 and f['d_t'] <= 2,
        'NT-NT min_d=3': lambda f: f['tt'] == 0 and f['min_d'] == 3,
        'NT-NT min_d<=3': lambda f: f['tt'] == 0 and f['min_d'] <= 3,
        'NT-NT tnb<=2': lambda f: f['tt'] == 0 and f['tnb'] <= 2,
        'NT-NT tnb<=3': lambda f: f['tt'] == 0 and f['tnb'] <= 3,
        'NT-T d_nt_z<=1': lambda f: f['tt'] == 1 and f['d_nt_z'] <= 1,
        'NT-T pnb=0': lambda f: f['tt'] == 1 and f['pnb'] == 0,
        'any d<=2 endpoint': lambda f: (f['tt'] == 1 and (f['d_z'] <= 2 or f['d_t'] <= 2)) or (f['tt'] == 0 and f['min_d'] <= 2),
        'NT-T d_t<=2 or d_z<=2': lambda f: f['tt'] == 1 and (f['d_t'] <= 2 or f['d_z'] <= 2),
        'NT-NT max_d<=3': lambda f: f['tt'] == 0 and f['max_d'] <= 3,
        'NTNT dsum<=5': lambda f: f['tt'] == 0 and f['dsum'] <= 5,
        'NT-T dsum<=5': lambda f: f['tt'] == 1 and f['dsum'] <= 5,
    }
    print('=== clause variants ===')
    for nm, F in cand.items():
        fp = sum(1 for vs in V for v in vs if F(v) and not v['good'])
        tp = sum(1 for vs in V for v in vs if F(v) and v['good'])
        cov = sum(1 for vs in badG if any(F(v) for v in vs))
        print('  FP=%-4d TP=%-5d covBadG=%-4d  %s' % (fp, tp, cov, nm))



def rich_feats(g, r):
    """硬核图用的更丰富特征。"""
    E = [tuple(x) for x in g['E']]
    e = tuple(r['e'])
    t = r['t']
    zs = [x for x in e if x not in TERMS]
    d = g['degs']
    c0 = comp_count(g['n'], E)
    c1 = comp_count(g['n'], [x for x in E if x != e])
    fx = {'good': r['good'], 'e': e, 'tt': r['tt'], 'M': r['M'],
          'bridge': 1 if c1 > c0 else 0}
    TTdeg = {x: 0 for x in TERMS}
    for a, b in E:
        if a in TERMS and b in TERMS:
            TTdeg[a] += 1
            TTdeg[b] += 1
    if r['tt'] == 1:
        z = zs[0]
        p = PARTNER[t]
        nbz = neighbors(g, z)
        nbt = neighbors(g, t)
        nb_p = neighbors(g, p)
        fx.update({'d_t': d[t], 'd_z': d[z], 'tnb': sum(1 for x in nbz if x in TERMS),
                   'pnb': 1 if p in nbz else 0, 'pair': 0 if t in (0, 1) else 1,
                   'dT_partner': TTdeg[p], 'dT_t': TTdeg[t],
                   'd_partner': d[p], 'd_p_nb': len(nb_p),
                   'cn_t_p': len(set(nbt) & set(nb_p)) - (1 if p in nbt else 0),
                   'p_in_tnb': 1 if p in nbz else 0,
                   'both_pair_in_tnb': 1 if (p in nbz and t in nbz) else 0,
                   'pair_full_tnb': 1 if (p in nbz and t in nbz) else 0,
                   'd_nt_z': sum(1 for x in nbz if x not in TERMS),
                   'd_nt_t': sum(1 for x in nbt if x not in TERMS),
                   'tnb_missing_pair': 0 if p in nbz else 1,
                   'min_d': d[t]})
    else:
        z, w = zs[0], zs[1]
        fx.update({'d_z': d[z], 'd_w': d[w], 'tnb': sum(1 for x in neighbors(g, z) + neighbors(g, w) if x in TERMS),
                   'pnb': 0, 'pair': -1, 'dT_partner': 0, 'dT_t': 0, 'd_partner': 0,
                   'd_p_nb': 0, 'cn_t_p': 0, 'p_in_tnb': 0, 'both_pair_in_tnb': 0,
                   'pair_full_tnb': 0,
                   'd_nt_z': sum(1 for x in neighbors(g, z) if x not in TERMS),
                   'd_nt_t': 0, 'tnb_missing_pair': 0,
                   'min_d': min(d[z], d[w]), 'max_d': max(d[z], d[w])})
    return fx


def hard_core(V, G):
    badG = [vs for vs in V if any(not v['good'] for v in vs)]
    def U(vs):
        return any(v['bridge'] == 1 or (v['tt'] == 1 and v['d_t'] == 1)
                   or (v['tt'] == 1 and v['d_z'] <= 2)
                   or (v['tt'] == 0 and v['min_d'] <= 2) for v in vs)
    HC = [vs for vs in badG if not U(vs)]
    print('=== HARD CORE: %d graphs ===' % len(HC))
    RF = []
    for vs in HC:
        g = vs[0]['g']
        rs = [rich_feats(g, r) for r in g['rows']]
        RF.append((g, rs))
    return RF


def hc_dump(RF, limit=4):
    for g, rs in RF[:limit]:
        print(' HC n=%d m=%d E=%s' % (g['n'], g['m'], g['E']))
        for f in rs:
            print('    e=%s tt=%d br=%d d_t=%d d_z=%d tnb=%d pnb=%d pair=%d dTp=%d dTt=%d dp=%d good=%s' %
                  (f['e'], f['tt'], f['bridge'], f['d_t'], f['d_z'], f['tnb'], f['pnb'], f['pair'],
                   f['dT_partner'], f['dT_t'], f['d_partner'], f['good']))


def hc_feat_implications(RF):
    """在硬核内部找 FP=0 的特征谓词。"""
    rows = [f for g, rs in RF for f in rs]
    print('=== hard core rows=%d bad=%d ===' % (len(rows), sum(1 for f in rows if not f['good'])))
    cand = {
        'dT_partner >= dT_t': lambda f: f['tt'] == 1 and f['dT_partner'] >= f['dT_t'],
        'dT_partner > dT_t': lambda f: f['tt'] == 1 and f['dT_partner'] > f['dT_t'],
        'dT_partner == max over terms? (n/a)': lambda f: False,
        'not pnb': lambda f: f['pnb'] == 0,
        'pnb': lambda f: f['pnb'] == 1,
        'pair==0': lambda f: f['pair'] == 0,
        'pair==1': lambda f: f['pair'] == 1,
        'd_nt_z==1': lambda f: f['tt'] == 1 and f['d_nt_z'] == 1,
        'd_nt_z==2': lambda f: f['tt'] == 1 and f['d_nt_z'] == 2,
        'd_nt_t==1': lambda f: f['tt'] == 1 and f['d_nt_t'] == 1,
        'd_t==2': lambda f: f['tt'] == 1 and f['d_t'] == 2,
        'd_t==3': lambda f: f['tt'] == 1 and f['d_t'] == 3,
        'd_z==3': lambda f: f['tt'] == 1 and f['d_z'] == 3,
        'd_z==4': lambda f: f['tt'] == 1 and f['d_z'] == 4,
        'dT_partner==0': lambda f: f['tt'] == 1 and f['dT_partner'] == 0,
        'dT_partner>=1': lambda f: f['tt'] == 1 and f['dT_partner'] >= 1,
        'd_partner>d_t': lambda f: f['tt'] == 1 and f['d_partner'] > f['d_t'],
        'd_partner>=d_t': lambda f: f['tt'] == 1 and f['d_partner'] >= f['d_t'],
        'tnb<=2': lambda f: f['tnb'] <= 2,
        'tnb>=3': lambda f: f['tnb'] >= 3,
        'NTNT': lambda f: f['tt'] == 0,
        'NTNT max_d<=4': lambda f: f['tt'] == 0 and f.get('max_d', 9) <= 4,
    }
    out = []
    for nm, F in cand.items():
        fp = sum(1 for f in rows if F(f) and not f['good'])
        tp = sum(1 for f in rows if F(f) and f['good'])
        out.append((fp, tp, nm))
    for fp, tp, nm in sorted(out):
        print('  FP=%-4d TP=%-4d  %s' % (fp, tp, nm))
    return rows, out



def criterion_eval(V, RF):
    """判据 = A,B,C,D,E 并集；检查全数据 FP 与坏边图覆盖。"""
    badG = [vs for vs in V if any(not v['good'] for v in vs)]
    def clauseA(f): return f['bridge'] == 1
    def clauseB(f): return f['tt'] == 1 and f['d_t'] == 1
    def clauseC(f): return f['tt'] == 1 and f['d_z'] <= 2
    def clauseD(f): return f['tt'] == 0 and f['min_d'] <= 2
    def clauseE(f): return f['tt'] == 1 and f['dT_partner'] > f['dT_t']
    CL = [('A bridge', clauseA), ('B NT-T d_t=1', clauseB), ('C NT-T d_z<=2', clauseC),
          ('D NT-NT min_d<=2', clauseD), ('E NT-T dT_partner>dT_t', clauseE)]
    print('=== criterion A-E ===')
    for nm, F in CL:
        fp = sum(1 for vs in V for v in vs if F(v) and not v['good'])
        tp = sum(1 for vs in V for v in vs if F(v) and v['good'])
        cov = sum(1 for vs in badG if any(F(v) for v in vs))
        print('  %-26s FP=%-3d TP=%-5d covBadG=%d/%d' % (nm, fp, tp, cov, len(badG)))
    def anyC(f):
        return clauseA(f) or clauseB(f) or clauseC(f) or clauseD(f) or clauseE(f)
    fp = sum(1 for vs in V for v in vs if anyC(v) and not v['good'])
    tp = sum(1 for vs in V for v in vs if anyC(v) and v['good'])
    unc = [vs for vs in badG if not any(anyC(v) for v in vs)]
    print('  UNION A-E: FP=%-3d TP=%-5d uncoveredBadG=%d/%d' % (fp, tp, len(unc), len(badG)))
    for vs in unc:
        g = vs[0]['g']
        print('  UNC2 n=%d m=%d E=%s' % (g['n'], g['m'], g['E']))
        for r in g['rows']:
            f = rich_feats(g, r)
            print('     e=%s tt=%d br=%d d_t=%d d_z=%d tnb=%d pnb=%d dTp=%d dTt=%d min_d=%d mx=%d dsum=%d good=%s' %
                  (f['e'], f['tt'], f['bridge'], f.get('d_t', 999), f.get('d_z', 0), f.get('tnb', 0),
                   f.get('pnb', -1), f.get('dT_partner', -1), f.get('dT_t', -1),
                   f.get('min_d', 0), f.get('max_d', 0), f.get('dsum', 0), f['good']))
    return unc


def ntnt_feats(g, r):
    E = [tuple(x) for x in g['E']]
    e = tuple(r['e'])
    zs = [x for x in e if x not in TERMS]
    z, w = zs
    d = g['degs']
    TTdeg = {x: 0 for x in TERMS}
    TTnbr = {x: set() for x in TERMS}
    for a, b in E:
        if a in TERMS and b in TERMS:
            TTdeg[a] += 1
            TTdeg[b] += 1
            TTnbr[a].add(b)
            TTnbr[b].add(a)
    nbz = [x for x in neighbors(g, z) if x != w]
    nbw = [x for x in neighbors(g, w) if x != z]
    tz = [x for x in nbz if x in TERMS]
    tw = [x for x in nbw if x in TERMS]
    f = {'e': e, 'good': r['good'], 'd_z': d[z], 'd_w': d[w],
         'tz': len(tz), 'tw': len(tw), 'dsum': d[z] + d[w],
         'max_d': max(d[z], d[w]), 'min_d': min(d[z], d[w]),
         'cn': len(set(nbw) & set(nbw)) if False else len(set(nbz) & set(nbw)),
         'dT_max': max([TTdeg[x] for x in TERMS]),
         'Mb': r['M']}
    # 终端邻接差异
    f['tz_eq_tw'] = 1 if set(tz) == set(tw) else 0
    f['tz_sub_tw'] = 1 if set(tz) <= set(tw) else 0
    f['tw_sub_tz'] = 1 if set(tw) <= set(tz) else 0
    f['dT_sum'] = sum(TTdeg[x] for x in TERMS)
    return f


def ntnt_scan(G):
    rows = []
    for g in G:
        for r in g['rows']:
            if r['tt'] == 0:
                f = ntnt_feats(g, r)
                f['n'] = g['n']
                rows.append(f)
    print('=== NT-NT rows=%d bad=%d ===' % (len(rows), sum(1 for f in rows if not f['good'])))
    cand = {
        'dsum<=5': lambda f: f['dsum'] <= 5,
        'dsum<=6': lambda f: f['dsum'] <= 6,
        'max_d<=3': lambda f: f['max_d'] <= 3,
        'max_d<=4': lambda f: f['max_d'] <= 4,
        'min_d<=3': lambda f: f['min_d'] <= 3,
        'cn>=1': lambda f: f['cn'] >= 1,
        'cn>=2': lambda f: f['cn'] >= 2,
        'tz+tw<=2': lambda f: f['tz'] + f['tw'] <= 2,
        'tz+tw<=3': lambda f: f['tz'] + f['tw'] <= 3,
        'tz_eq_tw': lambda f: f['tz_eq_tw'] == 1,
        'tz_sub_tw or tw_sub_tz': lambda f: f['tz_sub_tw'] == 1 or f['tw_sub_tz'] == 1,
        'not both terminals present': lambda f: not (f['tz'] >= 2 and f['tw'] >= 2),
    }
    for nm, F in cand.items():
        fp = sum(1 for f in rows if F(f) and not f['good'])
        tp = sum(1 for f in rows if F(f) and f['good'])
        print('  FP=%-4d TP=%-5d  %s' % (fp, tp, nm))
    print('  --- bad NT-NT edges ---')
    for f in rows:
        if not f['good']:
            print('    n=%d e=%s d_z=%d d_w=%d tz=%d tw=%d cn=%d tz_eq_tw=%d M=%s' %
                  (f['n'], f['e'], f['d_z'], f['d_w'], f['tz'], f['tw'], f['cn'], f['tz_eq_tw'], f['Mb']))
    return rows



# ---------- 选边规则：beam search（只在含坏边的图上评估失败） ----------

RULE_FEATS = ['nonbridge', 'nontleaf', 'd_z', 'd_t', 'pnb', 'dTdiff', 'tnb', 'd_nt_z',
              'd_nt_t', 'min_d', 'dsum', 'max_d', 'is_ntnt', 'd_partner', 'dpm',
              'cn_t_p', 'dT_t', 'dT_partner']


def rule_rows(G, only_bad=True):
    """返回 [(g, [ {feat:val, e, good} ... ])]；only_bad=True 只保留含坏边的图。"""
    out = []
    for g in G:
        rs = g['rows']
        if 'degs' not in g:
            dd = [0] * g['n']
            for a, b in g['E']:
                dd[a] += 1
                dd[b] += 1
            g['degs'] = dd
        if only_bad and all(r['good'] for r in rs):
            continue
        E = [tuple(x) for x in g['E']]
        d = g['degs']
        TTdeg = {x: 0 for x in TERMS}
        for a, b in E:
            if a in TERMS and b in TERMS:
                TTdeg[a] += 1
                TTdeg[b] += 1
        c0 = comp_count(g['n'], E)
        rows = []
        for r in rs:
            e = tuple(r['e'])
            t = r['t']
            zs = [x for x in e if x not in TERMS]
            c1 = comp_count(g['n'], [x for x in E if x != e])
            f = {'e': e, 'good': r['good'], 'is_ntnt': 1 if r['tt'] == 0 else 0}
            f['nonbridge'] = 0 if c1 > c0 else 1
            if r['tt'] == 1:
                z = zs[0]
                p = PARTNER[t]
                nbz = neighbors(g, z)
                nbt = neighbors(g, t)
                nbp = neighbors(g, p)
                f['nontleaf'] = 0 if len(nbt) == 1 else 1
                f['d_z'] = d[z]
                f['d_t'] = d[t]
                f['pnb'] = 0 if p in nbz else 1
                f['dTdiff'] = -(TTdeg[p] - TTdeg[t])
                f['tnb'] = sum(1 for x in nbz if x in TERMS)
                f['d_nt_z'] = sum(1 for x in nbz if x not in TERMS)
                f['d_nt_t'] = sum(1 for x in nbt if x not in TERMS)
                f['min_d'] = d[t]
                f['dsum'] = d[t] + d[z]
                f['max_d'] = d[t]
                f['d_partner'] = d[p]
                f['dpm'] = d[p] - d[t]
                f['cn_t_p'] = len((set(nbt) & set(nbp)) - {t, p})
                f['dT_t'] = -TTdeg[t]
                f['dT_partner'] = -TTdeg[p]
            else:
                z, w = zs[0], zs[1]
                nbz = neighbors(g, z)
                nbw = neighbors(g, w)
                f['nontleaf'] = 1
                f['d_z'] = d[z]
                f['d_t'] = 999
                f['pnb'] = 1
                f['dTdiff'] = 0
                f['tnb'] = sum(1 for x in nbz + nbw if x in TERMS)
                f['d_nt_z'] = sum(1 for x in nbz if x not in TERMS)
                f['d_nt_t'] = 0
                f['min_d'] = min(d[z], d[w])
                f['dsum'] = d[z] + d[w]
                f['max_d'] = max(d[z], d[w])
                f['d_partner'] = d[w]
                f['dpm'] = d[w] - d[z]
                f['cn_t_p'] = len(set(nbz) & set(nbw))
                f['dT_t'] = 0
                f['dT_partner'] = 0
            rows.append(f)
        out.append((g, rows))
    return out


def eval_rule(RR, chain, tie='lex'):
    fails = []
    for g, rows in RR:
        def key(f):
            k = tuple(f[fname] for fname in chain)
            return k + ((f['e'],) if tie == 'lex' else (tuple(-x for x in f['e']),))
        pick = min(rows, key=key)
        if not pick['good']:
            fails.append((g, rows, pick))
    return fails


def beam_search(RR, depth=5, width=12):
    print('=== beam search over selection rules (graphs with bad edges=%d) ===' % len(RR))
    states = []
    seen = set()
    layer = [tuple()]
    results = []
    for dep in range(1, depth + 1):
        cands = []
        for chain in layer:
            for ft in RULE_FEATS:
                if ft in chain:
                    continue
                nc = chain + (ft,)
                for tie in ('lex', 'rev'):
                    fails = eval_rule(RR, nc, tie)
                    cands.append((len(fails), nc, tie, fails))
                    seen.add((nc, tie))
        cands.sort(key=lambda z: z[0])
        # 去重保留
        layer = []
        best = []
        for cnt, nc, tie, fails in cands:
            if (nc, tie) in seen and nc not in layer:
                layer.append(nc)
            if len(best) < width:
                best.append((cnt, nc, tie, fails))
        results.extend(best[:3])
        print('  depth=%d best fails: %s' % (dep, [(c, '+'.join(n), t) for c, n, t, _ in best[:6]]))
        for c, n, t, fl in best:
            if c == 0:
                print('  *** ZERO-FAIL RULE: %s tie=%s ***' % ('+'.join(n), t))
                return (n, t, fl)
        layer = list(dict.fromkeys(layer))[:width]
    results.sort(key=lambda z: z[0])
    c, n, t, fl = results[0]
    print('  best overall fails=%d rule=%s tie=%s' % (c, '+'.join(n), t))
    return (n, t, fl)



def clauseE_fp_details(V):
    out = []
    for vs in V:
        for f in vs:
            if f['tt'] == 1 and f['dT_partner'] > f['dT_t'] and not f['good']:
                out.append(f)
    print('=== clause E FP edges: %d ===' % len(out))
    for f in out:
        g = f['g']
        print('  n=%d m=%d E=%s e=%s d_t=%d d_z=%d tnb=%d pnb=%d dTp=%d dTt=%d M=%s' %
              (g['n'], g['m'], g['E'], f['e'], f['d_t'], f['d_z'], f['tnb'], f['pnb'],
               f['dT_partner'], f['dT_t'], f['M']))
    return out



# ---------- 零失败选边规则 + 独立验证 ----------

ZERO_RULES = [
    (('dTdiff', 'min_d', 'tnb'), 'lex'),
    (('dTdiff', 'min_d', 'd_nt_t'), 'rev'),
    (('dTdiff', 'min_d', 'dT_t'), 'rev'),
    (('dTdiff', 'min_d', 'dT_partner'), 'rev'),
    (('nonbridge', 'dT_partner', 'dsum'), 'rev'),
    (('nonbridge', 'dT_partner', 'd_partner'), 'lex'),
]


def rule_key(f, chain, tie):
    k = tuple(f[x] for x in chain)
    return k + ((f['e'],) if tie == 'lex' else (tuple(-x for x in f['e']),))


def rule_eval(G, chain, tie='lex', verbose=False):
    """评估选边规则；返回 (fails, n_graphs)。fails=[(g,pick)]。"""
    RR = rule_rows(G, only_bad=False)
    fails = []
    ng = 0
    for g, rows in RR:
        if not rows:
            continue
        ng += 1
        pick = min(rows, key=lambda f: rule_key(f, chain, tie))
        if not pick['good']:
            fails.append((g, pick))
    if verbose:
        print('  rule %-40s tie=%-3s fails=%d / graphs=%d' %
              ('+'.join(chain), tie, len(fails), ng))
    return fails, ng


CLAUSE_DEFS = [
    ('A bridge', lambda f: f['nonbridge'] == 0),
    ('B tleaf d_t==1', lambda f: f['is_ntnt'] == 0 and f['d_t'] == 1),
    ('C d_z<=2', lambda f: f['is_ntnt'] == 0 and f['d_z'] <= 2),
    ('D NTNT min_d<=2', lambda f: f['is_ntnt'] == 1 and f['min_d'] <= 2),
    ('E NT-T dTp>dTt', lambda f: f['is_ntnt'] == 0 and f['dTdiff'] < 0),
    ('F NTNT max_d<=4', lambda f: f['is_ntnt'] == 1 and f['max_d'] <= 4),
    ('G NT-T d_z<=2 & tnb<=2', lambda f: f['is_ntnt'] == 0 and f['d_z'] <= 2 and f['tnb'] <= 2),
    ('H NT-T tnb==1', lambda f: f['is_ntnt'] == 0 and f['tnb'] == 1),
]


def clause_stats(G, tag=''):
    RR = rule_rows(G, only_bad=False)
    rows = [f for g, rs in RR for f in rs]
    badg = [g for g, rs in RR if any(not f['good'] for f in rs)]
    print('=== clause stats [%s]: graphs=%d rows=%d edges_bad=%d badGraphs=%d ===' %
          (tag, len(RR), len(rows), sum(1 for f in rows if not f['good']), len(badg)))
    out = {}
    for name, P in CLAUSE_DEFS:
        fp = sum(1 for f in rows if P(f) and not f['good'])
        tp = sum(1 for f in rows if P(f) and f['good'])
        cov = sum(1 for g, rs in RR if any(P(f) for f in rs))
        cb = sum(1 for g, rs in RR if any(not f['good'] for f in rs) and any(P(f) for f in rs))
        out[name] = {'fp': fp, 'tp': tp, 'cov_graphs': cov, 'cov_bad_graphs': cb}
        print('  %-24s FP=%d TP=%d covG=%d covBadG=%d' % (name, fp, tp, cov, cb))
    union5 = CLAUSE_DEFS[:5]
    un_cov = sum(1 for g, rs in RR
                 if any(not f['good'] for f in rs) and not any(P(f) for f in rs for _, P in union5))
    un_cov6 = sum(1 for g, rs in RR
                  if any(not f['good'] for f in rs) and not any(P(f) for f in rs for _, P in CLAUSE_DEFS))
    out['_unionAE_uncovered_badG'] = un_cov
    out['_unionAH_uncovered_badG'] = un_cov6
    print('  union A-E uncovered badGraphs=%d ; union A-H uncovered=%d' % (un_cov, un_cov6))
    return out


def validation_graphs(seed=778001):
    counts = {6: 300, 7: 350, 8: 380, 9: 380, 10: 380, 11: 280}
    graphs = build_graphs(seed=seed, n5=False, counts=counts, mmax=13)
    t0 = time.time()
    G = []
    for i, (n, E) in enumerate(graphs):
        G.append(build_one(n, E))
        if (i + 1) % 250 == 0:
            print('  vbuild %d/%d (%.1fs)' % (i + 1, len(graphs), time.time() - t0), flush=True)
    print('  validation built: %d graphs, %.1fs' % (len(G), time.time() - t0))
    return G


def extend():
    with open(JSON_PATH, encoding='utf-8') as fh:
        data = json.load(fh)
    G = data['graphs']
    t0 = time.time()
    print('main dataset: graphs=%d' % len(G))
    main_cs = clause_stats(G, 'main')
    main_rule = {}
    for chain, tie in ZERO_RULES:
        fl, ng = rule_eval(G, chain, tie, verbose=True)
        main_rule['+'.join(chain) + '|' + tie] = len(fl)
    print('=== validation (new seed, n=6..11, mmax=13) ===')
    G2 = validation_graphs()
    v_cs = clause_stats(G2, 'validation')
    v_rule = {}
    v_fails = []
    for chain, tie in ZERO_RULES:
        fl, ng = rule_eval(G2, chain, tie, verbose=True)
        v_rule['+'.join(chain) + '|' + tie] = len(fl)
        for g, pick in fl:
            v_fails.append({'rule': '+'.join(chain) + '|' + tie, 'n': g['n'], 'E': g['E'],
                            'e': pick['e'], 'M': pick['M']})
    print('=== validation rule fails detail: %d ===' % len(v_fails))
    for x in v_fails[:10]:
        print('  %s n=%d e=%s M=%s E=%s' % (x['rule'], x['n'], x['e'], x['M'], x['E']))
    val = {'seed': 778001, 'graphs': len(G2),
           'rows': sum(len(g['rows']) for g in G2),
           'bad_edges': sum(1 for g in G2 for r in g['rows'] if not r['good']),
           'bad_graphs': sum(1 for g in G2 if any(not r['good'] for r in g['rows'])),
           'clauses': v_cs, 'rule_fails': v_rule, 'fail_details': v_fails[:20]}
    data['analysis'] = {'clauses_main': main_cs, 'rule_fails_main': main_rule}
    data['validation'] = val
    with open(JSON_PATH, 'w', encoding='utf-8') as fh:
        json.dump(data, fh, ensure_ascii=False, separators=(',', ':'))
    print('JSON updated (%.1f KB) in %.1fs' % (os.path.getsize(JSON_PATH) / 1024.0, time.time() - t0))
    print('summary:', json.dumps({'main_rule': main_rule, 'val_rule': v_rule,
                                  'val_clauses': v_cs}, ensure_ascii=False)[:1600])



# ---------- 规则枚举 + 三集验证 ----------

def slim_graph(g):
    return {'n': g['n'], 'E': g['E'],
            'rows': [{k: v for k, v in r.items() if k not in ('x', 'y')} for r in g['rows']]}


def validation_graphs2(seed, counts, mmax=13):
    graphs = build_graphs(seed=seed, n5=False, counts=counts, mmax=mmax)
    t0 = time.time()
    G = []
    for i, (n, E) in enumerate(graphs):
        G.append(build_one(n, E))
        if (i + 1) % 400 == 0:
            print('  vbuild %d/%d (%.1fs)' % (i + 1, len(graphs), time.time() - t0), flush=True)
    print('  built: %d graphs, %.1fs' % (len(G), time.time() - t0))
    return G


def get_val(data, key, seed, counts, mmax=13):
    if key in data:
        G = data[key]
        print('  reuse %s: %d graphs (cached)' % (key, len(G)))
        return G
    G = validation_graphs2(seed, counts, mmax)
    data[key] = [slim_graph(g) for g in G]
    return G


def rule_matrix(G):
    RR = rule_rows(G, only_bad=False)
    graphs = []
    for g, rs in RR:
        if not rs:
            continue
        vals = [tuple(f[name] for name in RULE_FEATS) for f in rs]
        es = [f['e'] for f in rs]
        goods = [f['good'] for f in rs]
        graphs.append((g, vals, es, goods))
    return graphs


def count_fails(GM, chain, tie):
    idx = [RULE_FEATS.index(x) for x in chain]
    nf = 0
    for g, vals, es, goods in GM:
        if all(goods):
            continue
        best = None
        bi = 0
        for i, v in enumerate(vals):
            k = tuple(v[j] for j in idx)
            k = k + ((es[i],) if tie == 'lex' else (tuple(-x for x in es[i]),))
            if best is None or k < best:
                best = k
                bi = i
        if not goods[bi]:
            nf += 1
    return nf


def enumerate_rules(Gdevs, dev_pen=6, max_print=40):
    """Gdevs=[(tag, G)]；返回在**每个** dev 集上都 0 失败的规则。"""
    GMs = [(tag, rule_matrix(G)) for tag, G in Gdevs]
    def fs(chain, tie):
        return tuple(count_fails(GM, chain, tie) for tag, GM in GMs)
    print('=== enumerate rules: dev sets %s ===' % [(t, len(g)) for t, g in Gdevs])
    out = []
    d1 = []
    for ft in RULE_FEATS:
        for tie in ('lex', 'rev'):
            f1 = fs((ft,), tie)
            d1.append(((ft,), tie, f1))
            if max(f1) == 0:
                out.append(((ft,), tie, f1))
    print('  depth1 zero-fail: %d' % len(out))
    d2 = []
    for c, tie, f1 in d1:
        for ft in RULE_FEATS:
            if ft in c:
                continue
            for t2 in ('lex', 'rev'):
                c2 = c + (ft,)
                f2 = fs(c2, t2)
                d2.append((c2, t2, f2))
                if max(f2) == 0:
                    out.append((c2, t2, f2))
    print('  depth<=2 zero-fail: %d' % len(out))
    pref = [x for x in d2 if max(x[2]) <= dev_pen]
    pref.sort(key=lambda z: (max(z[2]), sum(z[2])))
    print('  depth2 prefixes with max_fails<=%d: %d (extending top 80)' % (dev_pen, len(pref)))
    for c, tie, f2 in pref[:80]:
        for ft in RULE_FEATS:
            if ft in c:
                continue
            for t3 in ('lex', 'rev'):
                c3 = c + (ft,)
                f3 = fs(c3, t3)
                if max(f3) == 0:
                    out.append((c3, t3, f3))
    print('  depth<=3 zero-fail: %d' % len(out))
    out.sort(key=lambda z: (len(z[0]), z[1]))
    for c, tie, f in out[:max_print]:
        print('    %s tie=%s dev_fails=%s' % ('+'.join(c), tie, f))
    return out


def rule_details(G, chain, tie):
    RR = rule_rows(G, only_bad=False)
    fails = []
    for g, rows in RR:
        if not rows:
            continue
        pick = min(rows, key=lambda f: rule_key(f, chain, tie))
        if not pick['good']:
            fails.append({'n': g['n'], 'E': g['E'], 'e': pick['e'],
                          'd_t': pick.get('d_t'), 'd_z': pick.get('d_z'),
                          'tnb': pick.get('tnb'), 'pnb': pick.get('pnb'),
                          'dTdiff': pick.get('dTdiff'), 'min_d': pick.get('min_d'),
                          'is_ntnt': pick.get('is_ntnt')})
    return fails


def extend2():
    with open(JSON_PATH, encoding='utf-8') as fh:
        data = json.load(fh)
    G = data['graphs']
    t0 = time.time()
    n_all = sum(1 for g in G if g['rows'])
    print('main: graphs=%d with_avail=%d rows=%d bad=%d' %
          (len(G), n_all, sum(len(g['rows']) for g in G),
           sum(1 for g in G for r in g['rows'] if not r['good'])))
    G1 = get_val(data, 'val1_graphs', 778001, {6: 300, 7: 350, 8: 380, 9: 380, 10: 380, 11: 280})
    G2 = get_val(data, 'val2_graphs', 990331, {6: 360, 7: 400, 8: 420, 9: 420, 10: 420, 11: 320})
    sets = [('main', G), ('val1', G1), ('val2', G2)]
    for tag, GG in sets:
        print('  [%s] graphs=%d rows=%d bad=%d badG=%d' %
              (tag, len(GG), sum(len(g['rows']) for g in GG),
               sum(1 for g in GG for r in g['rows'] if not r['good']),
               sum(1 for g in GG if any(not r['good'] for r in g['rows']))))
        clause_stats(GG, tag)
    # 已知 6 条规则的失败计数
    print('=== known ZERO_RULES on three sets ===')
    known = {}
    for chain, tie in ZERO_RULES:
        row = {}
        for tag, GG in sets:
            row[tag] = count_fails(rule_matrix(GG), chain, tie)
        known['+'.join(chain) + '|' + tie] = row
        print('  %-40s %s' % ('+'.join(chain) + '|' + tie, row))
    # 在 main+val1 上枚举 0 失败规则，再在 val2 上检验
    out = enumerate_rules([('main', G), ('val1', G1)])
    print('=== test all %d candidate rules on val2 (held out) ===' % len(out))
    GM2 = rule_matrix(G2)
    surv = []
    for c, tie, devf in out:
        nf = count_fails(GM2, c, tie)
        if nf == 0:
            surv.append((c, tie))
    print('  rules with 0 fails on val2: %d' % len(surv))
    for c, tie in surv[:30]:
        print('    %s tie=%s' % ('+'.join(c), tie))
    # 最优候选（若枚举为空则用已知规则）
    cand = out[0][0:2] if out else ZERO_RULES[0]
    res = {'known': known, 'n_candidates_dev0': len(out),
           'candidates_zero_fail': [[list(c), tie] for c, tie in surv],
           'candidates_dev0': [[list(c), tie] for c, tie, _ in out[:200]]}
    data['analysis2'] = res
    data['validation2'] = {
        'main': {'graphs': len(G), 'rows': sum(len(g['rows']) for g in G),
                 'bad': sum(1 for g in G for r in g['rows'] if not r['good'])},
        'val1': {'graphs': len(G1), 'rows': sum(len(g['rows']) for g in G1),
                 'bad': sum(1 for g in G1 for r in g['rows'] if not r['good'])},
        'val2': {'graphs': len(G2), 'rows': sum(len(g['rows']) for g in G2),
                 'bad': sum(1 for g in G2 for r in g['rows'] if not r['good'])}}
    if surv:
        c, tie = surv[0]
        det = rule_details(G2, c, tie)
        data['validation2']['best_rule'] = {'chain': list(c), 'tie': tie,
                                            'fails_main': known.get('+'.join(c) + '|' + tie, {}).get('main'),
                                            'fails_val1': known.get('+'.join(c) + '|' + tie, {}).get('val1'),
                                            'fails_val2': 0,
                                            'val2_graphs': len(G2), 'val2_edges': sum(len(g['rows']) for g in G2)}
    with open(JSON_PATH, 'w', encoding='utf-8') as fh:
        json.dump(data, fh, ensure_ascii=False, separators=(',', ':'))
    print('JSON %.1f KB  total %.1fs' % (os.path.getsize(JSON_PATH) / 1024.0, time.time() - t0))



# ---------- 覆盖扫描：FP=0 谓词库 + 贪心覆盖 ----------

def pred_lib():
    P = {}
    P['A bridge'] = lambda f: f['nonbridge'] == 0
    P['B t_d1 (t-leaf)'] = lambda f: f['is_ntnt'] == 0 and f['d_t'] <= 1
    P['C d_z<=2'] = lambda f: f['is_ntnt'] == 0 and f['d_z'] <= 2
    P['D NTNT min_d<=2'] = lambda f: f['is_ntnt'] == 1 and f['min_d'] <= 2
    P['E dTp>dTt'] = lambda f: f['is_ntnt'] == 0 and f['dTdiff'] < 0
    P['E2 NTNT dTp... n/a'] = lambda f: False
    P['F pnb=0'] = lambda f: f['is_ntnt'] == 0 and f['pnb'] == 0
    P['G tnb<=2'] = lambda f: f['is_ntnt'] == 0 and f['tnb'] <= 2
    P['H tnb<=1'] = lambda f: f['is_ntnt'] == 0 and f['tnb'] <= 1
    P['I d_nt_t==0'] = lambda f: f['is_ntnt'] == 0 and f['d_nt_t'] == 0
    P['J d_nt_z==1'] = lambda f: f['is_ntnt'] == 0 and f['d_nt_z'] == 1
    P['K dsum<=5'] = lambda f: f['dsum'] <= 5
    P['L NTNT max_d<=3'] = lambda f: f['is_ntnt'] == 1 and f['max_d'] <= 3
    P['M NTNT max_d<=4'] = lambda f: f['is_ntnt'] == 1 and f['max_d'] <= 4
    P['N NTNT tnb<=2'] = lambda f: f['is_ntnt'] == 1 and f['tnb'] <= 2
    P['O NTNT tnb<=3'] = lambda f: f['is_ntnt'] == 1 and f['tnb'] <= 3
    P['P d_z<=2 & tnb<=2'] = lambda f: f['is_ntnt'] == 0 and f['d_z'] <= 2 and f['tnb'] <= 2
    P['Q d_z<=2 & pnb=0'] = lambda f: f['is_ntnt'] == 0 and f['d_z'] <= 2 and f['pnb'] == 0
    P['R dTp>dTt & pnb=0'] = lambda f: f['is_ntnt'] == 0 and f['dTdiff'] < 0 and f['pnb'] == 0
    P['S dTp>dTt & d_t>=1'] = lambda f: f['is_ntnt'] == 0 and f['dTdiff'] < 0 and f['d_t'] >= 1
    P['T d_partner>d_t'] = lambda f: f['is_ntnt'] == 0 and f['d_partner'] > f['d_t']
    P['U dpm>=1'] = lambda f: f['is_ntnt'] == 0 and f['dpm'] >= 1
    P['V cn_t_p==0'] = lambda f: f['is_ntnt'] == 0 and f['cn_t_p'] == 0
    P['W dT_t==0'] = lambda f: f['is_ntnt'] == 0 and f['dT_t'] == 0
    P['X dT_partner>=1'] = lambda f: f['is_ntnt'] == 0 and f['dT_partner'] >= -1 and f['dTdiff'] < 0
    P['Y NTNT min_d<=2 & max_d<=4'] = lambda f: f['is_ntnt'] == 1 and f['min_d'] <= 2 and f['max_d'] <= 4
    P['Z NTNT min_d<=2 | dsum<=5'] = lambda f: (f['is_ntnt'] == 1 and f['min_d'] <= 2) or f['dsum'] <= 5
    return P


def cover3(verbose_graphs=4):
    with open(JSON_PATH, encoding='utf-8') as fh:
        data = json.load(fh)
    sets = [('main', data['graphs']),
            ('val1', data['val1_graphs']),
            ('val2', data['val2_graphs'])]
    PL = pred_lib()
    agg = {}
    allg = []
    for tag, G in sets:
        RR = rule_rows(G, only_bad=False)
        allg.append((tag, RR))
        rows = [f for g, rs in RR for f in rs]
        navail = sum(1 for g, rs in RR if rs)
        badg = sum(1 for g, rs in RR if any(not f['good'] for f in rs))
        print('=== [%s] graphs=%d with_avail=%d rows=%d badEdges=%d badGraphs=%d ===' %
              (tag, len(RR), navail, len(rows), sum(1 for f in rows if not f['good']), badg))
        for nm, P in PL.items():
            fp = sum(1 for f in rows if P(f) and not f['good'])
            tp = sum(1 for f in rows if P(f) and f['good'])
            cov = sum(1 for g, rs in RR if rs and any(P(f) for f in rs))
            d = agg.setdefault(nm, {'fp': 0, 'tp': 0, 'cov': {}})
            d['fp'] += fp
            d['tp'] += tp
            d['cov'][tag] = cov
            if fp == 0 and tp > 0:
                print('  %-26s FP=0 TP=%-5d covG=%-4d (%.1f%% of avail)' %
                      (nm, tp, cov, 100.0 * cov / max(navail, 1)))
    # 贪心覆盖（全体三集合并，仅 FP=0 谓词）
    zero = [(nm, d) for nm, d in agg.items() if d['fp'] == 0 and d['tp'] > 0]
    print('=== greedy cover using %d FP=0 predicates (target: all graphs with available edges) ===' % len(zero))
    graphs_all = [(tag, g, rs) for tag, RR in allg for g, rs in RR if rs]
    tot = len(graphs_all)
    covered = set()
    chosen = []
    while True:
        best = None
        for nm, P in PL.items():
            if nm in [c[0] for c in chosen]:
                continue
            if agg[nm]['fp'] != 0:
                continue
            newc = sum(1 for i, (tag, g, rs) in enumerate(graphs_all)
                       if i not in covered and any(P(f) for f in rs))
            if best is None or newc > best[1]:
                best = (nm, newc)
        if best is None or best[1] == 0:
            break
        nm, newc = best
        P = PL[nm]
        chosen.append((nm, newc))
        for i, (tag, g, rs) in enumerate(graphs_all):
            if i not in covered and any(P(f) for f in rs):
                covered.add(i)
        print('  + %-26s new=%-5d total_covered=%d/%d (%.1f%%)' %
              (nm, newc, len(covered), tot, 100.0 * len(covered) / tot))
        if len(covered) == tot:
            break
    print('  coverage final: %d/%d = %.2f%%' % (len(covered), tot, 100.0 * len(covered) / tot))
    # 未被覆盖图：主要看是否有坏边
    unc = [graphs_all[i] for i in range(len(graphs_all)) if i not in covered]
    print('  uncovered graphs=%d ; of which contain bad edges=%d' %
          (len(unc), sum(1 for tag, g, rs in unc if any(not f['good'] for f in rs))))
    for tag, g, rs in [x for x in unc if any(not f['good'] for f in x[2])][:verbose_graphs]:
        print('   UNCOV %s n=%d m=%d E=%s nc=%d' % (tag, g['n'], g['m'], g['E'], g.get('nc')))
        for f in rs:
            print('      e=%s tt=%d good=%d d_t=%s d_z=%s tnb=%s pnb=%s dTdiff=%s dsum=%s d_nt_t=%s' %
                  (f['e'], f['is_ntnt'], f['good'], f.get('d_t'), f.get('d_z'), f.get('tnb'),
                   f.get('pnb'), f.get('dTdiff'), f.get('dsum'), f.get('d_nt_t')))
    out = {'preds': {nm: {'fp': d['fp'], 'tp': d['tp'], 'cov': d['cov']} for nm, d in agg.items()},
           'greedy_cover': chosen, 'covered': len(covered), 'total_graphs_avail': tot}
    data['cover'] = out
    with open(JSON_PATH, 'w', encoding='utf-8') as fh:
        json.dump(data, fh, ensure_ascii=False, separators=(',', ':'))
    return out



# ---------- 硬核（A-D 证书未覆盖）结构与分层判据 ----------

CERT_AD = [
    ('A', lambda f: f['nonbridge'] == 0),
    ('B', lambda f: f['is_ntnt'] == 0 and f['d_t'] <= 1),
    ('C', lambda f: f['is_ntnt'] == 0 and f['d_z'] <= 2),
    ('D', lambda f: f['is_ntnt'] == 1 and f['min_d'] <= 2),
]


def hard_data():
    with open(JSON_PATH, encoding='utf-8') as fh:
        data = json.load(fh)
    sets = [('main', data['graphs']), ('val1', data['val1_graphs']), ('val2', data['val2_graphs'])]
    FE = ['nonbridge', 'nontleaf', 'd_z', 'd_t', 'pnb', 'dTdiff', 'tnb', 'd_nt_z',
          'd_nt_t', 'min_d', 'dsum', 'max_d', 'd_partner', 'dpm', 'cn_t_p',
          'dT_t', 'dT_partner']
    allrows = []
    pops = []
    for tag, G in sets:
        RR = rule_rows(G, only_bad=False)
        rows = []
        for g, rs in RR:
            for f in rs:
                f['tag'] = tag
                f['g'] = g
                rows.append(f)
        allrows.extend(rows)
        # 硬核 = 无 A-D 证书边 且含坏边
        HC = []
        for g, rs in RR:
            if not rs:
                continue
            has_cert = any(P(f) for f in rs for _, P in CERT_AD)
            if not has_cert and any(not f['good'] for f in rs):
                HC.append((tag, g, rs))
        pops.extend(HC)
        print('[%s] rows=%d HC(bad,no-cert) graphs=%d' % (tag, len(rows), len(HC)))
    bad = [f for f in allrows if not f['good']]
    good = [f for f in allrows if f['good']]
    print('=== global rows=%d bad=%d ===' % (len(allrows), len(bad)))
    # 坏边分类
    print('bad edges: NT-T=%d NT-NT=%d TT=%d' %
          (sum(1 for f in bad if f['is_ntnt'] == 0),
           sum(1 for f in bad if f['is_ntnt'] == 1), 0))
    print('bad edges per graph distribution:', end=' ')
    from collections import Counter
    cnt = Counter()
    for tag, G in sets:
        for g in G:
            nb = sum(1 for r in g['rows'] if not r['good'])
            if nb:
                cnt[nb] += 1
    print(sorted(cnt.items()))
    # 硬核 pop 行统计
    h_rows = [f for tag, g, rs in pops for f in rs]
    print('=== HCpop: graphs=%d rows=%d bad_rows=%d ===' %
          (len(pops), len(h_rows), sum(1 for f in h_rows if not f['good'])))
    # 逐特征区分度
    print('  feat            bad_mean  good_d1_mean  |  bad range       good range')
    for ft in FE:
        bv = [f[ft] for f in h_rows if not f['good']]
        gv = [f[ft] for f in h_rows if f['good']]
        if not bv or not gv:
            continue
        print('  %-14s %8.2f %8.2f       |  %s  %s' %
              (ft, sum(bv) * 1.0 / len(bv), sum(gv) * 1.0 / len(gv),
               (min(bv), max(bv)), (min(gv), max(gv))))
    # 在 HCpop 内搜索单谓词：fp=0 且覆盖图
    print('=== HCpop predicates with FP=0 (inside pop) and coverage ===')
    cands = []
    for ft in FE:
        vals = sorted(set(f[ft] for f in h_rows))
        ths = vals[:6] + vals[-6:] if len(vals) > 12 else vals
        for th in ths:
            for op, name in ((lambda f, ft=ft, th=th: f[ft] <= th, '<='),
                             (lambda f, ft=ft, th=th: f[ft] >= th, '>=')):
                fp = sum(1 for f in h_rows if op(f) and not f['good'])
                tp = sum(1 for f in h_rows if op(f) and f['good'])
                cov = sum(1 for tag, g, rs in pops if any(op(f) for f in rs))
                if fp == 0 and tp > 0:
                    cands.append((cov, tp, ft + name + str(th)))
    cands.sort(reverse=True)
    for cov, tp, nm in cands[:18]:
        print('   %-24s covHG=%-3d/%d TP=%d' % (nm, cov, len(pops), tp))
    # 分层：HCpop 内 E 谓词
    for nm, P in [('E dTp>dTt', lambda f: f['is_ntnt'] == 0 and f['dTdiff'] < 0),
                  ('E2 dTp>=dTt', lambda f: f['is_ntnt'] == 0 and f['dTdiff'] <= 0),
                  ('p1 NT-T pnb=1', lambda f: f['is_ntnt'] == 0 and f['pnb'] == 1),
                  ('p0 NT-T pnb=0', lambda f: f['is_ntnt'] == 0 and f['pnb'] == 0),
                  ('nleaf nontleaf=0', lambda f: f['nontleaf'] == 0)]:
        fp = sum(1 for f in h_rows if P(f) and not f['good'])
        tp = sum(1 for f in h_rows if P(f) and f['good'])
        cov = sum(1 for tag, g, rs in pops if any(P(f) for f in rs))
        print('   LAYER %-18s HCpop FP=%d TP=%d cov=%d/%d' % (nm, fp, tp, cov, len(pops)))
    # 例子
    print('=== examples (HC pop) ===')
    for tag, g, rs in pops[:6]:
        print(' %s n=%d m=%d E=%s' % (tag, g['n'], len(g['E']), g['E']))
        for f in rs:
            print('    e=%s good=%d ntnt=%d d_t=%s d_z=%s tnb=%s pnb=%s dTdiff=%s dsum=%s nontleaf=%s' %
                  (f['e'], f['good'], f['is_ntnt'], f.get('d_t'), f.get('d_z'),
                   f.get('tnb'), f.get('pnb'), f.get('dTdiff'), f.get('dsum'), f.get('nontleaf')))
    data['hardcore_pop'] = {'graphs': len(pops),
                            'rows': len(h_rows),
                            'bad_rows': sum(1 for f in h_rows if not f['good']),
                            'pred_candidates': [[nm, cov, tp] for cov, tp, nm in cands[:40]]}
    with open(JSON_PATH, 'w', encoding='utf-8') as fh:
        json.dump(data, fh, ensure_ascii=False, separators=(',', ':'))



# ---------- 硬核残差（无 E 边）结构与判据 ----------

def resid():
    with open(JSON_PATH, encoding='utf-8') as fh:
        data = json.load(fh)
    sets = [('main', data['graphs']), ('val1', data['val1_graphs']), ('val2', data['val2_graphs'])]
    Epr = lambda f: f['is_ntnt'] == 0 and f['dTdiff'] < 0
    pops = []
    for tag, G in sets:
        RR = rule_rows(G, only_bad=False)
        for g, rs in RR:
            if not rs:
                continue
            has_cert = any(P(f) for f in rs for _, P in CERT_AD)
            if has_cert or not any(not f['good'] for f in rs):
                continue
            pops.append((tag, g, rs, any(Epr(f) for f in rs)))
    print('HCpop graphs=%d ; with E edge=%d ; residual(no E)=%d' %
          (len(pops), sum(1 for x in pops if x[3]), sum(1 for x in pops if not x[3])))
    res = [x for x in pops if not x[3]]
    # 列联表：dTdiff 桶 × pnb × good
    from collections import Counter
    tab = Counter()
    for tag, g, rs, hE in pops:
        for f in rs:
            if f['is_ntnt'] != 0:
                continue
            b = -1 if f['dTdiff'] < 0 else (0 if f['dTdiff'] == 0 else 1)
            tab[(b, f['pnb'], f['good'])] += 1
    print('=== HCpop NT-T contingency (dTdiff bucket, pnb, good) ===')
    for b in (-1, 0, 1):
        for p in (0, 1):
            nb = tab[(b, p, False)]
            ng = tab[(b, p, True)]
            print('  dTdiff%s pnb=%d : bad=%-4d good=%-4d' % ({-1: '<0', 0: '=0', 1: '>0'}[b], p, nb, ng))
    # NT-NT 情况
    t2 = Counter()
    for tag, g, rs, hE in pops:
        for f in rs:
            if f['is_ntnt'] == 1:
                t2[f['good']] += 1
    print('  NT-NT in HCpop: bad=%d good=%d' % (t2[False], t2[True]))
    print('=== residual graphs: %d (by set: %s) ===' %
          (len(res), {t: sum(1 for x in res if x[0] == t) for t in ('main', 'val1', 'val2')}))
    for tag, g, rs, _h in res[:10]:
        print(' RES %s n=%d m=%d nc=%d E=%s' % (tag, g['n'], len(g['E']), g.get('nc', -1), g['E']))
        for f in rs:
            print('    e=%s good=%d ntnt=%d d_t=%s d_z=%s pnb=%s dTdiff=%s tnb=%s dsum=%s' %
                  (f['e'], f['good'], f['is_ntnt'], f.get('d_t'), f.get('d_z'),
                   f.get('pnb'), f.get('dTdiff'), f.get('tnb'), f.get('dsum')))
    # 残差群体内：找 FP=0 且覆盖面大的谓词
    h_rows = [f for tag, g, rs, _h in res for f in rs]
    print('residual rows=%d bad=%d' % (len(h_rows), sum(1 for f in h_rows if not f['good'])))
    FE = ['d_z', 'd_t', 'pnb', 'dTdiff', 'tnb', 'd_nt_z', 'd_nt_t', 'min_d', 'dsum',
          'max_d', 'd_partner', 'dpm', 'cn_t_p', 'dT_t', 'dT_partner', 'nontleaf']
    cands = []
    for ft in FE:
        vals = sorted(set(f[ft] for f in h_rows))
        for th in vals:
            for opname in ('<=', '>='):
                op = (lambda f, ft=ft, th=th: f[ft] <= th) if opname == '<=' else (lambda f, ft=ft, th=th: f[ft] >= th)
                fp = sum(1 for f in h_rows if op(f) and not f['good'])
                tp = sum(1 for f in h_rows if op(f) and f['good'])
                cov = sum(1 for tag, g, rs, _h in res if any(op(f) for f in rs))
                if fp == 0 and tp > 0:
                    cands.append((cov, tp, ft + opname + str(th)))
    cands.sort(reverse=True)
    print('=== residual predicates FP=0 (inside residual) ===')
    for cov, tp, nm in cands[:20]:
        print('   %-24s covResG=%-3d/%d TP=%d' % (nm, cov, len(res), tp))
    tot_bad = sum(1 for f in h_rows if not f['good'])
    print('residual bad rows=%d (%.1f%% of HCpop bad=%d)' %
          (tot_bad, 100.0 * tot_bad / 351, 351))
    data['residual'] = {'graphs': len(res),
                        'by_set': {t: sum(1 for x in res if x[0] == t) for t in ('main', 'val1', 'val2')},
                        'rows': len(h_rows), 'bad_rows': tot_bad,
                        'contingency': {str(k): v for k, v in tab.items()},
                        'preds': [[nm, cov, tp] for cov, tp, nm in cands[:30]]}
    with open(JSON_PATH, 'w', encoding='utf-8') as fh:
        json.dump(data, fh, ensure_ascii=False, separators=(',', ':'))



# ---------- D1/D2 角色（X1,X2 符号）判据 ----------

def sgn(p):
    """返回 (有无负系数, 是否为零多项式, 最低非零系数符号)。"""
    p = trim(list(p))
    if all(x == 0 for x in p):
        return (0, 1, 0)
    nz = [x for x in p if x != 0]
    return (1 if any(x < 0 for x in nz) else 0, 0, 1 if nz[0] > 0 else -1)


def xrole():
    with open(JSON_PATH, encoding='utf-8') as fh:
        data = json.load(fh)
    sets = [('main', data['graphs']), ('val1', data['val1_graphs']), ('val2', data['val2_graphs'])]
    Epr = lambda f: f['is_ntnt'] == 0 and f['dTdiff'] < 0
    allrows = []
    hcp = []
    for tag, G in sets:
        for g in G:
            rs = g['rows']
            if not rs:
                continue
            has_cert = False
            for r in rs:
                pass
            # 用 rule_rows 特征复算
            rr = rule_rows([g], only_bad=False)[0][1]
            has_cert = any(P(fx) for fx in rr for _, P in CERT_AD)
            for r, fx in zip(rs, rr):
                s1 = sgn(r['X1'])
                s2 = sgn(r['X2'])
                d = {'tag': tag, 'g': g, 'e': tuple(r['e']), 'good': r['good'],
                     'ntnt': r['tt'] == 0, 'x1neg': s1[0], 'x1z': s1[1], 'x1s': s1[2],
                     'x2neg': s2[0], 'x2z': s2[1], 'x2s': s2[2],
                     'cert_ad': has_cert, 'M': r['M'],
                     'dTdiff': fx['dTdiff'], 'pnb': fx['pnb'], 'd_t': fx.get('d_t'),
                     'd_z': fx.get('d_z'), 'tnb': fx.get('tnb')}
                allrows.append(d)
                if (not has_cert) and any(not x['good'] for x in rr):
                    hcp.append((fx, d))
    bad = [d for d in allrows if not d['good']]
    print('=== rows=%d bad=%d ; bad edges X1/X2 sign patterns ===' % (len(allrows), len(bad)))
    from collections import Counter
    c1 = Counter((d['x1neg'], d['x1z'], d['x1s']) for d in allrows)
    cb = Counter((d['x1neg'], d['x1z'], d['x1s']) for d in bad)
    cg = Counter((d['x1neg'], d['x1z'], d['x1s']) for d in allrows if d['good'])
    print('  X1 pattern (neg,zero,firstsign): all/bad/good')
    for k in sorted(c1):
        print('    %s : %d / %d / %d' % (k, c1[k], cb.get(k, 0), cg.get(k, 0)))
    c2 = Counter((d['x2neg'], d['x2z'], d['x2s']) for d in allrows)
    cb2 = Counter((d['x2neg'], d['x2z'], d['x2s']) for d in bad)
    cg2 = Counter((d['x2neg'], d['x2z'], d['x2s']) for d in allrows if d['good'])
    print('  X2 pattern: all/bad/good')
    for k in sorted(c2):
        print('    %s : %d / %d / %d' % (k, c2[k], cb2.get(k, 0), cg2.get(k, 0)))
    # 候选谓词
    print('=== X-role predicates: global FP / TP / coverage ===')
    cands = {
        'X1 nonneg (no neg coeff)': lambda d: d['x1neg'] == 0,
        'X1 zero': lambda d: d['x1z'] == 1,
        'X2 zero': lambda d: d['x2z'] == 1,
        'X1z or X2z': lambda d: d['x1z'] == 1 or d['x2z'] == 1,
        'X1 nonneg & X2 nonneg': lambda d: d['x1neg'] == 0 and d['x2neg'] == 0,
        'X1neg==X2neg': lambda d: d['x1neg'] == d['x2neg'],
        'not(X1neg & X2neg)': lambda d: not (d['x1neg'] == 1 and d['x2neg'] == 1),
        'X1neg & X2z': lambda d: d['x1neg'] == 1 and d['x2z'] == 1,
        'X1z & X2neg': lambda d: d['x1z'] == 1 and d['x2neg'] == 1,
        'X1neg only (X2 nonneg)': lambda d: d['x1neg'] == 1 and d['x2neg'] == 0,
    }
    navail = len({(d['tag'], tuple(map(tuple, d['g']['E']))) for d in allrows})
    for nm, P in cands.items():
        fp = sum(1 for d in allrows if P(d) and not d['good'])
        tp = sum(1 for d in allrows if P(d) and d['good'])
        gflag = set()
        for d in allrows:
            if P(d):
                gflag.add((d['tag'], id(d['g'])))
        cov = len(gflag)
        print('  %-28s FP=%-4d TP=%-5d covG=%d' % (nm, fp, tp, cov))
    # HCpop 内在 X-role 上的分布
    print('=== HCpop (no A-D cert, has bad) X-role ===')
    print('  rows=%d bad=%d' % (len(hcp), sum(1 for fx, d in hcp if not d['good'])))
    for nm, P in list(cands.items())[:8]:
        fp = sum(1 for fx, d in hcp if P(d) and not d['good'])
        tp = sum(1 for fx, d in hcp if P(d) and d['good'])
        print('   %-28s HCpop FP=%d TP=%d' % (nm, fp, tp))
    # 残差图上：坏边/好边的 X pattern
    print('=== residual graphs rows (X1,X2,neg,M truncated) ===')
    Epr2 = lambda fx: fx['is_ntnt'] == 0 and fx['dTdiff'] < 0
    resid_rows = []
    seen = set()
    for tag, G in sets:
        for g in G:
            rs = rule_rows([g], only_bad=False)[0][1]
            if not rs:
                continue
            has_cert = any(P(fx) for fx in rs for _, P in CERT_AD)
            if has_cert or not any(not fx['good'] for fx in rs):
                continue
            if any(Epr2(fx) for fx in rs):
                continue
            for r, fx in zip(g['rows'], rs):
                resid_rows.append((tag, g, r, fx))
    print('  rows=%d bad=%d' % (len(resid_rows), sum(1 for _, _, r, fx in resid_rows if not fx['good'])))
    cbad = Counter((sgn(r['X1'])[0], sgn(r['X1'])[1], sgn(r['X2'])[0], sgn(r['X2'])[1])
                   for tag, g, r, fx in resid_rows if not fx['good'])
    cgood = Counter((sgn(r['X1'])[0], sgn(r['X1'])[1], sgn(r['X2'])[0], sgn(r['X2'])[1])
                    for tag, g, r, fx in resid_rows if fx['good'])
    print('  (X1neg,X1z,X2neg,X2z): bad / good')
    for k in sorted(set(cbad) | set(cgood)):
        print('    %s : %d / %d' % (k, cbad.get(k, 0), cgood.get(k, 0)))
    for tag, g, r, fx in resid_rows[:14]:
        print('   %s e=%s good=%d ntnt=%d X1=%s X2=%s M=%s' %
              (tag, r['e'], fx['good'], fx['is_ntnt'], r['X1'], r['X2'], r['M'][:8]))



# ---------- X1/X2 符号模式的联合表与条件化判据 ----------

def xstat(p):
    """0 = 非负(可含零) 1 = 有负系数 2 = 恒零；负=1 优先于零。"""
    p = trim(list(p))
    nz = [x for x in p if x != 0]
    if not nz:
        return 2
    return 1 if any(x < 0 for x in nz) else 0


def xrole2():
    with open(JSON_PATH, encoding='utf-8') as fh:
        data = json.load(fh)
    sets = [('main', data['graphs']), ('val1', data['val1_graphs']), ('val2', data['val2_graphs'])]
    ALL, HCP, RES = [], [], []
    for tag, G in sets:
        for g in G:
            rs = rule_rows([g], only_bad=False)[0][1]
            if not rs:
                continue
            has_cert = any(P(fx) for fx in rs for _, P in CERT_AD)
            Epr = any(fx['is_ntnt'] == 0 and fx['dTdiff'] < 0 for fx in rs)
            bad_any = any(not fx['good'] for fx in rs)
            pop = 'all'
            if (not has_cert) and bad_any:
                pop = 'hcp'
                if not Epr:
                    pop = 'res'
            for r, fx in zip(g['rows'], rs):
                d = {'tag': tag, 'id': id(g), 'pat': (xstat(r['X1']), xstat(r['X2'])),
                     'good': fx['good'], 'M': r['M'], 'E': g['E'], 'e': r['e']}
                ALL.append(d)
                if pop in ('hcp', 'res'):
                    HCP.append(d)
                if pop == 'res':
                    RES.append(d)
    print('rows: ALL=%d HCP=%d RES=%d' % (len(ALL), len(HCP), len(RES)))
    names = {0: 'nonneg', 1: 'NEG', 2: 'ZERO'}
    for nm, pop, arr in [('ALL', 'all', ALL), ('HCP', 'hcp', HCP), ('RES', 'res', RES)]:
        print('=== %s : pattern (X1,X2) bad/good ===' % nm)
        for a in range(3):
            row = []
            for b in range(3):
                bad = sum(1 for d in arr if d['pat'] == (a, b) and not d['good'])
                good = sum(1 for d in arr if d['pat'] == (a, b) and d['good'])
                if bad or good:
                    row.append('%s,%s=%d/%d' % (names[a], names[b], bad, good))
            if row:
                print('   ' + '  '.join(row))
    nmap = {(a, b): [] for a in range(3) for b in range(3)}
    for d in ALL:
        nmap[d['pat']].append(d)
    print('=== single-pattern predicates on ALL (FP / TP / covG) ===')
    for pat in sorted(nmap):
        arr = nmap[pat]
        if not arr:
            continue
        fp = sum(1 for d in arr if not d['good'])
        tp = sum(1 for d in arr if d['good'])
        cov = len({(d['tag'], d['id']) for d in arr})
        print('   %-16s FP=%-4d TP=%-5d covG=%d' % ('%s+%s' % (names[pat[0]], names[pat[1]]), fp, tp, cov))
    # 组合谓词候选
    P = {
        'BOTH NEG': lambda d: d['pat'] == (1, 1),
        'X1Z & X2NEG': lambda d: d['pat'] == (2, 1),
        'X2Z & X1NEG': lambda d: d['pat'] == (1, 2),
        'X1Z & X2NONNEGNZ': lambda d: d['pat'] == (2, 0),
        'X2Z & X1NONNEGNZ': lambda d: d['pat'] == (0, 2),
        'both nonneg both nz': lambda d: d['pat'] == (0, 0),
        'BOTH NEG | X1Z&X2NEG': lambda d: d['pat'] in ((1, 1), (2, 1)),
        'no single-neg (all but (1,0),(0,1),(1,2),(2,1))': lambda d: d['pat'] not in ((1, 0), (0, 1), (1, 2), (2, 1)),
        'not exactly-one-neg': lambda d: d['pat'] not in ((1, 0), (0, 1)),
    }
    print('=== combined predicates: ALL / HCP / RES (FP/TP/covG) ===')
    for nm, q in P.items():
        out = []
        for tagn, arr in [('all', ALL), ('hcp', HCP), ('res', RES)]:
            fp = sum(1 for d in arr if q(d) and not d['good'])
            tp = sum(1 for d in arr if q(d) and d['good'])
            cov = len({(d['tag'], d['id']) for d in arr if q(d)})
            out.append('%s FP=%d TP=%d cov=%d' % (tagn, fp, tp, cov))
        print('   %-30s %s' % (nm, ' | '.join(out)))
    # 残差图被各 clause 覆盖情况
    resg = {(d['tag'], d['id']): d for d in RES}
    tot = {}
    for key in resg:
        tot[key] = 0
    print('=== residual graph coverage by pattern clauses ===')
    for nm, q in P.items():
        keys = {(d['tag'], d['id']) for d in RES if q(d)}
        print('   %-30s covers %d/%d residual graphs' % (nm, len(keys), len(resg)))
    # 打印 residual 中 both-neg 的边作例子
    print('=== residual both-neg example rows (first 6) ===')
    cnt = 0
    for d in RES:
        if d['pat'] == (1, 1):
            print('   %s e=%s E=%s M=%s' % (d['tag'], d['e'], d['E'], d['M'][:8]))
            cnt += 1
            if cnt >= 6:
                break



# ---------- 分层选边判据（A–D + X1/X2 符号层） ----------

def xpat(r):
    return (xstat(r['X1']), xstat(r['X2']))


LAYERS = [
    ('L1:A-D', lambda fx, r: any(P(fx) for _, P in CERT_AD)),
    ('L2:X1neg&X2neg', lambda fx, r: xpat(r) == (1, 1)),
    ('L3:X1=0|X2=0 mix', lambda fx, r: xpat(r) in ((2, 1), (2, 0), (0, 2))),
    ('L4:both nonneg nz', lambda fx, r: xpat(r) == (0, 0)),
]


def xrole3():
    with open(JSON_PATH, encoding='utf-8') as fh:
        data = json.load(fh)
    sets = [('main', data['graphs']), ('val1', data['val1_graphs']), ('val2', data['val2_graphs'])]
    tot_g = tot_badg = 0
    sel_fail = 0
    level = {nm: 0 for nm, _ in LAYERS}
    level_fail = {nm: 0 for nm, _ in LAYERS}
    left = []
    patcount = {}
    for tag, G in sets:
        for g in G:
            rs = g['rows']
            if not rs:
                continue
            tot_g += 1
            hasbad = any(not r['good'] for r in rs)
            if hasbad:
                tot_badg += 1
            rr = rule_rows([g], only_bad=False)[0][1]
            pick = None
            for nm, P in LAYERS:
                for r, fx in zip(rs, rr):
                    if P(fx, r):
                        pick = (nm, r, fx)
                        break
                if pick:
                    break
            if pick is None:
                pc = {}
                for r, fx in zip(rs, rr):
                    key = '%s%s' % ('NEG' if xpat(r)[0] == 1 else ('Z' if xpat(r)[0] == 2 else 'pos'),
                                    'NEG' if xpat(r)[1] == 1 else ('Z' if xpat(r)[1] == 2 else 'pos'))
                    pc[key] = pc.get(key, 0) + 1
                left.append((tag, g, pc))
                continue
            nm, r, fx = pick
            level[nm] += 1
            if not r['good']:
                level_fail[nm] += 1
                sel_fail += 1
    print('graphs with avail edges=%d (with bad edges=%d)' % (tot_g, tot_badg))
    print('=== layered selection: graphs resolved per level, failures ===')
    for nm, _ in LAYERS:
        print('   %-20s resolves %5d graphs   failures=%d' % (nm, level[nm], level_fail[nm]))
    print('   TOTAL resolved=%d failures=%d leftover=%d' % (sum(level.values()), sel_fail, len(left)))
    print('=== leftover graphs (no layer edge) by set ===')
    from collections import Counter
    print('  ', Counter(t for t, g, pc in left))
    print('  pattern composition of leftover available edges:')
    cc = Counter()
    for tag, g, pc in left:
        for k, v in pc.items():
            cc[k] += v
    for k in sorted(cc):
        print('    %s : %d edges in %d graphs' % (k, cc[k], sum(1 for t, g, pc in left if k in pc)))
    for tag, g, pc in left[:6]:
        print('   LEFT %s n=%d m=%d E=%s' % (tag, g['n'], g['m'], g['E']))
        print('     pats=%s' % pc)
    # 也统计：A–D 证书 + BOTH NEG 覆盖了多少坏图
    for nm2, P2 in [('A-D only', LAYERS[0][1]),
                    ('A-D + L2', None),
                    ('A-D + L2 + L3', None)]:
        pass
    cnt = {'AD': 0, 'ADL2': 0, 'ADL2L3': 0, 'ADL2L3L4': 0}
    for tag, G in sets:
        for g in G:
            rs = g['rows']
            if not rs or all(r['good'] for r in rs):
                continue
            rr = rule_rows([g], only_bad=False)[0][1]
            sets_p = [(P(fx, r) for _, P in [LAYERS[0]] )]
            l1 = any(LAYERS[0][1](fx, r) for r, fx in zip(rs, rr))
            l2 = l1 or any(LAYERS[1][1](fx, r) for r, fx in zip(rs, rr))
            l3 = l2 or any(LAYERS[2][1](fx, r) for r, fx in zip(rs, rr))
            l4 = l3 or any(LAYERS[3][1](fx, r) for r, fx in zip(rs, rr))
            cnt['AD'] += 1 if l1 else 0
            cnt['ADL2'] += 1 if l2 else 0
            cnt['ADL2L3'] += 1 if l3 else 0
            cnt['ADL2L3L4'] += 1 if l4 else 0
    print('=== coverage of the %d bad-edge graphs (nested layers) ===' % tot_badg)
    for k in ['AD', 'ADL2', 'ADL2L3', 'ADL2L3L4']:
        print('   %-10s %d / %d' % (k, cnt[k], tot_badg))



# ---------- ZZ 层（X1=X2=0 → M_R=M_N）反例结构 ----------

def xrole4():
    with open(JSON_PATH, encoding='utf-8') as fh:
        data = json.load(fh)
    sets = [('main', data['graphs']), ('val1', data['val1_graphs']), ('val2', data['val2_graphs'])]
    zz_bad, zz_good = [], []
    per_graph = {}
    for tag, G in sets:
        for g in G:
            rs = g['rows']
            if not rs:
                continue
            rr = rule_rows([g], only_bad=False)[0][1]
            for r, fx in zip(rs, rr):
                if xpat(r) != (2, 2):
                    continue
                key = (tag, id(g))
                d = per_graph.setdefault(key, {'tag': tag, 'g': g, 'bad': 0, 'good': 0, 'rs': []})
                d['rs'].append((r, fx))
                if r['good']:
                    zz_good.append((tag, g, r, fx))
                    d['good'] += 1
                else:
                    zz_bad.append((tag, g, r, fx))
                    d['bad'] += 1
    print('ZZ edges: good=%d bad=%d ; graphs with ZZ edges=%d (with bad ZZ=%d)'
          % (len(zz_good), len(zz_bad), len(per_graph),
             sum(1 for k, d in per_graph.items() if d['bad'])))
    print('=== the %d bad ZZ edges ===' % len(zz_bad))
    for tag, g, r, fx in zz_bad:
        print('  %s n=%d m=%d e=%s M=%s dTdiff=%s pnb=%s d_t=%s d_z=%s tnb=%s min_d=%s dsum=%s'
              % (tag, g['n'], len(g['E']), r['e'], r['M'], fx['dTdiff'], fx['pnb'],
                 fx.get('d_t'), fx.get('d_z'), fx.get('tnb'), fx.get('min_d'), fx.get('dsum')))
        print('     E=%s' % g['E'])
    # 每图统计
    print('=== graphs with bad ZZ edges: composition ===')
    for key, d in per_graph.items():
        if d['bad']:
            print('  %s n=%d m=%d ZZ good=%d bad=%d allrows=%d' %
                  (d['tag'], d['g']['n'], len(d['g']['E']), d['good'], d['bad'], len(d['g']['rows'])))
    # ZZ 边上按可用特征找 FP=0 细分
    print('=== ZZ refinement scan (clause must have 0 bad) ===')
    feats = ['dTdiff', 'pnb', 'tnb', 'nonbridge', 'nontleaf', 'd_t', 'd_z', 'min_d', 'dsum', 'max_d',
             'd_partner', 'dpm', 'cn_t_p', 'd_nt_z', 'd_nt_t', 'dT_t', 'dT_partner']
    allzz = zz_good + zz_bad
    for fname in feats:
        vals = {}
        for tag, g, r, fx in allzz:
            v = fx.get(fname)
            bad = 0 if r['good'] else 1
            vals.setdefault(v, [0, 0])[bad] += 1
        bad_vals = sorted(v for v in vals if vals[v][1])
        if not bad_vals:
            print('  %-12s ALL clean (no bad value)' % fname)
        else:
            print('  %-12s bad values: %s' % (fname, ', '.join('%s(%d/%d)' % (v, vals[v][0], vals[v][1]) for v in bad_vals)))
    # ZZ 边上 n/m 分布：bad 与 good
    from collections import Counter
    cn_bad = Counter(g['n'] for tag, g, r, fx in zz_bad)
    cn_good = Counter(g['n'] for tag, g, r, fx in zz_good)
    print('=== ZZ bad by n ===', dict(cn_bad))
    print('=== ZZ good by n ===', dict(cn_good))



# ---------- 最终分层判据（A–D + E + X 角色层） ----------

def xrole5():
    with open(JSON_PATH, encoding='utf-8') as fh:
        data = json.load(fh)
    sets = [('main', data['graphs']), ('val1', data['val1_graphs']), ('val2', data['val2_graphs'])]
    LAYERS = [
        ('L1:cert A-D', lambda fx, r: any(P(fx) for _, P in CERT_AD)),
        ('L2:E dTdiff<0', lambda fx, r: fx['is_ntnt'] == 0 and fx['dTdiff'] < 0),
        ('L3:both NEG', lambda fx, r: xpat(r) == (1, 1)),
        ('L4:single-zero', lambda fx, r: xpat(r) in ((2, 1), (2, 0), (0, 2))),
        ('L5:both nonneg', lambda fx, r: xpat(r) == (0, 0)),
    ]
    level = {nm: 0 for nm, _ in LAYERS}
    level_fail = {nm: 0 for nm, _ in LAYERS}
    tot_g = tot_badg = 0
    left = []
    badgraph_res = 0
    for tag, G in sets:
        for g in G:
            rs = g['rows']
            if not rs:
                continue
            tot_g += 1
            hasbad = any(not r['good'] for r in rs)
            if hasbad:
                tot_badg += 1
            rr = rule_rows([g], only_bad=False)[0][1]
            pick = None
            for nm, P in LAYERS:
                for r, fx in zip(rs, rr):
                    if P(fx, r):
                        pick = (nm, r)
                        break
                if pick:
                    break
            if pick is None:
                left.append((tag, g, rr))
                continue
            nm, r = pick
            level[nm] += 1
            if not r['good']:
                level_fail[nm] += 1
            if hasbad:
                badgraph_res += 1
    print('graphs=%d bad-edge graphs=%d' % (tot_g, tot_badg))
    for nm, _ in LAYERS:
        print('   %-18s resolves %5d graphs failures=%d' % (nm, level[nm], level_fail[nm]))
    print('   TOTAL resolved=%d failures=%d leftover=%d' % (sum(level.values()), sum(level_fail.values()), len(left)))
    print('   bad-edge graphs resolved=%d / %d' % (badgraph_res, tot_badg))
    # leftover 分析：模式构成、是否有坏边、ZZ 坏边数
    from collections import Counter
    print('=== leftover %d graphs ===' % len(left))
    print('  by set:', dict(Counter(t for t, g, rr in left)))
    nb = sum(1 for t, g, rr in left if any(not fx['good'] for fx in rr))
    print('  leftover graphs containing bad edges=%d' % nb)
    pc = Counter()
    for t, g, rr in left:
        for fx in rr:
            key = '%s/%s' % ('NEG' if xstat(g['rows'][rr.index(fx)]['X1']) == 1 else ('Z' if xstat(g['rows'][rr.index(fx)]['X1']) == 2 else 'pos'),
                             'NEG' if xstat(g['rows'][rr.index(fx)]['X2']) == 1 else ('Z' if xstat(g['rows'][rr.index(fx)]['X2']) == 2 else 'pos'))
            pc[key] += 1
    print('  available-edge X patterns in leftover:', dict(pc))
    zzbad = 0
    for t, g, rr in left:
        for r, fx in zip(g['rows'], rr):
            if xpat(r) == (2, 2) and not fx['good']:
                zzbad += 1
    print('  bad ZZ edges in leftover=%d' % zzbad)
    for t, g, rr in left[:4]:
        print('   LEFT %s n=%d m=%d E=%s' % (t, g['n'], len(g['E']), g['E']))
        for r, fx in list(zip(g['rows'], rr))[:4]:
            print('      e=%s good=%d pat=%s M=%s' % (r['e'], fx['good'], xpat(r), r['M'][:8]))



# ---------- 残差（leftover）细节 + ZZ 反例最小例 ----------

def xrole6():
    with open(JSON_PATH, encoding='utf-8') as fh:
        data = json.load(fh)
    sets = [('main', data['graphs']), ('val1', data['val1_graphs']), ('val2', data['val2_graphs'])]
    LAYERS = [
        ('L1:cert A-D', lambda fx, r: any(P(fx) for _, P in CERT_AD)),
        ('L2:E dTdiff<0', lambda fx, r: fx['is_ntnt'] == 0 and fx['dTdiff'] < 0),
        ('L3:both NEG', lambda fx, r: xpat(r) == (1, 1)),
        ('L4:single-zero', lambda fx, r: xpat(r) in ((2, 1), (2, 0), (0, 2))),
        ('L5:both nonneg', lambda fx, r: xpat(r) == (0, 0)),
    ]
    leftb = []
    for tag, G in sets:
        for g in G:
            rs = g['rows']
            if not rs:
                continue
            rr = rule_rows([g], only_bad=False)[0][1]
            ok = False
            for nm, P in LAYERS:
                if any(P(fx, r) for r, fx in zip(rs, rr)):
                    ok = True
                    break
            if ok or all(r['good'] for r in rs):
                continue
            leftb.append((tag, g, rr))
    print('leftover bad-edge graphs=%d' % len(leftb))
    from collections import Counter
    print('  by set', dict(Counter(t for t, g, rr in leftb)))
    print('  by n', dict(Counter((t, g['n']) for t, g, rr in leftb)))
    # pattern composition per leftover bad graph
    comp = Counter()
    for t, g, rr in leftb:
        pats = set()
        for r, fx in zip(g['rows'], rr):
            pats.add(xpat(r))
        if pats == {(2, 2)}:
            comp['ZZ-only'] += 1
        elif all(p in ((2, 2), (1, 0), (0, 1), (1, 2)) for p in pats):
            comp['ZZ+oneNEG'] += 1
        else:
            comp[str(sorted(pats))] += 1
    print('  pattern composition:', dict(comp))
    # 最小例（n 最小）
    leftb.sort(key=lambda x: (x[1]['n'], len(x[1]['E'])))
    for t, g, rr in leftb[:6]:
        print('  MIN %s n=%d m=%d nc=%d E=%s' % (t, g['n'], len(g['E']), g['nc'], g['E']))
        for r, fx in zip(g['rows'], rr):
            print('     e=%s good=%d pat=%s M=%s dTdiff=%s pnb=%s' %
                  (r['e'], fx['good'], xpat(r), r['M'], fx['dTdiff'], fx['pnb']))
    # 已知 K_{3,2} 例检查
    K32 = [[0, 3], [0, 4], [1, 3], [1, 4], [2, 3], [2, 4]]
    for tag, G in sets:
        for g in G:
            if g['n'] == 5 and sorted(map(tuple, g['E'])) == sorted(map(tuple, K32)):
                print('  K32 found in %s; rows:' % tag)
                rr = rule_rows([g], only_bad=False)[0][1]
                for r, fx in zip(g['rows'], rr):
                    print('     e=%s good=%d pat=%s M=%s' % (r['e'], fx['good'], xpat(r), r['M']))
                break
    # ZZ 边结构性特征：公共邻数 / 三角形
    def common(g, a, b):
        nb = {}
        for x, y in map(tuple, g['E']):
            nb.setdefault(x, set()).add(y)
            nb.setdefault(y, set()).add(x)
        return len(nb.get(a, set()) & nb.get(b, set()))
    zzb, zzg = [], []
    for tag, G in sets:
        for g in G:
            for r, fx in zip(g['rows'], rule_rows([g], only_bad=False)[0][1]):
                if xpat(r) == (2, 2):
                    a, b = r['e']
                    feat = (common(g, a, b), g['n'], len(g['E']) - g['n'], len(g['E']))
                    (zzg if fx['good'] else zzb).append((feat, tag, g, r))
    print('=== ZZ edges by (common_nb, n, m-n) bad/good ===')
    tab = Counter()
    for feat, tag, g, r in zzg:
        tab[feat] = tab.get(feat, [0, 0])
        tab[feat][0] += 1
    for feat, tag, g, r in zzb:
        tab[feat] = tab.get(feat, [0, 0])
        tab[feat][1] += 1
    badkeys = sorted([k for k in tab if tab[k][1]])
    print('   #buckets=%d ; buckets with bad=%d' % (len(tab), len(badkeys)))
    for k in badkeys:
        print('    %s good=%d bad=%d' % (k, tab[k][0], tab[k][1]))
    print('  bad ZZ common_nb distribution:', dict(Counter(f[0] for f, t, g, r in zzb)))
    print('  bad ZZ (m-n) distribution:', dict(Counter(f[2] for f, t, g, r in zzb)))



# ---------- final：汇总写入 JSON（X 角色判据 + 分层判据 + 残差统计） ----------

CANON = [[0, 1], [0, 4], [0, 5], [1, 4], [1, 5], [2, 3], [2, 4], [3, 5], [4, 5]]


def final():
    with open(JSON_PATH, encoding='utf-8') as fh:
        data = json.load(fh)
    sets = [('main', data['graphs']), ('val1', data['val1_graphs']), ('val2', data['val2_graphs'])]
    LAYERS = [
        ('L1:cert A-D', lambda fx, r: any(P(fx) for _, P in CERT_AD)),
        ('L2:E dTdiff<0', lambda fx, r: fx['is_ntnt'] == 0 and fx['dTdiff'] < 0),
        ('L3:X1neg&X2neg', lambda fx, r: xpat(r) == (1, 1)),
        ('L4:single-zero', lambda fx, r: xpat(r) in ((2, 1), (2, 0), (0, 2))),
        ('L5:both-nonneg', lambda fx, r: xpat(r) == (0, 0)),
    ]
    out = {'datasets': {}, 'xpattern_bad': {}, 'xrole_preds': {}, 'layers': {},
           'residual53_crosstab': {}, 'bad_negdeg': {}, 'E_counterexamples': [],
           'leftover_bad_graphs': []}
    XL = {(0, 0): 'nonneg/nonneg', (0, 1): 'nonneg/NEG', (0, 2): 'nonneg/ZERO',
          (1, 0): 'NEG/nonneg', (1, 1): 'NEG/NEG', (1, 2): 'NEG/ZERO',
          (2, 0): 'ZERO/nonneg', (2, 1): 'ZERO/NEG', (2, 2): 'ZERO/ZERO'}
    tot = {'graphs': 0, 'badgraphs': 0, 'rows': 0, 'bad': 0}
    for tag, G in sets:
        ng = nb = nrows = nbad = 0
        pat = {}
        for g in G:
            rs = g['rows']
            if not rs:
                continue
            ng += 1
            nrows += len(rs)
            rr = rule_rows([g], only_bad=False)[0][1]
            hasbad = any(not r['good'] for r in rs)
            if hasbad:
                nb += 1
            for r, fx in zip(rs, rr):
                if fx['good']:
                    continue
                nbad += 1
                k = XL[xpat(r)]
                pat[k] = pat.get(k, 0) + 1
                # 负系数首次出现的位置
                negs = [i for i, c in enumerate(r['M']) if c < 0]
                key = 'NT-NT' if fx['is_ntnt'] else 'NT-T'
                d = out['bad_negdeg'].setdefault(key, {})
                if negs:
                    d[str(negs[0])] = d.get(str(negs[0]), 0) + 1
        out['datasets'][tag] = {'graphs': ng, 'badgraphs': nb, 'rows': nrows, 'bad': nbad}
        out['xpattern_bad'][tag] = pat
        tot['graphs'] += ng
        tot['badgraphs'] += nb
        tot['rows'] += nrows
        tot['bad'] += nbad
    out['datasets']['total'] = tot
    print('datasets:', json.dumps(out['datasets'], ensure_ascii=False))
    print('xpattern_bad:', json.dumps(out['xpattern_bad'], ensure_ascii=False))
    print('bad_negdeg:', json.dumps(out['bad_negdeg'], ensure_ascii=False))
    # X 角色谓词（全局 + 每集）
    PX = {
        'X1neg & X2neg': lambda r, fx: xpat(r) == (1, 1),
        'X1=0 & X2neg': lambda r, fx: xpat(r) == (2, 1),
        'X1=0 & X2nonneg-nz': lambda r, fx: xpat(r) == (2, 0),
        'X2=0 & X1nonneg-nz': lambda r, fx: xpat(r) == (0, 2),
        'X1nonneg-nz & X2nonneg-nz': lambda r, fx: xpat(r) == (0, 0),
        'X2=0 & X1neg': lambda r, fx: xpat(r) == (1, 2),
        'X1=0 & X2=0': lambda r, fx: xpat(r) == (2, 2),
    }
    for nm, P in PX.items():
        row = {}
        for tag, G in sets:
            fp = tp = cov = 0
            gflag = set()
            for g in G:
                rs = g['rows']
                if not rs:
                    continue
                rr = rule_rows([g], only_bad=False)[0][1]
                for r, fx in zip(rs, rr):
                    if P(r, fx):
                        gflag.add(id(g))
                        if fx['good']:
                            tp += 1
                        else:
                            fp += 1
            row[tag] = {'fp': fp, 'tp': tp, 'covG': len(gflag)}
        out['xrole_preds'][nm] = row
        print('XPRED %-28s %s' % (nm, json.dumps(row, ensure_ascii=False)))
    # 分层判据
    for tag, G in sets:
        lv = {nm: 0 for nm, _ in LAYERS}
        lvf = {nm: 0 for nm, _ in LAYERS}
        left = []
        badres = 0
        nb = 0
        for g in G:
            rs = g['rows']
            if not rs:
                continue
            rr = rule_rows([g], only_bad=False)[0][1]
            hasbad = any(not r['good'] for r in rs)
            if hasbad:
                nb += 1
            pick = None
            for nm, P in LAYERS:
                for r, fx in zip(rs, rr):
                    if P(fx, r):
                        pick = (nm, r)
                        break
                if pick:
                    break
            if pick is None:
                left.append((g, rr))
                continue
            nm, r = pick
            lv[nm] += 1
            if not r['good']:
                lvf[nm] += 1
            if hasbad:
                badres += 1
        out['layers'][tag] = {'resolved': lv, 'failures': lvf, 'leftover': len(left),
                              'badgraphs': nb, 'badgraphs_resolved': badres}
        print('LAYERS %s %s' % (tag, json.dumps(out['layers'][tag], ensure_ascii=False)))
        # 未定（leftover）且含坏边的图
        for g, rr in left:
            if all(fx['good'] for fx in rr):
                continue
            out['leftover_bad_graphs'].append({
                'set': tag, 'n': g['n'], 'm': len(g['E']), 'E': g['E'],
                'rows': [{'e': r['e'], 'good': 1 if fx['good'] else 0, 'pat': XL[xpat(r)],
                          'M': r['M']} for r, fx in zip(g['rows'], rr)]})
    # 53 个 A–D+E 残差图中有多少被 L3–L5 解决
    for tag, G in sets:
        c = {'res53': 0, 'res53_resolved_xrole': 0, 'res53_left': 0}
        for g in G:
            rs = g['rows']
            if not rs:
                continue
            rr = rule_rows([g], only_bad=False)[0][1]
            has_cert = any(P(fx) for fx in rr for _, P in CERT_AD)
            if has_cert or not any(not fx['good'] for fx in rr):
                continue
            hasE = any(fx['is_ntnt'] == 0 and fx['dTdiff'] < 0 for fx in rr)
            if hasE:
                continue
            c['res53'] += 1
            ok = any(LAYERS[i][1](fx, r) for i in (2, 3, 4) for r, fx in zip(rs, rr))
            c['res53_resolved_xrole'] += 1 if ok else 0
            c['res53_left'] += 0 if ok else 1
        out['residual53_crosstab'][tag] = c
        print('RES53 %s %s' % (tag, json.dumps(c, ensure_ascii=False)))
    # E 的全局反例
    for tag, G in sets:
        for g in G:
            rs = g['rows']
            if not rs:
                continue
            rr = rule_rows([g], only_bad=False)[0][1]
            has_cert = any(P(fx) for fx in rr for _, P in CERT_AD)
            for r, fx in zip(rs, rr):
                if fx['is_ntnt'] == 0 and fx['dTdiff'] < 0 and not fx['good']:
                    out['E_counterexamples'].append({'set': tag, 'n': g['n'], 'm': len(g['E']),
                                                     'e': r['e'], 'E': g['E'], 'M': r['M'],
                                                     'has_AD_cert': 1 if has_cert else 0})
    print('E_counterexamples:', json.dumps(out['E_counterexamples'], ensure_ascii=False))
    print('leftover_bad_graphs=%d' % len(out['leftover_bad_graphs']))
    data['xrole_analysis'] = out
    with open(JSON_PATH, 'w', encoding='utf-8') as fh:
        json.dump(data, fh, ensure_ascii=False)
    print('wrote %s (xrole_analysis appended)' % JSON_PATH)



# ---------- M_N = M_R + 2 X1 X2 符号统计（仅读 JSON） ----------

def mnstat():
    with open(JSON_PATH, encoding='utf-8') as fh:
        data = json.load(fh)
    sets = [('main', data['graphs']), ('val1', data['val1_graphs']), ('val2', data['val2_graphs'])]
    stat = {}
    tot = {'edges': 0, 'mn_neg': 0, 'mn_neg_bad': 0, 'mn_nonneg_bad': 0}
    details = []
    for tag, G in sets:
        for g in G:
            for r in g['rows']:
                M = r['M']
                X1 = r['X1']
                X2 = r['X2']
                prod = pmul(X1, X2)
                mn = padd(M, [2 * c for c in prod])
                # 归一化长度
                L = max(len(M), len(mn))
                mn = mn + [0] * (L - len(mn))
                neg = any(c < 0 for c in mn)
                k = xpat(r)
                key = (k, 1 if neg else 0)
                st = stat.setdefault(key, {'bad': 0, 'good': 0, 'n': 0})
                st['n'] += 1
                if r['good']:
                    st['good'] += 1
                else:
                    st['bad'] += 1
                tot['edges'] += 1
                if neg:
                    tot['mn_neg'] += 1
                    if not r['good']:
                        tot['mn_neg_bad'] += 1
                    if len(details) < 6 and not r['good']:
                        details.append({'set': tag, 'n': g['n'], 'e': r['e'], 'M': M,
                                        'X1': X1, 'X2': X2, 'MN': mn, 'pat': k})
                else:
                    if not r['good']:
                        tot['mn_nonneg_bad'] += 1
                        if len(details) < 10:
                            details.append({'set': tag, 'n': g['n'], 'e': r['e'], 'M': M,
                                            'X1': X1, 'X2': X2, 'MN': mn, 'pat': k,
                                            'note': 'MN nonneg but M_R bad'})
    print('totals:', json.dumps(tot, ensure_ascii=False))
    print('=== (X1,X2) pattern x M_N-neg : n / bad / good ===')
    for key in sorted(stat, key=lambda x: (x[0], x[1])):
        print('   pat=%s MNneg=%d : n=%d bad=%d good=%d' % (key[0], key[1], stat[key]['n'],
                                                             stat[key]['bad'], stat[key]['good']))
    for d in details:
        print('  EX', json.dumps(d, ensure_ascii=False)[:400])


def main():
    cmd = sys.argv[1] if len(sys.argv) > 1 else 'probe'
    if cmd == 'probe':
        probe()
    elif cmd == 'build':
        graphs = build_graphs()
        t0 = time.time()
        data = build(graphs)
        print('stats:', json.dumps(data['stats'], ensure_ascii=False)[:800])
        slim = load_slim(data)
        with open(JSON_PATH, 'w', encoding='utf-8') as fh:
            json.dump(slim, fh, ensure_ascii=False, separators=(',', ':'))
        print('json written %.1f KB in %.1fs' % (os.path.getsize(JSON_PATH) / 1024.0, time.time() - t0))
    elif cmd == 'analyze':
        with open(JSON_PATH, encoding='utf-8') as fh:
            data = json.load(fh)
        G, rows = all_rows(data)
        print('graphs=%d rows=%d bad=%d' % (len(G), len(rows), sum(1 for f in rows if not f['good'])))
        cert_scan(rows)
        V = build_V(G)
        clauseE_fp_details(V)
    elif cmd == 'extend':
        extend2()
    elif cmd == 'cover':
        cover3()
    elif cmd == 'hard':
        hard_data()
    elif cmd == 'resid':
        resid()
    elif cmd == 'xrole':
        xrole()
    elif cmd == 'xrole2':
        xrole2()
    elif cmd == 'xrole3':
        xrole3()
    elif cmd == 'xrole4':
        xrole4()
    elif cmd == 'xrole5':
        xrole5()
    elif cmd == 'xrole6':
        xrole6()
    elif cmd == 'final':
        final()
    elif cmd == 'mnstat':
        mnstat()


if __name__ == '__main__':
    main()
