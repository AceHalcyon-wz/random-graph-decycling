"""R2048: refined structural identity for Phi with uvw-leaves / uw edge.

Conjecture:  Phi * prod_{uvw-leaves}(1+t_v)^2  ==  B_uw * Z_uw ,
where the uw-side graph = vertices {u=0,w=1, v=2} plus, for each uw-leaf/uvw-leaf, its edges
to u,w (and to v if uvw-leaf), plus optionally the edge uw.  Z_uw = weighted #forests,
B_uw = weighted #forests connecting 0 and 1.
"""
import sys
import sympy as sp
sys.path.insert(0, '.')
from fac_2044 import five_counts


def acyc_conn(n, E, mask, s=0, t=1):
    par = list(range(n))
    def find(a):
        while par[a] != a:
            par[a] = par[par[a]]
            a = par[a]
        return a
    for i, (a, b) in enumerate(E):
        if (mask >> i) & 1:
            ra, rb = find(a), find(b)
            if ra == rb:
                return None
            par[ra] = rb
    return find(s) == find(t)


def ZB(n, E):
    m = len(E)
    xs = sp.symbols('u0:%d' % m)
    Z = sp.Integer(0)
    B = sp.Integer(0)
    for mask in range(1 << m):
        c = acyc_conn(n, E, mask)
        if c is None:
            continue
        wt = sp.Integer(1)
        for i in range(m):
            if (mask >> i) & 1:
                wt *= xs[i]
        Z += wt
        if c:
            B += wt
    return Z, B, xs


def run(name, leaves, eps, uwsub_edges, v_edges_idx):
    """leaves: list of ('uv'/'vw'/'uw'/'uvw'); uv-side needs >=1 uv and >=1 vw leaf."""
    E = []
    v = 3
    for typ in leaves:
        if typ == 'uv':
            E += [(0, v), (1, v)]
        elif typ == 'vw':
            E += [(1, v), (2, v)]
        elif typ == 'uw':
            E += [(0, v), (2, v)]
        elif typ == 'uvw':
            E += [(0, v), (1, v), (2, v)]
        v += 1
    if eps:
        E.append((0, 2))
    n = v
    cnt, x = five_counts(n, E)
    Zt = sum(cnt[t] for t in ['1', 'uv', 'uw', 'vw', '5'])
    T = sp.expand(cnt['uv'] * cnt['vw'] + cnt['uw'] * (Zt - cnt['5']) - cnt['5'] * cnt['1'])
    fac = sp.Integer(1)
    for i, typ in enumerate(leaves):
        pass
    # build square factor from uv/vw leaves only, and collect v-edge of uvw leaves
    fac = sp.Integer(1)
    ptr = 0
    vidx = []
    for typ in leaves:
        if typ == 'uv':
            fac *= (1 + x[ptr] + x[ptr + 1]) ** 2
            ptr += 2
        elif typ == 'vw':
            fac *= (1 + x[ptr] + x[ptr + 1]) ** 2
            ptr += 2
        elif typ == 'uw':
            ptr += 2
        elif typ == 'uvw':
            vidx.append(ptr + 1)
            ptr += 3
    if eps:
        ptr += 1
    quo, r = sp.div(T, fac, *x)
    Phi = sp.expand(quo)
    # uw-side graph with vertex labels: u=0, w=1, v=2, leaves 3..
    Es = []
    vv = 3
    for typ in leaves:
        if typ == 'uw':
            Es += [(0, vv), (1, vv)]
            vv += 1
        elif typ == 'uvw':
            Es += [(0, vv), (2, vv), (1, vv)]
            vv += 1
        else:
            vv += 1
    m_ = 0
    if eps:
        Es.append((0, 1))
    Zs, Bs, xs = ZB(max(3, vv), Es)
    # map xs -> x indices of the corresponding edges in E (by construction order)
    sub = {}
    # rebuild mapping: walk leaves again, align Es entries with E entries
    ptr = 0
    for typ in leaves:
        if typ == 'uv' or typ == 'vw':
            ptr += 2
        elif typ == 'uw':
            sub[xs[len(sub)]] = x[ptr]
            sub[xs[len(sub)]] = x[ptr]
            ptr += 2
        elif typ == 'uvw':
            ptr3 = ptr
            ptr += 3
    # simpler: rebuild with explicit index lists
    Eindex = []
    ptr = 0
    for typ in leaves:
        if typ in ('uv', 'vw', 'uw'):
            Eindex.append((typ, [ptr, ptr + 1]))
            ptr += 2
        else:
            Eindex.append((typ, [ptr, ptr + 1, ptr + 2]))
            ptr += 3
    if eps:
        Eindex.append(('eps', [ptr]))
    # uw-side edge order: for each uw/uvw leaf in order, (u,leaf) then (w,leaf) [uvw: (u),(v),(w)]
    su = {}
    k = 0
    for typ, idxs in Eindex:
        if typ == 'uw':
            su[xs[k]] = x[idxs[0]]
            su[xs[k + 1]] = x[idxs[1]]
            k += 2
        elif typ == 'uvw':
            su[xs[k]] = x[idxs[0]]
            su[xs[k + 1]] = x[idxs[1]]
            su[xs[k + 2]] = x[idxs[2]]
            k += 3
    if eps:
        su[xs[k]] = x[Eindex[-1][1][0]]
        k += 1
    pred = sp.expand(Bs * Zs).subs(su, simultaneous=True)
    lhs = sp.expand(Phi * sp.prod([(1 + x[i]) ** 2 for i in vidx]))
    print('%-22s #Phi=%d #BZ=%d  Phi*prod(1+t_v)^2 == B*Z : %s' %
          (name, len(sp.Poly(Phi, *x).terms()), len(sp.Poly(pred, *x).terms()),
           sp.expand(lhs - pred) == 0), flush=True)


if __name__ == '__main__':
    run('uvw only', ['uv', 'vw', 'uvw'], 0, None, None)
    run('2 uvw', ['uv', 'vw', 'uvw', 'uvw'], 0, None, None)
    run('uvw + eps', ['uv', 'vw', 'uvw'], 1, None, None)
    run('uvw + uw-leaf', ['uv', 'vw', 'uvw', 'uw'], 0, None, None)
    run('uw-leaf + eps', ['uv', 'vw', 'uw'], 1, None, None)
