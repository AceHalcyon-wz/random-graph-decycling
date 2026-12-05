"""R2057: monotonicity of Phi in each uvw-leaf's v-arm weight.
Claim to test:  Phi(H) >= Phi(H with all v-arms deleted)   coefficientwise.
If true, together with the uw-leaf-only closures (R2047-A / R2048-A) this closes the mixed cases.
"""
import sys
sys.path.insert(0, '.')
from mtp_2012 import pmul_dict, forests_masks, psub_dict
from edge2_2040 import five, combine


def Phi_with(leaves, drop_v=False):
    """build H; if drop_v, delete each uvw-leaf's v-arm edge. Slots = position ids of the FULL graph."""
    E_full = []
    v = 3
    vidx = []
    for typ in leaves:
        if typ == 'uv':
            E_full += [(0, v), (1, v)]
        elif typ == 'vw':
            E_full += [(1, v), (2, v)]
        elif typ == 'uw':
            E_full += [(0, v), (2, v)]
        elif typ == 'uvw':
            vidx.append(len(E_full) + 1)
            E_full += [(0, v), (1, v), (2, v)]
        v += 1
    n = v
    nv = len(E_full)
    E = [(i, a, b) for i, (a, b) in enumerate(E_full)]
    if drop_v:
        E = [e for e in E if e[0] not in vidx]
    cnt = five(n, E, nv, 0, 1, 2)
    Z = combine(*[cnt[t] for t in ['1', 'uv', 'uw', 'vw', '5']])
    T = combine(pmul_dict(cnt['uv'], cnt['vw']), pmul_dict(cnt['uw'], psub_dict(Z, cnt['5'])),
                {k: -x for k, x in pmul_dict(cnt['5'], cnt['1']).items()})
    # square factor from uv/vw leaves
    fac = {}
    ptr = 0
    fac[(0,) * nv] = 1
    # build (1+p+q)^2 for each wing leaf by direct monomial construction
    def mul(A, B):
        return combine(*[pmul_dict(A, B)])
    sq = {}
    for typ in leaves:
        if typ in ('uv', 'vw'):
            idxs = [ptr, ptr + 1]
            ptr += 2
            one = {(0,) * nv: 1}
            g = dict(one)
            for i in idxs:
                k = [0] * nv
                k[i] = 1
                kk = tuple(k)
                g[kk] = g.get(kk, 0) + 1
            fac = pmul_dict(fac, pmul_dict(g, g))
        elif typ == 'uw':
            ptr += 2
        else:
            ptr += 3
    # exact division by fac: use sympy
    import sympy as sp
    xs = sp.symbols('s0:%d' % nv)

    def to_sp(P):
        r = sp.Integer(0)
        for k, c in P.items():
            m = sp.Integer(1)
            for i, e in enumerate(k):
                if e:
                    m *= xs[i] ** e
            r += c * m
        return sp.expand(r)
    Tsp = to_sp(T)
    Fsp = to_sp(fac)
    quo, rem = sp.div(Tsp, Fsp, *xs)
    assert sp.simplify(rem) == 0, 'division remainder nonzero'
    return quo, xs, nv


def rep(name, leaves):
    P1, xs, nv = Phi_with(leaves, drop_v=False)
    P0, _, _ = Phi_with(leaves, drop_v=True)
    D = sp.expand(P1 - P0)
    Pd = sp.Poly(D, *xs)
    neg = sum(1 for _, c in Pd.terms() if c < 0)
    print('%-26s Phi(H) - Phi(H-v) has %d terms, neg=%d' % (name, len(Pd.terms()), neg), flush=True)


import sympy as sp
if __name__ == '__main__':
    rep('uvw + uw', ['uv', 'vw', 'uvw', 'uw'])
    rep('2uvw', ['uv', 'vw', 'uvw', 'uvw'])
    rep('uvw + eps', ['uv', 'vw', 'uvw'])
    rep('uvw + 2uw', ['uv', 'vw', 'uvw', 'uw', 'uw'])
