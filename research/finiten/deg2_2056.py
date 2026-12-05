"""R2056: apply the degree-2 vertex theorem to a uw-leaf.

Claim (from R2015-A of the doc): for G with a degree-2 vertex x whose neighbours are a,b,
    Delta_{ef}(G) = Z_{G-x} * R^{ab}_{G-x}.
Here G = H + uv + vw (edges uv, vw weightless = weight 1) and x is a uw-leaf of H (degree 2,
neighbours u,w).  Since T(H) = Delta_{uv,vw}(G), we should get
    T(H) = Z_{(H+uv+vw)-x} * R^{uw}_{(H+uv+vw)-x} .
Test on base-class graphs that contain at least one uw-leaf.
"""
import sys
sys.path.insert(0, '.')
from mtp_2012 import pmul_dict, forests_masks
from edge2_2040 import five, Tform


def poly_conn(n, E, nv, tp):
    d = {}
    for mask in forests_masks(n, [(a, b) for (_, a, b) in E]):
        par = list(range(n))
        def find(z):
            while par[z] != z:
                par[z] = par[par[z]]
                z = par[z]
            return z
        for i, (orig, a, b) in enumerate(E):
            if (mask >> i) & 1:
                ra, rb = find(a), find(b)
                if ra != rb:
                    par[ra] = rb
        if tp and any(find(z) != find(tp[0]) for z in tp[1:]):
            continue
        key = [0] * nv
        for i, (orig, a, b) in enumerate(E):
            if (mask >> i) & 1:
                key[orig] += 1
        k = tuple(key)
        d[k] = d.get(k, 0) + 1
    return d


def set_one(P, slots, nv):
    """substitute x_slot = 1 for slot in slots; return dict on nv slots (same length)."""
    out = {}
    for k, c in P.items():
        k2 = list(k)
        for s in slots:
            k2[s] = 0
        kk = tuple(k2)
        out[kk] = out.get(kk, 0) + c
    return {k: v for k, v in out.items() if v}


def check(name, leaves):
    # build base-class H: u=0,v=1,w=2 ; leaves 3..
    EH = []
    v = 3
    uw_leaf = None
    for typ in leaves:
        if typ == 'uv':
            EH += [(0, v), (1, v)]
        elif typ == 'vw':
            EH += [(1, v), (2, v)]
        elif typ == 'uw':
            if uw_leaf is None:
                uw_leaf = v
            EH += [(0, v), (2, v)]
        elif typ == 'uvw':
            EH += [(0, v), (1, v), (2, v)]
        v += 1
    n = v
    m = len(EH)
    E = [(i, a, b) for i, (a, b) in enumerate(EH)]
    # T(H)
    TH = Tform(five(n, E, m, 0, 1, 2))
    if uw_leaf is None:
        print('%s: no uw-leaf, skip' % name, flush=True)
        return
    # G = H + uv + vw  (slots m, m+1)
    EG = E + [(m, 0, 1), (m + 1, 1, 2)]
    nvG = m + 2
    # delete x = uw_leaf: remove its two edges
    EGx = [(o, a, b) for (o, a, b) in EG if uw_leaf not in (a, b)]
    Z = poly_conn(n, EGx, nvG, ())
    R = poly_conn(n, EGx, nvG, (0, 2))
    rhs = pmul_dict(Z, R)
    rhs = set_one(rhs, [m, m + 1], nvG)
    # pad TH to nvG
    THp = {}
    for k, c in TH.items():
        kk = tuple(list(k) + [0, 0])
        THp[kk] = THp.get(kk, 0) + c
    print('%-26s  T(H) == Z(G-x) R^{uw}(G-x) : %s   (#T=%d #rhs=%d)' %
          (name, THp == rhs, len(THp), len(rhs)), flush=True)


if __name__ == '__main__':
    check('uv+uw+vw', ['uv', 'uw', 'vw'])
    check('uv+uw+vw+uvw', ['uv', 'uw', 'vw', 'uvw'])
    check('uv+2uw+vw', ['uv', 'uw', 'uw', 'vw'])
    check('uv+uw+vw+eps', ['uv', 'uw', 'vw'])
    check('2uv+uw+vw+uvw', ['uv', 'uv', 'uw', 'vw', 'uvw'])
