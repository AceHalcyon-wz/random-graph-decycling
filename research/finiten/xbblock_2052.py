"""R2052: XB for 1-sum configurations.
Claim: if H = H1 glued to H2 at a cut vertex c (sharing only c), the triple {u,v,w} lies in H1,
and g is an edge of H2, then
    CROSS0(H,g) = 2 * Z(H2-g) * Z(H2/g) * T(H1).
Hence XB holds here whenever T(H1) >= 0.
Verification with the exact polynomial engine (slots = original edge ids).
"""
import sys
import sympy as sp
sys.path.insert(0, '.')
from mtp_2012 import pmul_dict
from edge2_2040 import five, Tform, combine


def check(name, n1, E1_un, E2_un, triple, gi_in_E2):
    """E1_un, E2_un: lists of (a,b) with vertices of E1 in [0,n1), E2 sharing vertex 0 with E1."""
    # global graph: keep E1 vertices, shift E2 vertices by n1 except the shared vertex 0
    E1 = [(i, a, b) for i, (a, b) in enumerate(E1_un)]
    off = n1
    E2 = []
    base = len(E1_un)
    for j, (a, b) in enumerate(E2_un):
        aa = 0 if a == 0 else a + off - 1
        bb = 0 if b == 0 else b + off - 1
        E2.append((base + j, aa, bb))
    E = E1 + E2
    n = n1 + len({x for (a, b) in E2_un for x in (a, b)}) - 1
    nv = len(E)
    u, v, w = triple
    gi = E2[gi_in_E2]           # edge of H2
    g_orig, ga, gb = gi
    fH = five(n, E, nv, u, v, w)
    TH = Tform(fH)
    E_1 = [e for e in E if e[0] != g_orig]
    f1 = five(n, E_1, nv, u, v, w)
    E_2 = []
    for (orig, a, b) in E_1:
        a2 = ga if a == gb else a
        b2 = ga if b == gb else b
        if a2 != b2:
            E_2.append((orig, a2, b2))
    f2 = five(n, E_2, nv, u, v, w)
    pos = [pmul_dict(f1['uv'], f2['vw']), pmul_dict(f2['uv'], f1['vw']),
           pmul_dict(f1['uw'], f2['d']), pmul_dict(f2['uw'], f1['d'])]
    neg = [pmul_dict(f1['5'], f2['1']), pmul_dict(f2['5'], f1['1'])]
    cross = combine(*pos, *[{k: -x for k, x in t.items()} for t in neg])
    # right side: 2 * Z(H2-g) * Z(H2/g) * T(H1). Compute within the same slot space.
    # Z(H2-g) and Z(H2/g) and T(H1) all live in sub-slots; build them via five on subgraphs
    # H1 alone: edges E1 (slots unchanged), n1 vertices, same triple
    fH1 = five(n1, E1, nv, u, v, w)
    TH1 = Tform(fH1)
    # H2-g and H2/g as separate graphs with their own vertex labels, then embed by slots
    # vertices of H2: 0 (cut) and others -> relabel to 0..m
    E2u = [e for j, e in enumerate(E2_un) if j != gi_in_E2]
    # recompute H2-g forests directly on H2's own labels
    from mtp_2012 import forests_masks
    def Zpoly(nn, ee, labels, nvv):
        d = {}
        for mask in forests_masks(nn, ee):
            key = [0] * nvv
            for i, (orig, a, b) in enumerate(labels):
                if (mask >> i) & 1:
                    key[orig] += 1
            k = tuple(key)
            d[k] = d.get(k, 0) + 1
        return d
    l2 = [(base + j, a, b) for j, (a, b) in enumerate(E2_un) if j != gi_in_E2]
    # relabel vertices of H2: keep original labels (0..)
    nH2 = len({x for (a, b) in E2_un for x in (a, b)})
    Z1 = Zpoly(nH2, [(a, b) for (_, a, b) in l2], l2, nv)
    # H2/g
    l3 = []
    for (orig, a, b) in l2:
        a2 = ga if a == gb else a
        b2 = ga if b == gb else b
        if a2 != b2:
            l3.append((orig, a2, b2))
    Z2 = Zpoly(nH2, [(a, b) for (_, a, b) in l3], l3, nv)
    rhs = pmul_dict(pmul_dict(Z1, Z2), TH1)
    rhs = {k: 2 * x for k, x in rhs.items()}
    print('%-24s  CROSS0 == 2 Z(H2-g) Z(H2/g) T(H1): %s  (#cr=%d #rhs=%d)' %
          (name, cross == rhs, len(cross), len(rhs)), flush=True)


if __name__ == '__main__':
    # H1: triangle u,v,w plus an extra vertex c=3 attached to u (so c is the cut vertex)
    E1 = [(0, 1), (1, 2), (0, 2), (0, 3)]
    # H2: triangle on vertices {0(c),1,2}
    E2 = [(0, 1), (1, 2), (0, 2)]
    check('triangle|triangle', 4, E1, E2, (0, 1, 2), 1)
    # H2: path of length 2 {0-1,1-2}
    E2b = [(0, 1), (1, 2)]
    check('triangle|path2', 4, E1, E2b, (0, 1, 2), 0)
    # H1: C4 on 0..3 with cut vertex 3 ; triple (0,1,2)
    E1b = [(0, 1), (1, 2), (2, 3), (3, 0)]
    check('C4|triangle', 4, E1b, E2, (0, 1, 2), 0)
