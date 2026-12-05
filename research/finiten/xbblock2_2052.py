"""R2052: 1-sum XB identity, rebuilt with a single global labelling.

H = H1 (vertices 0..n1-1, cut vertex 0) + H2 (vertices {0} U {n1..}), sharing only vertex 0.
Triple within H1 ; g an edge of H2.  Claim:
    CROSS0(H,g) = 2 * Z(H2-g) * Z(H2/g) * T(H1).
All polynomials live in the global slot space (slots = edge ids).
"""
import sys
sys.path.insert(0, '.')
from mtp_2012 import pmul_dict, forests_masks
from edge2_2040 import five, Tform, combine


def Zpoly(n, edges, nv):
    """Z as polynomial dict over global slot ids: edges = list of (orig, a, b)."""
    d = {}
    for mask in forests_masks(n, [(a, b) for (_, a, b) in edges]):
        key = [0] * nv
        for i, (orig, a, b) in enumerate(edges):
            if (mask >> i) & 1:
                key[orig] += 1
        k = tuple(key)
        d[k] = d.get(k, 0) + 1
    return d


def check(name, n1, E1u, E2u, triple, gi):
    # global edge list: H1 edges as-is on vertices 0..n1-1 ; H2 edges with non-cut vertices shifted
    E1 = [(i, a, b) for i, (a, b) in enumerate(E1u)]
    base = len(E1u)
    shift = n1 - 1
    E2g = []
    for j, (a, b) in enumerate(E2u):
        aa = 0 if a == 0 else a + shift
        bb = 0 if b == 0 else b + shift
        E2g.append((base + j, aa, bb))
    E = E1 + E2g
    nH2 = 1 + len({x for e in E2u for x in e if x != 0})
    n_used = 1 + len({x for e in E2u for x in e if x != 0})
    n = n1 + nH2 - 1
    nv = len(E)
    E2E = E2g
    gi_orig = E2E[gi][0]
    ga, gb = E2E[gi][1], E2E[gi][2]
    u, v, w = triple
    # CROSS0
    fH = five(n, E, nv, u, v, w)
    E_1 = [e for e in E if e[0] != gi_orig]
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
    # right side
    TH1 = Tform(five(n1, E1, nv, u, v, w))
    E2_noG = [e for e in E2E if e[0] != gi_orig]
    z1 = Zpoly(n, E2_noG, nv)
    E2g_cont = []
    for (orig, a, b) in E2_noG:
        a2 = ga if a == gb else a
        b2 = ga if b == gb else b
        if a2 != b2:
            E2g_cont.append((orig, a2, b2))
    z2 = Zpoly(n, E2g_cont, nv)
    rhs = pmul_dict(pmul_dict(z1, z2), TH1)
    rhs = {k: 2 * x for k, x in rhs.items()}
    print('%-22s  identity=%s   #cross=%d  #rhs=%d' %
          (name, cross == rhs, len(cross), len(rhs)), flush=True)
    if cross != rhs:
        print('   diff:', dict(list(combine(cross, {k: -x for k, x in rhs.items()}).items())[:6]), flush=True)


if __name__ == '__main__':
    E1 = [(0, 1), (1, 2), (0, 2), (0, 3)]      # triangle 0,1,2 + pendant 3 at 0(cut)
    E2 = [(0, 1), (1, 2), (0, 2)]              # triangle sharing vertex 0
    check('triangle|triangle', 4, E1, E2, (0, 1, 2), 1)
    E2b = [(0, 1), (1, 2)]
    check('triangle|path2', 4, E1, E2b, (0, 1, 2), 0)
    E1b = [(0, 1), (1, 2), (2, 3), (3, 0)]     # C4, cut vertex 0
    check('C4|triangle', 4, E1b, E2, (0, 1, 2), 0)
    E1c = [(0, 1), (1, 2), (2, 3), (3, 0), (0, 4)]
    check('C4+pend|triangle', 5, E1c, E2, (0, 1, 2), 1)
