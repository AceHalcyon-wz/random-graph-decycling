import sys, numpy as np
sys.path.insert(0, 'research/finiten')
import sympy as sp
import vc3_BL_general_sym as V
from type_engine import five_types, contract_edge, polar5

t = V.t
a, b, c, d = V.a, V.b, V.c, V.d


def build_graph(prof):
    av, bv, cv, dv = prof
    edges = []
    nxt = 3
    for _ in range(av):
        edges += [(0, nxt), (1, nxt)]; nxt += 1
    for _ in range(bv):
        edges += [(1, nxt), (2, nxt)]; nxt += 1
    for _ in range(cv):
        edges += [(0, nxt), (2, nxt)]; nxt += 1
    for _ in range(dv):
        edges += [(0, nxt), (1, nxt), (2, nxt)]; nxt += 1
    return nxt, edges


def direct(n, edges, u, v, w):
    A, B, Bp, E, D = five_types(n, edges, u, v, w)
    # type_engine.polar5 = 2 * polarization; vc3_BL_general_sym.polar = polarization
    h = max(len(x) for x in (A, B, Bp, E, D))
    A, B, Bp, E, D = [np.pad(x, (0, h - len(x))) for x in (A, B, Bp, E, D)]
    return [int(x) for x in 2 * (V.Q([sp.Integer(0)] * 5) * 0)] if False else None


def direct_phi(n, edges, g, u, v, w):
    n2, e2, T = contract_edge(n, edges, g)
    a0, b0 = edges[g]
    def img(z):
        if z == b0: z = a0
        return T[z]
    tu, tv, tw = img(u), img(v), img(w)
    v0 = five_types(n, edges, u, v, w)
    v1 = five_types(n2, e2, tu, tv, tw)
    L = max([len(x) for x in v0 + v1])
    v0 = [np.pad(x, (0, L - len(x))) for x in v0]
    v1 = [np.pad(x, (0, L - len(x))) for x in v1]
    return list(map(int, polar5(*v0, *v1)))


def check(prof, x, S, uw, eng_n=2):
    Phi = V.check_case(x, S, uw, '')
    # symbolic Phi at profile; doubled to match engine convention
    Psym = sp.expand(2 * Phi.subs({a: prof[0], b: prof[1], c: prof[2], d: prof[3]}))
    Psym = sp.Poly(sp.cancel(Psym), t)
    symc = [int(cc) for cc in Psym.all_coeffs()[::-1]]
    # direct engine on a graph with prof counts (need S-type count >= 1)
    # graph: a vertices {u,v}, b {v,w}, c {u,w}, d {u,v,w}
    n, edges = build_graph(prof)
    if uw:
        edges = edges + [(0, 2)]
    # pick the first vertex of type S as b
    idx = 0
    off = 3
    typ_off = {(0, 1): 0, (1, 2): 1, (0, 2): 2, (0, 1, 2): 3}
    for tp in [(0, 1), (1, 2), (0, 2), (0, 1, 2)]:
        if tp == tuple(S):
            break
        off += prof[typ_off[tp]]
    bv = off
    g = edges.index((x, bv)) if (x, bv) in edges else edges.index((bv, x))
    eng = direct_phi(n, edges, g, 0, 1, 2)
    while len(eng) > 1 and eng[-1] == 0: eng.pop()
    while len(symc) > 1 and symc[-1] == 0: symc.pop()
    return symc == eng, symc, eng


if __name__ == '__main__':
    tests = [((1, 1, 1, 1), 1, (0, 1, 2), False),
             ((1, 1, 1, 1), 1, (0, 1, 2), True),
             ((2, 1, 1, 1), 0, (0, 1, 2), False),
             ((1, 2, 1, 1), 1, (1, 2), False),
             ((1, 1, 1, 1), 2, (0, 2), False),
             ((2, 2, 2, 2), 1, (0, 1, 2), False)]
    for prof, x, S, uw in tests:
        ok, symc, eng = check(prof, x, S, uw)
        print('prof=%s x=%d S=%s uw=%s match=%s' % (prof, x, S, uw, ok), flush=True)
        if not ok:
            print('   sym=', symc[:12]); print('   eng=', eng[:12])
