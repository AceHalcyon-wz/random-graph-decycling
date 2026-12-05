# -*- coding: utf-8 -*-
"""R2331: (a) parallel non-terminal edges, (b) three non-terminal edges.
Independent brute-force forests engine; verifies C_h >=_coeff 0,
D_{h,g} >=_coeff 0 and the third-order crossing E_{h,g,k} >=_coeff 0.
"""
import json
import os
import random
import sympy as sp
from base_edge_verify import t, forest_classes, tc_from_classes

H_IDX = 0  # index of the marked edge h


def del_idx(edges, i):
    return [e for j, e in enumerate(edges) if j != i]


def con_idx(edges, i):
    u0, v0 = edges[i]
    lo, hi = min(u0, v0), max(u0, v0)
    out = []
    for j, (u, v) in enumerate(edges):
        if j == i:
            continue
        u = lo if u == hi else u
        v = lo if v == hi else v
        if u != v:
            out.append((u, v))
    return out


def tc(edges):
    return tc_from_classes(forest_classes(edges))


def ch(edges, i):
    e0 = del_idx(edges, i)
    e1 = con_idx(edges, i)
    diff = sp.expand(tc(edges)-tc(e0)-t**2*tc(e1))
    assert sp.Poly(diff, t).coeff_monomial(1) == 0
    return sp.Poly(sp.expand(diff/t), t)


def crossing(edges, i, j):
    """C_i(edges) = C_i(edges-j) + t^2 C_i(edges/j) + t D  ->  D."""
    chH = ch(edges, i)
    chd = ch(del_idx(edges, j), i)
    # after contracting j, the marked edge i may have become a loop; find it
    ec = con_idx(edges, j)
    h_edge = edges[i]
    # locate h in contracted list (may have changed labels)
    cand = None
    for k, e in enumerate(ec):
        if e == h_edge or (e[1], e[0]) == h_edge:
            cand = k
            break
    if cand is None:
        return None, 'h lost after contraction'
    chc = ch(ec, cand)
    d = sp.Poly(sp.expand(
        (chH.as_expr()-chd.as_expr()-t**2*chc.as_expr())/t), t)
    return d, 'OK'


def make_edges(pv, qv, rv, sv, facs, topology):
    edges = []
    for kind, key in enumerate(('b01', 'b12', 'b02')):
        for _ in range(facs[key]):
            edges.append(((0, 1), (1, 2), (0, 2))[kind])
    for j, (m0, m1, m2) in enumerate(facs['stars']):
        v = 7+j
        for _ in range(m0):
            edges.append((v, 0))
        for _ in range(m1):
            edges.append((v, 1))
        for _ in range(m2):
            edges.append((v, 2))
    for v, mults in zip((3, 4, 5, 6), (pv, qv, rv, sv)):
        for i_, m in enumerate(mults):
            for _ in range(m):
                edges.append((v, i_))
    nt = []
    if topology == 'parallel':
        nt = [(3, 4), (3, 4)]
    elif topology == 'path3':
        nt = [(3, 4), (4, 5), (5, 6)]
    elif topology == 'triangle3':
        nt = [(3, 4), (4, 5), (3, 5)]
    elif topology == 'star3':
        nt = [(3, 4), (3, 5), (3, 6)]
    return edges + nt, len(edges)


def sign(poly):
    return min(int(x) for x in poly.all_coeffs())


def main():
    rng = random.Random(20261111)
    rep = {'sympy': sp.__version__, 'by_topology': {}}
    for topology in ('parallel', 'path3', 'triangle3', 'star3'):
        rec = {'checked': 0, 'C_h_neg': 0, 'D_neg': 0, 'E_neg': 0,
               'h_lost': 0, 'examples': []}
        for case in range(45):
            pv = tuple(rng.randint(0, 1) for _ in range(3))
            qv = tuple(rng.randint(0, 1) for _ in range(3))
            rv = tuple(rng.randint(0, 1) for _ in range(3))
            sv = tuple(rng.randint(0, 1) for _ in range(3))
            facs = {'b01': rng.randint(0, 1), 'b12': rng.randint(0, 1),
                    'b02': rng.randint(0, 1), 'stars': []}
            edges, off = make_edges(pv, qv, rv, sv, facs, topology)
            if len(edges) > 14:
                continue
            h = off
            chH = ch(edges, h)
            rec['checked'] += 1
            if sign(chH) < 0:
                rec['C_h_neg'] += 1
            if len(edges) - off >= 2:
                d, status = crossing(edges, h, off+1)
                if status != 'OK':
                    rec['h_lost'] += 1
                else:
                    if sign(d) < 0:
                        rec['D_neg'] += 1
                    if len(edges)-off >= 3:
                        # E: crossing of D along the third edge k
                        k = off+2
                        # D(H), D(H-k), D(H/k)
                        d0 = crossing(del_idx(edges, k), h, off+1)
                        ek = con_idx(edges, k)
                        h_edge = edges[h]
                        cand = None
                        for kk, e in enumerate(ek):
                            if e == h_edge or (e[1], e[0]) == h_edge:
                                cand = kk
                        g_edge = edges[off+1]
                        gcand = None
                        for kk, e in enumerate(ek):
                            if e == g_edge or (e[1], e[0]) == g_edge:
                                gcand = kk
                        if (d0[1] == 'OK' and cand is not None
                                and gcand is not None):
                            d1 = crossing(ek, cand, gcand)
                            if d1[1] == 'OK':
                                E = sp.Poly(sp.expand(
                                    (d.as_expr()-d0[0].as_expr()
                                     - t**2*d1[0].as_expr())/t), t)
                                if sign(E) < 0:
                                    rec['E_neg'] += 1
                                    if len(rec['examples']) < 3:
                                        rec['examples'].append(
                                            {'p': pv, 'q': qv, 'r': rv,
                                             'E': [int(x) for x in
                                                   E.all_coeffs()]})
        rep['by_topology'][topology] = rec
        print(topology, {k: v for k, v in rec.items() if k != 'examples'},
              flush=True)
    fn = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                      'extra_topologies.json')
    with open(fn, 'w', encoding='utf-8') as f:
        json.dump(rep, f, ensure_ascii=False, indent=1)


if __name__ == '__main__':
    main()
