"""R2067: regression suite for the three load-bearing identities of the arc.
 (1) Delta_ef = b_e b_f - a c                       (R2034-A)
 (2) T = Z_uv Z_vw + Z_uw (Z - Z_5) - Z_5 Z_1        (R2036-A)
 (3) T(H) = T(H-e) + t_e^2 T(H/e) + t_e CROSS0      (R2040-A)
Run on named graphs; print PASS/FAIL per identity.
"""
import sys
sys.path.insert(0, '.')
from mtp_2012 import pmul_dict, psub_dict
from factor_2034 import poly_after, factor_check
from edge2_2040 import five, Tform, combine, shift


def T_of(n, E, tp):
    return Tform(five(n, E, len(E), *tp))


def check_delta_fact(name, n, E0, ie, jf):
    ok, _ = factor_check(n, E0, ie, jf)
    return ok


def check_T_identity(name, n, E0, tp):
    E = [(i, a, b) for i, (a, b) in enumerate(E0)]
    nv = len(E)
    cnt = five(n, E, nv, *tp)
    Z = combine(*[cnt[t] for t in ['1', 'uv', 'uw', 'vw', '5']])
    T1 = combine(pmul_dict(cnt['uv'], cnt['vw']), pmul_dict(cnt['uw'], psub_dict(Z, cnt['5'])),
                 {k: -x for k, x in pmul_dict(cnt['5'], cnt['1']).items()})
    return T1 == Tform(cnt)


def check_edge_elim(name, n, E0, tp, gi):
    E = [(i, a, b) for i, (a, b) in enumerate(E0)]
    nv = len(E)
    TH = T_of(n, E, tp)
    g_orig, ga, gb = E[gi]
    E1 = [e for e in E if e[0] != g_orig]
    f1 = five(n, E1, nv, *tp)
    E2 = []
    for (o, a, b) in E1:
        a2 = ga if a == gb else a; b2 = ga if b == gb else b
        if a2 != b2: E2.append((o, a2, b2))
    f2 = five(n, E2, nv, *tp)
    pos = [pmul_dict(f1['uv'], f2['vw']), pmul_dict(f2['uv'], f1['vw']),
           pmul_dict(f1['uw'], f2['d']), pmul_dict(f2['uw'], f1['d'])]
    neg = [pmul_dict(f1['5'], f2['1']), pmul_dict(f2['5'], f2 and f1['1'])]
    neg = [pmul_dict(f1['5'], f2['1']), pmul_dict(f2['5'], f1['1'])]
    cross = combine(*pos, *[{k: -x for k, x in t.items()} for t in neg])
    rhs = combine(Tform(f1), shift(Tform(f2), g_orig, 2, nv), shift(cross, g_orig, 1, nv))
    return rhs == TH


if __name__ == '__main__':
    K4 = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]
    C6 = [(i, (i + 1) % 6) for i in range(6)]
    K33 = [(a, 3 + b) for a in range(3) for b in range(3)]
    print('(1) Delta = b_e b_f - a c :', 
          check_delta_fact('K4', 4, K4, 0, 3),
          check_delta_fact('C6', 6, C6, 1, 2),
          check_delta_fact('K33', 6, K33, 0, 4), flush=True)
    print('(2) T-identity :',
          check_T_identity('K4', 4, K4, (0, 1, 2)),
          check_T_identity('C6', 6, C6, (0, 2, 4)),
          check_T_identity('K33', 6, K33, (0, 1, 3)), flush=True)
    print('(3) edge elimination :',
          check_edge_elim('K4', 4, K4, (0, 1, 2), 4),
          check_edge_elim('C6', 6, C6, (0, 2, 4), 5),
          check_edge_elim('K33', 6, K33, (0, 1, 3), 6), flush=True)
