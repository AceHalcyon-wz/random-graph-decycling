"""R1992: boundary inequalities D1/D2 and the corrected claim-B three-term identity.

D1: Z0*R_e - Z_e*R0  >= 0  (coefficientwise) for edge e in a graph with terminals s,t.
D2: Z0*R_fg - R0*Z_fg + Z_g*R_f - R_g*Z_f >= 0 for edges f,g.
Claim B general: for split (ef | g),
 B = 2 Z2_0 Z2_g (Z1_e Z1_f - Z1_0 Z1_ef) + 2 R2_0 R2_g (R1_e R1_f - R1_0 R1_ef)
     + (Z2_0 R2_g + R2_0 Z2_g)(Z1_0 R1_ef + R1_0 Z1_ef - Z1_e R1_f - R1_e Z1_f).
"""
import sys, random
sys.path.insert(0, '.')
from second_shell_electrical import forest_counts
from b_c_structure import pmul, padd, psub

def _reduce(n, edges, drop=(), contract=()):
    par = list(range(n))
    def find(x):
        while par[x] != x:
            par[x] = par[par[x]]; x = par[x]
        return x
    for i in contract:
        a, b = edges[i]
        ra, rb = find(a), find(b)
        if ra != rb:
            par[ra] = rb
    verts = sorted(set(find(x) for x in range(n)))
    idx = {v: k for k, v in enumerate(verts)}
    E = []
    for i, (a, b) in enumerate(edges):
        if i in drop or i in contract:
            continue
        x, y = idx[find(a)], idx[find(b)]
        if x != y:
            E.append((x, y))
    return len(verts), E, idx, find

def Z(n, edges, drop=(), contract=()):
    nn, E, _, _ = _reduce(n, edges, drop, contract)
    return forest_counts(nn, E)

def Rst(n, edges, s, t, drop=(), contract=()):
    nn, E, idx, find = _reduce(n, edges, drop, contract)
    ss, tt = idx[find(s)], idx[find(t)]
    m = len(E)
    cnt = [0] * (m + 1)
    for mask in range(1 << m):
        p2 = list(range(nn))
        def f2(x):
            while p2[x] != x:
                p2[x] = p2[p2[x]]; x = p2[x]
            return x
        ok = True; k = 0
        for i in range(m):
            if (mask >> i) & 1:
                a, b = E[i]
                ra, rb = f2(a), f2(b)
                if ra == rb:
                    ok = False; break
                p2[ra] = rb; k += 1
        if ok and f2(ss) == f2(tt):
            cnt[k] += 1
    return cnt

def nonneg(p):
    return all(x >= 0 for x in p)

def rand_graph(rng, nlo=4, nhi=7, extra=None):
    n = rng.randint(nlo, nhi)
    edges = []
    for v in range(1, n):
        edges.append((rng.randrange(v), v))
    ex = extra if extra is not None else rng.randint(1, n)
    for _ in range(ex):
        a = rng.randrange(n); b = rng.randrange(n)
        if a == b or {a, b} == {0, 1}:
            continue
        if (a, b) in edges or (b, a) in edges:
            continue
        edges.append((a, b))
    return n, edges

def main():
    rng = random.Random(777)
    d1_ok = d1_bad = 0
    d2_ok = d2_bad = 0
    d1_examples = []
    d2_examples = []
    for trial in range(120):
        n, edges = rand_graph(rng)
        m = len(edges)
        if m < 3:
            continue
        for ie in range(m):
            a, b = edges[ie]
            if {a, b} == {0, 1}:
                continue
            v = psub(pmul(Z(n, edges), Rst(n, edges, 0, 1, contract=(ie,))),
                     pmul(Z(n, edges, contract=(ie,)), Rst(n, edges, 0, 1)))
            if nonneg(v):
                d1_ok += 1
            else:
                d1_bad += 1
                if len(d1_examples) < 3:
                    d1_examples.append((n, edges, ie, v[:8]))
        for i in range(m):
            for j in range(i + 1, m):
                if {edges[i][0], edges[i][1]} == {0, 1} or {edges[j][0], edges[j][1]} == {0, 1}:
                    continue
                # f=i, g=j
                v = padd(psub(pmul(Z(n, edges), Rst(n, edges, 0, 1, contract=(i, j))),
                              pmul(Rst(n, edges, 0, 1), Z(n, edges, contract=(i, j)))),
                         psub(pmul(Z(n, edges, contract=(j,)), Rst(n, edges, 0, 1, contract=(i,))),
                              pmul(Rst(n, edges, 0, 1, contract=(j,)), Z(n, edges, contract=(i,)))))
                if nonneg(v):
                    d2_ok += 1
                else:
                    d2_bad += 1
                    if len(d2_examples) < 3:
                        d2_examples.append((n, edges, i, j, v[:8]))
    print('D1 coefficientwise: ok', d1_ok, 'bad', d1_bad)
    for ex in d1_examples:
        print('  D1 bad example', ex)
    print('D2 coefficientwise: ok', d2_ok, 'bad', d2_bad)
    for ex in d2_examples:
        print('  D2 bad example', ex)

if __name__ == '__main__':
    main()
