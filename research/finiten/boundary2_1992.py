"""R1992b: D2 on the (BL)-relevant domain: f incident to s (or t), g incident likewise.

D2(f,g) = Z0*R_fg - R0*Z_fg + Z_g*R_f - R_g*Z_f.
Test matrix: (f at s, g at s), (f at s, g at t), (f at s, g free), (f at t, g at s).
"""
import sys, random
sys.path.insert(0, '.')
from boundary_1992 import Z, Rst, rand_graph, nonneg
from b_c_structure import pmul, padd, psub

def d2(n, edges, i, j):
    return padd(psub(pmul(Z(n, edges), Rst(n, edges, 0, 1, contract=(i, j))),
                     pmul(Rst(n, edges, 0, 1), Z(n, edges, contract=(i, j)))),
                psub(pmul(Z(n, edges, contract=(j,)), Rst(n, edges, 0, 1, contract=(i,))),
                     pmul(Rst(n, edges, 0, 1, contract=(j,)), Z(n, edges, contract=(i,)))))

def main():
    rng = random.Random(4242)
    stats = {}
    examples = []
    for trial in range(200):
        n, edges = rand_graph(rng)
        m = len(edges)
        def at(v, skip01=True):
            out = []
            for idx, (a, b) in enumerate(edges):
                if skip01 and {a, b} == {0, 1}:
                    continue
                if a == v or b == v:
                    out.append(idx)
            return out
        cases = []
        for i in at(0):
            for j in at(0):
                if i < j:
                    cases.append(('ss', i, j))
            for j in at(1):
                cases.append(('st', i, j))
            for j in range(m):
                if {edges[j][0], edges[j][1]} == {0, 1}:
                    continue
                if j not in at(0) and j not in at(1):
                    cases.append(('sfree', i, j))
        for i in at(1):
            for j in at(0):
                cases.append(('ts', i, j))
        for tag, i, j in cases:
            v = d2(n, edges, i, j)
            ok = nonneg(v)
            o, b = stats.get(tag, (0, 0))
            stats[tag] = (o + (1 if ok else 0), b + (0 if ok else 1))
            if not ok and len(examples) < 6:
                examples.append((tag, n, edges, i, j, v[:8]))
    for tag, (o, b) in sorted(stats.items()):
        print('D2 domain', tag, ': ok', o, 'bad', b)
    for ex in examples:
        print('  bad', ex)

if __name__ == '__main__':
    main()
