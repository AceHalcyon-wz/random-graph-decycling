import numpy as np, sys
sys.path.insert(0, 'research/finiten')
from type_engine import five_types, contract_edge, polar5

def pad(p, L): return np.pad(p, (0, L - len(p)))

def direct_phi(m, nn, g_edge):
    H = [(a, b) for a in range(m) for b in range(m, m + nn)]
    g = H.index(g_edge)
    n2, e2, T = contract_edge(m + nn, H, g)
    a0, b0 = H[g]
    def img(v):
        if v == b0: v = a0
        return T[v]
    tu, tv, tw = img(0), img(1), img(2)
    v0 = five_types(m + nn, H, 0, 1, 2)
    v1 = five_types(n2, e2, tu, tv, tw)
    L = max([len(x) for x in v0 + v1])
    v0 = [pad(x, L) for x in v0]; v1 = [pad(x, L) for x in v1]
    return list(map(int, polar5(*v0, *v1)))

if __name__ == '__main__':
    for m in [5, 6]:
        for nn in [1, 2, 3]:
            H = [(a, b) for a in range(m) for b in range(m, m + nn)]
            for x in range(m):
                g_edge = (x, m)
                if g_edge not in H: continue
                P = direct_phi(m, nn, g_edge)
                # strip trailing zeros
                while len(P) > 1 and P[-1] == 0: P.pop()
                print('m', m, 'n', nn, 'x', x, 'deg', len(P) - 1, P, flush=True)
