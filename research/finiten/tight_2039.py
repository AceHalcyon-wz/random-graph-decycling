"""R2039: tightness families of the T-form.
T = Zuv*Zvw + Zuw*(Z-Z5) - Z5*Z1  (proved positive coefficientwise on gates).
Question: on which graphs/triples is T identically 0?  Candidates: disconnected H with u,v,w in
three distinct components (trivial); paths/trees with the triple in order; spider graphs.
"""
import sys, itertools
from collections import defaultdict
sys.path.insert(0, '.')
from mtp_2012 import pmul_dict, psub_dict, forests_masks


def five(n, E, u, v, w):
    nv = len(E)
    Zp = defaultdict(int)
    cls = {t: defaultdict(int) for t in ['1', 'uv', 'uw', 'vw', '5']}
    for mask in forests_masks(n, E):
        key = [0] * nv
        for i in range(nv):
            if (mask >> i) & 1:
                key[i] += 1
        k = tuple(key)
        par = list(range(n))
        def find(x):
            while par[x] != x:
                par[x] = par[par[x]]
                x = par[x]
            return x
        for i in range(nv):
            if (mask >> i) & 1:
                a, b = E[i]
                ra, rb = find(a), find(b)
                if ra != rb:
                    par[ra] = rb
        su = {cc: find(cc) for cc in (u, v, w)}
        same = (su[u] == su[v], su[u] == su[w], su[v] == su[w])
        tag = ('5' if same == (True, True, True) else
               'uv' if same == (True, False, False) else
               'uw' if same == (False, True, False) else
               'vw' if same == (False, False, True) else '1')
        Zp[k] += 1
        cls[tag][k] += 1
    Z = dict(Zp)
    out = {t: dict(cls[t]) for t in ['1', 'uv', 'uw', 'vw', '5']}
    out['d'] = psub_dict(Z, dict(cls['5']))
    return out


def Tform(f):
    T1 = pmul_dict(f['uv'], f['vw'])
    T2 = pmul_dict(f['uw'], f['d'])
    T3 = pmul_dict(f['5'], f['1'])
    T = {}
    for k in set(T1) | set(T2) | set(T3):
        x = T1.get(k, 0) + T2.get(k, 0) - T3.get(k, 0)
        if x:
            T[k] = x
    return T


def show(name, n, E, u, v, w):
    f = five(n, E, u, v, w)
    T = Tform(f)
    print('%-14s n=%d m=%d tp=(%d,%d,%d)  T==0? %s  #mono=%d  neg=%d' %
          (name, n, len(E), u, v, w, len(T) == 0, len(T),
           sum(1 for x in T.values() if x < 0)), flush=True)
    return len(T) == 0


if __name__ == '__main__':
    # path 0-1-2-3-4-5
    P6 = [(i, i + 1) for i in range(5)]
    show('path in-order', 6, P6, 0, 2, 4)
    show('path in-order2', 6, P6, 1, 3, 5)
    show('path u-v-w adj', 6, P6, 0, 1, 2)
    # disconnected: u,v,w in three separate components
    E3 = [(0, 1), (2, 3), (4, 5)]
    show('3 components', 6, E3, 0, 2, 4)
    # star with center c=0 and leaves 1,2,3 (+ extra leaf)
    S = [(0, 1), (0, 2), (0, 3), (0, 4)]
    show('star leaves', 5, S, 1, 2, 3)
    show('star center-v', 5, S, 1, 0, 2)
    # path plus chord
    E = P6 + [(0, 3)]
    show('path+chord', 6, E, 1, 2, 5)
    # cycle C6
    C6 = [(i, (i + 1) % 6) for i in range(6)]
    show('C6', 6, C6, 0, 2, 4)
    show('C6 adj', 6, C6, 0, 1, 2)
    # theta: two vertices + 3 paths of length 2
    Th = [(0, 2), (2, 1), (0, 3), (3, 1), (0, 4), (4, 1)]
    show('theta', 5, Th, 2, 3, 4)
    show('theta terminals', 5, Th, 0, 1, 2)
