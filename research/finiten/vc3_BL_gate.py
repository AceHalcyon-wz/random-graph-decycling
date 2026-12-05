import numpy as np, random, json, sys, itertools
sys.path.insert(0, 'research/finiten')
from type_engine import five_types, delta_poly, contract_edge, polar5, polymul, polyadd

def vc3_graph(rng, nb):
    # cover {0,1,2}; B vertices 3..3+nb-1; neighbourhoods avoid {0,1} and {1,2}
    edges = []
    if rng.random() < 0.5:
        edges.append((0, 2))
    for b in range(3, 3 + nb):
        opts = []
        for S, add in [((0,), [(0, b)]), ((1,), [(1, b)]), ((2,), [(2, b)]),
                       ((0, 2), [(0, b), (2, b)]), ((0, 1, 2), [(0, b), (1, b), (2, b)])]:
            opts.append(add)
        ch = rng.choice(opts)
        edges.extend(ch)
    return 3 + nb, edges

def norm(n, edges):
    seen = set(); out = []
    for (a, b) in edges:
        if a == b: continue
        k = (min(a, b), max(a, b))
        if k in seen: continue
        seen.add(k); out.append(k)
    return out

def check(n, edges):
    edges = norm(n, edges)
    if len(edges) > 15: return None
    d0, ok, c = delta_poly(n, edges, 0, 1, 2)
    res = {'delta_coeff': bool(np.all(d0 >= 0)), 'BL_bad': []}
    for g, (x, y) in enumerate(edges):
        nterm = (1 if x in (0, 1, 2) else 0) + (1 if y in (0, 1, 2) else 0)
        if nterm >= 2: continue
        nt = contract_edge(n, edges, g)
        if nt is None or nt[0] < 3: continue
        n2, e2, T = nt
        a0, b0 = edges[g]
        def img(t):
            if t == b0: t = a0
            return T.get(t, None)
        ims = [img(t) for t in (0, 1, 2)]
        if any(x is None for x in ims): continue
        tu, tv, tw = ims
        if len({tu, tv, tw}) < 3: continue
        e2 = norm(n2, e2)
        if len(e2) > 15: continue
        a, b, bp, e, d = five_types(n2, e2, tu, tv, tw)
        phi = polar5(*c, a, b, bp, e, d)
        if not np.all(phi >= 0):
            res['BL_bad'].append({'g': g, 'phi': [int(t) for t in phi]})
        else:
            for t in (0.5, 1, 2, 5):
                if np.polyval(phi[::-1], t) < 0:
                    res['BL_bad'].append({'g': g, 't': t}); break
    return res

if __name__ == '__main__':
    rng = random.Random(int(sys.argv[1]) if len(sys.argv) > 1 else 0)
    trials = int(sys.argv[2]) if len(sys.argv) > 2 else 100
    tested = 0; bad_delta = 0; bad_bl = 0; ex = None; checked_g = 0
    for _ in range(trials):
        nb = rng.randint(1, 5)
        n, edges = vc3_graph(rng, nb)
        r = check(n, edges)
        if r is None: continue
        tested += 1
        if not r['delta_coeff']:
            bad_delta += 1
            if ex is None: ex = {'n': n, 'edges': edges, 'type': 'delta'}
        if r['BL_bad']:
            bad_bl += 1
            if ex is None: ex = {'n': n, 'edges': edges, 'BL': r['BL_bad']}
    print(json.dumps({'tested': tested, 'delta_bad': bad_delta, 'BL_bad': bad_bl, 'ex': ex}))
