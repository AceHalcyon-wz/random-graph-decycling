"""R1952 erratum gate: cone tilt factorisation holds for the TOTAL Z only,
not for the five-type vector. Brute-force over forests of H' vs engine on the cone."""
import sys
sys.path.insert(0, 'research/finiten')
from type_engine import five_types

def canon(p):
    m = {}; o = []
    for x in p:
        if x not in m: m[x] = len(m)
        o.append(m[x])
    return tuple(o)

def padd(a, b):
    L = max(len(a), len(b)); return [(a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0) for i in range(L)]

def pmul(a, b):
    out = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b): out[i + j] += x * y
    return out

def tilt_typed(Hn, Hedges):
    m = len(Hedges)
    keys = [(0,1,2),(0,0,1),(0,1,1),(0,1,0),(0,0,0)]
    res = [[] for _ in range(5)]
    for mask in range(1 << m):
        par = list(range(Hn))
        def find(a):
            while par[a] != a: par[a] = par[par[a]]; a = par[a]
            return a
        ok = True; wt = [1]
        for i, (a, b) in enumerate(Hedges):
            if (mask >> i) & 1:
                ra, rb = find(a), find(b)
                if ra == rb: ok = False; break
                par[ra] = rb; wt = [0] + wt
        if not ok: continue
        comps = {}
        for v in range(Hn): comps.setdefault(find(v), []).append(v)
        mult = [1]
        for c in comps.values(): mult = pmul(mult, [1, len(c)])
        j = keys.index(canon(tuple(find(v) for v in (0, 1, 2))))
        res[j] = padd(res[j], pmul(wt, mult))
    return res

def engine_typed(T_list):
    edges = []; n = 4
    for s in (0, 1, 2): edges.append((3, s))
    for T in T_list:
        v = n; n += 1
        edges.append((3, v))
        for s in T: edges.append((s, v))
    return [[int(x) for x in p] for p in five_types(n, edges, 0, 1, 2)]

def engine_Z(T_list):
    tot = [0]
    for p in engine_typed(T_list): tot = padd(tot, p)
    while tot and tot[-1] == 0: tot.pop()
    return tot

if __name__ == '__main__':
    cases = [[(0, 1)], [(0, 1, 2)], [(0, 1), (0,)], [(0, 1), (0, 1)]]
    ok_total = 0; ok_typed_fail = 0; tot = 0
    for T_list in cases:
        Hedges = []; Hn = 3 + len(T_list)
        for j, T in enumerate(T_list):
            v = 3 + j
            for s in T: Hedges.append((s, v))
        tl = tilt_typed(Hn, Hedges)
        en = engine_typed(T_list)
        tot += 1
        zt = [0]
        for p in tl: zt = padd(zt, p)
        while zt and zt[-1] == 0: zt.pop()
        if zt == engine_Z(T_list): ok_total += 1
        same_types = all((lambda a, b: (a + [0]*len(b))[:max(len(a),len(b))] == (b + [0]*len(a))[:max(len(a),len(b))])(list(tl[j]), list(en[j])) for j in range(5))
        if not same_types: ok_typed_fail += 1
        print(T_list, 'total Z equal:', zt == engine_Z(T_list), ' typed equal:', same_types)
    print('total identity', ok_total, '/', tot, '; typed mismatches', ok_typed_fail, '/', tot)
