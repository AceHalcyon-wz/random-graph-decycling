"""R1996 (fixed): identification lemma w_S = Z_{(G/S) with s,t identified}.

Uses root-based identification of the images of s,t after contracting S.
"""
import sys, random
sys.path.insert(0, '.')
from boundary_1992 import Z, Rst
from twosum_split_1992 import rand_side
from unmarked_adv_1992 import find_triple
from mechanism_1992 import AB
from b_c_structure import padd, psub

def strip(p):
    p = list(p)
    while len(p) > 1 and p[-1] == 0:
        p.pop()
    return p

def contract_then_identify(n, edges, S, s=0, t=1):
    par = list(range(n))
    def find(x):
        while par[x] != x:
            par[x] = par[par[x]]; x = par[x]
        return x
    for i in S:
        a, b = edges[i]
        ra, rb = find(a), find(b)
        if ra != rb:
            par[ra] = rb
    rs, rt = find(s), find(t)
    # components
    comps = {}
    for v in range(n):
        r = find(v)
        if r not in comps:
            comps[r] = len(comps)
    # identify rs and rt
    remap = {}
    nxt = 0
    seen = {}
    for r, c in comps.items():
        if r == rt:
            remap[r] = remap[rs]
        else:
            remap[r] = nxt
            nxt += 1
    # careful: order of iteration matters; ensure rs processed first
    remap = {}
    nxt = 0
    order = [r for r in comps if r != rt]
    for r in order:
        remap[r] = nxt
        nxt += 1
    remap[rt] = remap[rs]
    E = []
    for i, (a, b) in enumerate(edges):
        if i in S:
            continue
        x, y = remap[find(a)], remap[find(b)]
        if x == y:
            continue
        E.append((x, y))
    return nxt, E

def main():
    rng = random.Random(60606)
    perS_ok = perS_bad = 0
    badS = []
    for trial in range(120):
        n, edges = rand_side(rng)
        tr = find_triple(n, edges)
        if not tr:
            continue
        i, j, k = tr
        for S in [(), (i,), (j,), (k,), (i, j), (i, k), (j, k), (i, j, k)]:
            if any({edges[x][0], edges[x][1]} == {0, 1} for x in S):
                continue
            w = psub(Z(n, edges, contract=S), Rst(n, edges, 0, 1, contract=S))
            nH, eH = contract_then_identify(n, edges, set(S))
            zH = Z(nH, eH)
            if strip(w) == strip(zH):
                perS_ok += 1
            else:
                perS_bad += 1
                if len(badS) < 4:
                    badS.append((n, edges, S, strip(w)[:8], strip(zH)[:8]))
        # bracket W via per-S values must equal Br of H*
        A, B, C = AB(n, edges, i, j, k)
        W = padd(psub(A, B), C)
        nH, eH = contract_then_identify(n, edges, set())
        # recompute bracket on H* by per-S identification through contract_then_identify
        idxmap = {}
        Zw = {}
        for S in [(), (i,), (j,), (k,), (i, j), (i, k), (j, k), (i, j, k)]:
            Zw[frozenset(S)] = Z(*contract_then_identify(n, edges, set(S)))
        BrH = psub(padd(pmul_list(Zw[frozenset([i])], Zw[frozenset([j, k])]),
                        pmul_list(Zw[frozenset([j])], Zw[frozenset([i, k])])),
                   padd(pmul_list(Zw[frozenset([k])], Zw[frozenset([i, j])]),
                        pmul_list(Zw[frozenset()], Zw[frozenset([i, j, k])])))
        if strip(W) == strip(BrH):
            pass
        # (report below)
    print('per-S: ok', perS_ok, 'bad', perS_bad)
    for b in badS:
        print(' bad S:', b)

def pmul_list(a, b):
    out = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i + j] += x * y
    return out

if __name__ == '__main__':
    main()
