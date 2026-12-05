"""R1996: identification lemma w_S = Z_{(G/S)*},  H* = G/(s~t).

For S subset of marked edges (none equal to st), forests of G/S not connecting
s,t biject with forests of (G/S) with s,t identified.  Hence
  w_S = Z_{H*/S},   W = A - B + C = Br_{H*}(Z,Z) = Phi-type bracket of H*.
Also verify Br_{G + lambda*st} = A + lambda(2A-B) + lambda^2 W (as lambda-coeffs).
"""
import sys, random
sys.path.insert(0, '.')
from boundary_1992 import Z, Rst
from twosum_split_1992 import rand_side
from unmarked_adv_1992 import find_triple
from mechanism_1992 import AB
from b_c_structure import pmul, padd, psub

def strip(p):
    p = list(p)
    while len(p) > 1 and p[-1] == 0:
        p.pop()
    return p

def identify(n, edges, s=0, t=1):
    mp = {}
    nxt = 0
    for v in range(n):
        if v == t:
            mp[v] = mp[s]
        else:
            mp[v] = nxt
            nxt += 1
    out = []
    for (a, b) in edges:
        x, y = mp[a], mp[b]
        if x == y:
            continue
        out.append((x, y))
    return nxt, out

def contract_edges(n, edges, S):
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
    verts = sorted(set(find(x) for x in range(n)))
    idx = {v: k for k, v in enumerate(verts)}
    E = []
    for i, (a, b) in enumerate(edges):
        if i in S:
            continue
        x, y = idx[find(a)], idx[find(b)]
        if x != y:
            E.append((x, y))
    return len(verts), E

def main():
    rng = random.Random(60606)
    perS_ok = perS_bad = 0
    br_ok = br_bad = 0
    ex = []
    for trial in range(120):
        n, edges = rand_side(rng)
        tr = find_triple(n, edges)
        if not tr:
            continue
        i, j, k = tr
        # per-S identification
        for S in [(), (i,), (j,), (k,), (i, j), (i, k), (j, k), (i, j, k)]:
            if any({edges[x][0], edges[x][1]} == {0, 1} for x in S):
                continue
            w = psub(Z(n, edges, contract=S), Rst(n, edges, 0, 1, contract=S))
            nS, eS = contract_edges(n, edges, set(S))
            nH, eH = identify(nS, eS)
            zH = Z(nH, eH)
            if strip(w) == strip(zH):
                perS_ok += 1
            else:
                perS_bad += 1
        # bracket identity
        A, B, C = AB(n, edges, i, j, k)
        W = padd(psub(A, B), C)
        nH, eH = identify(n, edges)
        # bracket on H* using the same edge ids: need mapping of i,j,k after identification
        # identify() drops loops; edges i,j,k must survive (not incident to 0/1 both). Recompute ids.
        mp = {}
        nxt = 0
        for v in range(n):
            if v == 1:
                mp[v] = mp[0]
            else:
                mp[v] = nxt
                nxt += 1
        newlab = {}
        ptr = 0
        for idx2, (a, b) in enumerate(edges):
            x, y = mp[a], mp[b]
            if x == y:
                continue
            newlab[idx2] = ptr
            ptr += 1
        ii, jj, kk = newlab[i], newlab[j], newlab[k]
        def zz(*c):
            return Z(nH, eH, contract=c)
        BrH = psub(padd(pmul(zz(ii), zz(jj, kk)), pmul(zz(jj), zz(ii, kk))),
                   padd(pmul(zz(kk), zz(ii, jj)), pmul(zz(), zz(ii, jj, kk))))
        if strip(W) == strip(BrH):
            br_ok += 1
        else:
            br_bad += 1
            if len(ex) < 3:
                ex.append((n, edges, (i, j, k), list(W)[:8], list(BrH)[:8]))
    print('per-S identification w_S == Z_{H*/S}:', perS_ok, 'ok', perS_bad, 'bad')
    print('bracket identity W == Br_{H*}:', br_ok, 'ok', br_bad, 'bad')
    for e in ex:
        print(' ', e)

if __name__ == '__main__':
    main()
