"""R1965: shell decomposition of (BL):  [t^{2n-4-i}](t Phi) = H_i(H) - H_i(H-g) + H_i(H/g).

Uses the contract-correct terminal labels (R1958-A) and the authoritative engine.
"""
import sys, itertools, random
sys.path.insert(0, '.')
from type_engine import five_types
import numpy as np
from phi_convention import five_term
from cone_edges_phi_verify import contract_full
from second_shell_electrical import connected

def fivevec(n, edges, u, v, w):
    return [[int(x) for x in p] for p in five_types(n, edges, u, v, w)]

def phi_poly(n, edges, gi, u, v, w):
    n2, e2, img = contract_full(n, edges, gi)
    e3 = [e for i, e in enumerate(edges) if i != gi]
    cH = fivevec(n, edges, u, v, w)
    cD = fivevec(n, e3, u, v, w)
    cC = fivevec(n2, e2, img[u], img[v], img[w])
    P = [int(x) for x in five_term(cH, cC)]  # R1865-A five-term form = bilinear Phi
    return P, (cH, cD, cC)

def delta_vec(n, edges, u, v, w):
    A, B, Bp, E, D = five_types(n, edges, u, v, w)
    Z = A + B + Bp + E + D
    d1 = __import__('numpy').convolve(A + Bp + E, A + B + E)
    d2 = __import__('numpy').convolve(A, Z)
    return [int(x) for x in d1 - d2]

def main(trials=60, seed=9):
    rng = random.Random(seed)
    tot = 0; bad = 0; neg0 = 0; neg1 = 0; neg2 = 0
    for _ in range(trials):
        n = rng.randint(4, 6)
        allp = list(itertools.combinations(range(n), 2))
        m = rng.randint(n - 1, min(len(allp), 11))
        edges = rng.sample(allp, m)
        if not connected(n, edges):
            continue
        # choose g with at most one terminal endpoint; terminals chosen after g
        gi = rng.randrange(len(edges))
        a, b = edges[gi]
        others = [x for x in range(n) if x not in (a, b)]
        if len(others) < 2:
            continue
        # pick u,v,w with at most one in {a,b}
        cand = [x for x in range(n)]
        rng.shuffle(cand)
        # ensure uv, vw non-edges not required; engine handles any triple
        u, v, w = cand[0], cand[1], cand[2]
        if len({u, v, w}) < 3:
            continue
        nterm = (u in (a, b)) + (v in (a, b)) + (w in (a, b))
        if nterm > 1:
            continue
        P, (cH, cD, cC) = phi_poly(n, edges, gi, u, v, w)
        # t*Phi coefficients
        tP = [0] + P
        # Delta of H, H-g, H/g
        dH = delta_vec(n, edges, u, v, w)
        e3 = [e for i, e in enumerate(edges) if i != gi]
        dD = delta_vec(n, e3, u, v, w)
        n2, e2, img = contract_full(n, edges, gi)
        dC = delta_vec(n2, e2, img[u], img[v], img[w])
        tot += 1
        # check shells
        for i in range(0, 3):
            # H is on n vertices: H_i at degree 2n-4-i
            hh = dH[2*n-4-i] if 0 <= 2*n-4-i < len(dH) else 0
            hd = dD[2*n-4-i] if 0 <= 2*n-4-i < len(dD) else 0
            # H/g has n-1 vertices: H_i at degree 2(n-1)-4-i
            hc = dC[2*(n-1)-4-i] if 0 <= 2*(n-1)-4-i < len(dC) else 0
            pred = hh - hd + hc
            val = tP[2*n-4-i] if 2*n-4-i < len(tP) else 0
            if pred != val:
                bad += 1
                print('mismatch', n, edges, 'g', edges[gi], (u, v, w), 'shell', i, 'pred', pred, 'val', val)
                break
        else:
            v0 = tP[2*n-4] if 2*n-4 < len(tP) else 0
            if v0 < 0: neg0 += 1
            if (tP[2*n-5] if 2*n-5 < len(tP) else 0) < 0: neg1 += 1
            if (tP[2*n-6] if 2*n-6 < len(tP) else 0) < 0: neg2 += 1
    print('cases', tot, 'mismatch', bad, 'shell0<0', neg0, 'shell1<0', neg1, 'shell2<0', neg2)

if __name__ == '__main__':
    main()
