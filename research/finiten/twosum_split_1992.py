"""R1992: general split 2-sum factorization of the (BL) bracket.

G = G1 glue G2 at {s,t}.  Bracket B(G)=Z_{G/e}Z_{G/fg}+Z_{G/f}Z_{G/eg}-Z_{G/g}Z_{G/ef}-Z_G Z_{G/efg}.

Claim A (e in G1; f,g in G2):
  B = (Z1_0 R1_e - Z1_e R1_0)*(Z2_0 R2_fg - R2_0 Z2_fg + Z2_g R2_f - R2_g Z2_f)
Claim B (e,f in G1; g in G2):
  B = (Z2_0 R2_g + R2_0 Z2_g)*(Z1_0 R1_ef + R1_0 Z1_ef - Z1_e R1_f - R1_e Z1_f)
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
        ok = True
        k = 0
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

def glue(n1, e1, n2, e2):
    mp = {i: (0 if i == 0 else (1 if i == 1 else n1 + i - 2)) for i in range(n2)}
    edges = list(e1) + [(mp[a], mp[b]) for (a, b) in e2]
    return n1 + n2 - 2, edges

def bracket(nG, eG, ge, gf, gg):
    return psub(padd(pmul(Z(nG, eG, contract=(ge,)), Z(nG, eG, contract=(gf, gg))),
                     pmul(Z(nG, eG, contract=(gf,)), Z(nG, eG, contract=(ge, gg)))),
                padd(pmul(Z(nG, eG, contract=(gg,)), Z(nG, eG, contract=(ge, gf))),
                     pmul(Z(nG, eG), Z(nG, eG, contract=(ge, gf, gg)))))

def strip(p):
    p = list(p)
    while len(p) > 1 and p[-1] == 0:
        p.pop()
    return p

def rand_side(rng, nlo=4, nhi=7):
    n = rng.randint(nlo, nhi)
    edges = []
    for v in range(1, n):
        edges.append((rng.randrange(v), v))
    for _ in range(rng.randint(1, n)):
        a = rng.randrange(n); b = rng.randrange(n)
        if a == b or {a, b} == {0, 1}:
            continue
        if (a, b) in edges or (b, a) in edges:
            continue
        edges.append((a, b))
    return n, edges

def main():
    rng = random.Random(2027)
    okA = badA = okB = badB = 0
    for trial in range(150):
        n1, e1 = rand_side(rng)
        n2, e2 = rand_side(rng)
        c1 = [i for i, (a, b) in enumerate(e1) if 0 not in (a, b) and 1 not in (a, b)]
        c2 = [i for i, (a, b) in enumerate(e2) if 0 not in (a, b) and 1 not in (a, b)]
        if len(c1) < 2 or len(c2) < 2:
            continue
        nG, eG = glue(n1, e1, n2, e2)
        off = len(e1)
        # Claim A: e in G1, f,g in G2
        ie = rng.choice(c1); jf, kg = rng.sample(c2, 2)
        B = bracket(nG, eG, ie, off + jf, off + kg)
        d1 = psub(pmul(Z(n1, e1), Rst(n1, e1, 0, 1, contract=(ie,))),
                  pmul(Z(n1, e1, contract=(ie,)), Rst(n1, e1, 0, 1)))
        br2 = padd(psub(pmul(Z(n2, e2), Rst(n2, e2, 0, 1, contract=(jf, kg))),
                        pmul(Rst(n2, e2, 0, 1), Z(n2, e2, contract=(jf, kg)))),
                   psub(pmul(Z(n2, e2, contract=(kg,)), Rst(n2, e2, 0, 1, contract=(jf,))),
                        pmul(Rst(n2, e2, 0, 1, contract=(kg,)), Z(n2, e2, contract=(jf,)))))
        predA = pmul(d1, br2)
        if strip(B) == strip(predA):
            okA += 1
        else:
            badA += 1
            if badA <= 2:
                print('A mismatch', trial, strip(B)[:10], strip(predA)[:10])
        # Claim B (general three-term form): e,f in G1, g in G2
        ie2, jf2 = rng.sample(c1, 2); kg2 = rng.choice(c2)
        B2 = bracket(nG, eG, ie2, jf2, off + kg2)
        # side data
        Z10 = Z(n1, e1); Z1e = Z(n1, e1, contract=(ie2,)); Z1f = Z(n1, e1, contract=(jf2,))
        Z1ef = Z(n1, e1, contract=(ie2, jf2))
        R10 = Rst(n1, e1, 0, 1); R1e = Rst(n1, e1, 0, 1, contract=(ie2,))
        R1f = Rst(n1, e1, 0, 1, contract=(jf2,)); R1ef = Rst(n1, e1, 0, 1, contract=(ie2, jf2))
        Z20 = Z(n2, e2); Z2g = Z(n2, e2, contract=(kg2,))
        R20 = Rst(n2, e2, 0, 1); R2g = Rst(n2, e2, 0, 1, contract=(kg2,))
        t1 = pmul(pmul([2], pmul(Z20, Z2g)), psub(pmul(Z1e, Z1f), pmul(Z10, Z1ef)))
        t2 = pmul(pmul([2], pmul(R20, R2g)), psub(pmul(R1e, R1f), pmul(R10, R1ef)))
        t3 = pmul(padd(pmul(Z20, R2g), pmul(R20, Z2g)),
                  padd(padd(pmul(Z10, R1ef), pmul(R10, Z1ef)),
                       psub([0], padd(pmul(Z1e, R1f), pmul(R1e, Z1f)))))
        predB = padd(padd(t1, t2), t3)
        if strip(B2) == strip(predB):
            okB += 1
        else:
            badB += 1
            if badB <= 2:
                print('B mismatch', trial, strip(B2)[:10], strip(predB)[:10])
    print('split A (e|fg): ok', okA, 'bad', badA)
    print('split B (ef|g): ok', okB, 'bad', badB)

if __name__ == '__main__':
    main()
