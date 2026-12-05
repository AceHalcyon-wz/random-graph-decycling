"""R1999: (ef;g) split -- lambda coefficients of Phi_{G+lambda st}.

Phi_G(lambda) = 2 Z2 Z2g * alpha(lam) + 2 R2 R2g * beta(lam) + (Z2 R2g + R2 Z2g) * gamma(lam),
alpha(lam) = Z1e(lam)Z1f(lam) - Z1z(lam)Z1ef(lam)  (Z1z = emptyset)
beta(lam)  = R1e(lam)R1f(lam) - R1z(lam)R1ef(lam)
gamma(lam)= Z1z R1ef + R1z Z1ef - Z1e R1f - R1e Z1f   (each at lam)
with Z1S(lam)=z_S+lam w_S, R1S(lam)=r_S+lam w_S.
Check all three lambda-coefficients (combinations) >= 0 coefficientwise.
"""
import sys, random, itertools
sys.path.insert(0, '.')
from boundary_1992 import Z, Rst
from twosum_split_1992 import rand_side
from b_c_structure import pmul, padd, psub

def nonneg(p):
    return all(x >= 0 for x in p)

def poly_from_coeffs(c0, c1, c2):
    return (c0, c1, c2)

def main():
    rng = random.Random(787878)
    tot = 0
    ok0 = ok1 = ok2 = 0
    ex = []
    for trial in range(120):
        n1, e1 = rand_side(rng)
        m = len(e1)
        cand = [i for i in range(m) if {e1[i][0], e1[i][1]} != {0, 1}]
        pair = None
        for i in cand:
            a, b = e1[i]
            for j in cand:
                if j == i:
                    continue
                c, d = e1[j]
                if len({a, b} & {c, d}) == 1:
                    pair = (i, j)
                    break
            if pair:
                break
        if not pair:
            continue
        i, j = pair
        n2, e2 = rand_side(rng)
        g2 = [k for k in range(len(e2)) if {e2[k][0], e2[k][1]} != {0, 1}]
        if not g2:
            continue
        kg = rng.choice(g2)
        # side data of G1
        z = {}; r = {}; w = {}
        for S in [(), (i,), (j,), (i, j)]:
            z[S] = Z(n1, e1, contract=S)
            r[S] = Rst(n1, e1, 0, 1, contract=S)
            w[S] = psub(z[S], r[S])
        def alpha(use):
            p = use
            return [psub(pmul(p[(i,)], p[(j,)]), pmul(p[()], p[(i, j)])),
                    psub(padd(pmul(p[(i,)], w[(j,)]), pmul(w[(i,)], p[(j,)])),
                         padd(pmul(p[()], w[(i, j)]), pmul(w[()], p[(i, j)]))),
                    psub(pmul(w[(i,)], w[(j,)]), pmul(w[()], w[(i, j)]))]
        a = alpha(z); b = alpha(r)
        # gamma
        def gamma():
            g0 = psub(padd(pmul(z[()], r[(i, j)]), pmul(r[()], z[(i, j)])),
                      padd(pmul(z[(i,)], r[(j,)]), pmul(r[(i,)], z[(j,)])))
            g1 = psub(padd(padd(pmul(z[()], w[(i, j)]), pmul(w[()], r[(i, j)])),
                           padd(pmul(w[()], z[(i, j)]), pmul(r[()], w[(i, j)]))),
                      padd(padd(pmul(z[(i,)], w[(j,)]), pmul(w[(i,)], r[(j,)])),
                           padd(pmul(w[(i,)], z[(j,)]), pmul(r[(i,)], w[(j,)]))))
            g2_ = psub(padd(pmul(w[()], w[(i, j)]), pmul(w[()], w[(i, j)])),
                       padd(pmul(w[(i,)], w[(j,)]), pmul(w[(i,)], w[(j,)])))
            return [g0, g1, g2_]
        gm = gamma()
        # G2 data
        Z2 = Z(n2, e2); R2 = Rst(n2, e2, 0, 1)
        Z2g = Z(n2, e2, contract=(kg,)); R2g = Rst(n2, e2, 0, 1, contract=(kg,))
        c1 = pmul(pmul([2], pmul(Z2, Z2g)), a[0])
        c1 = padd(c1, pmul(pmul([2], pmul(R2, R2g)), b[0]))
        c1 = padd(c1, pmul(padd(pmul(Z2, R2g), pmul(R2, Z2g)), gm[0]))
        c2 = pmul(pmul([2], pmul(Z2, Z2g)), a[1])
        c2 = padd(c2, pmul(pmul([2], pmul(R2, R2g)), b[1]))
        c2 = padd(c2, pmul(padd(pmul(Z2, R2g), pmul(R2, Z2g)), gm[1]))
        c3 = pmul(pmul([2], pmul(Z2, Z2g)), a[2])
        c3 = padd(c3, pmul(pmul([2], pmul(R2, R2g)), b[2]))
        c3 = padd(c3, pmul(padd(pmul(Z2, R2g), pmul(R2, Z2g)), gm[2]))
        tot += 1
        ok0 += nonneg(c1); ok1 += nonneg(c2); ok2 += nonneg(c3)
        if not (nonneg(c1) and nonneg(c2) and nonneg(c3)) and len(ex) < 4:
            ex.append((n1, e1, (i, j), list(c1)[:6], list(c2)[:6], list(c3)[:6]))
    print('(ef;g) lambda coefficients: cases', tot, ' lam0 ok', ok0, ' lam1 ok', ok1, ' lam2 ok', ok2)
    for e in ex:
        print(' ', e)

if __name__ == '__main__':
    main()
