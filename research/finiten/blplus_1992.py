"""R1996: (BL+) extension check at lambda = t.

A1(lam) = Br_{G1 + lam*st} = A + lam(2A-B) + lam^2 (A-B+C).
Claim: Phi_{G+st} = w^2 A1(t) + r w A1'(t) + r^2 (A-B+C),  w=Z_{G2}-R_{G2}, r=R_{G2}.
"""
import sys, random
sys.path.insert(0, '.')
from boundary_1992 import Z, Rst
from twosum_split_1992 import glue, bracket, strip, rand_side
from unmarked_adv_1992 import find_triple
from mechanism_1992 import AB
from b_c_structure import pmul, padd, psub

def nonneg(p):
    return all(x >= 0 for x in p)

def rand_nost(rng, nlo=4, nhi=7):
    n = rng.randint(nlo, nhi)
    e = [(0, 2), (1, 2)] if n >= 3 else []
    for v in range(3, n):
        e.append((rng.randrange(v), v))
    for _ in range(rng.randint(1, n)):
        a = rng.randrange(n); b = rng.randrange(n)
        if a == b or {a, b} == {0, 1}:
            continue
        if (a, b) in e or (b, a) in e:
            continue
        e.append((a, b))
    return n, e


def main():
    rng = random.Random(13579)
    ok = bad = 0
    ex = []
    for trial in range(120):
        n1, e1 = rand_nost(rng)
        if any({a, b} == {0, 1} for a, b in e1):
            continue
        tr = find_triple(n1, e1)
        if not tr:
            continue
        i, j, k = tr
        A, B, C = AB(n1, e1, i, j, k)
        n2, e2 = rand_nost(rng)
        z = Z(n2, e2); r = Rst(n2, e2, 0, 1); w = psub(z, r)
        nG, eG = glue(n1, e1, n2, e2)
        # add edge st = (0,1) at the end
        eG2 = eG + [(0, 1)]
        Phi = bracket(nG, eG2, i, j, k)
        d = psub(pmul([2], A), B)      # A1'(0)=2A-B
        e = padd(psub(A, B), C)        # (A-B+C)
        A1 = padd(padd(A, [0] + list(d)), [0, 0] + list(e))  # A + t*d + t^2*e
        A1p = padd(d, [0] + [2 * x for x in e])              # d + 2t*e
        pred = padd(padd(pmul(pmul(w, w), A1), pmul(pmul(r, w), A1p)), pmul(pmul(r, r), e))
        if strip(list(Phi)) == strip(list(pred)):
            ok += 1
        else:
            bad += 1
            if len(ex) < 3:
                ex.append((n1, e1, (i, j, k), strip(list(Phi))[:8], strip(list(pred))[:8]))
    print('(BL+) lambda=t identity: ok', ok, 'bad', bad)
    for e in ex:
        print(' ', e)

if __name__ == '__main__':
    main()
