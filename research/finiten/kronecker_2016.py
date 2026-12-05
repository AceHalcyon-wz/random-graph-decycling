"""R2016: Kronecker digit gate for MTP (exact coefficientwise test with big ints).

Substitute w_h = B^{3^h} with B = 2^SHIFT.  Since every exponent alpha_h in Delta is
in {0,1,2}, the monomial alpha maps to the unique integer position sum alpha_h 3^h.
After evaluation Delta(B^{.}) is an integer whose base-B digits are the coefficients,
up to borrows: a negative coefficient c with |c| <= B/2 forces a digit in [B/2, B).
Hence "all digits < B/2" <=> "all coefficients >= 0" (given |coeffs| < B/2).
"""
import random, sys, time
sys.path.insert(0, '.')

def forests_masks(n, E):
    out = []
    for m in range(1 << len(E)):
        par = list(range(n))
        def find(z):
            while par[z] != z:
                par[z] = par[par[z]]; z = par[z]
            return z
        ok = True
        for i, (a, b) in enumerate(E):
            if (m >> i) & 1:
                ra, rb = find(a), find(b)
                if ra == rb:
                    ok = False; break
                par[ra] = rb
        if ok:
            out.append(m)
    return out

def contract(n, E, labels):
    par = list(range(n))
    def find(z):
        while par[z] != z:
            par[z] = par[par[z]]; z = par[z]
        return z
    for i in labels:
        a, b = E[i]
        ra, rb = find(a), find(b)
        if ra != rb:
            par[ra] = rb
    verts = sorted(set(find(x) for x in range(n)))
    idx = {v: i for i, v in enumerate(verts)}
    out = []; keep = []
    for i, (a, b) in enumerate(E):
        if i in labels:
            continue
        x, y = idx[find(a)], idx[find(b)]
        if x == y:
            continue
        out.append((x, y)); keep.append(i)
    return len(verts), out, keep

SHIFT = 64

def Zint(n, E, weights):
    tot = 0
    for m in forests_masks(n, E):
        p = 1
        for i, (a, b) in enumerate(E):
            if (m >> i) & 1:
                p *= weights[i]
        tot += p
    return tot

def delta_int(n, E, ie, jf, weights_by_edge):
    """weights_by_edge: dict orig edge idx -> big int weight (only non-marked edges)."""
    n0, e0, k0 = contract(n, E, set())
    n1, e1, k1 = contract(n, E, {ie})
    n2, e2, k2 = contract(n, E, {jf})
    n3, e3, k3 = contract(n, E, {ie, jf})
    def W(kk):
        return [weights_by_edge[i] for i in kk]
    Z = Zint(n0, e0, W(k0))
    Ze = Zint(n1, e1, W(k1))
    Zf = Zint(n2, e2, W(k2))
    Zef = Zint(n3, e3, W(k3))
    return Ze * Zf - Z * Zef

def digits_nonneg(N, shift=SHIFT):
    B = 1 << shift
    half = B >> 1
    pos = 0
    while N:
        d = N & (B - 1)
        if d >= half:
            return False, pos, d
        N >>= shift
        pos += 1
    return True, None, None

def gate(n, E, ie, jf, verbose=False):
    m = len(E)
    slots = {}
    c = 0
    for i in range(m):
        if i not in (ie, jf):
            slots[i] = c; c += 1
    weights = {i: 1 << (SHIFT * 3 ** c) for i, c in slots.items()}
    weights[ie] = 1
    weights[jf] = 1
    t0 = time.time()
    N = delta_int(n, E, ie, jf, weights)
    ok, pos, d = digits_nonneg(N)
    return ok, pos, time.time() - t0, c

if __name__ == '__main__':
    tests = [
        ('K4', 4, [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]),
        ('K5', 5, [(a, b) for a in range(5) for b in range(a + 1, 5)]),
        ('Q3', 8, [(x, x ^ (1 << b)) for x in range(8) for b in range(3) if x < (x ^ (1 << b))]),
        ('W6', 7, [(i, (i + 1) % 6) for i in range(6)] + [(i, 6) for i in range(6)]),
        ('K34', 7, [(a, 3 + b) for a in range(3) for b in range(4)]),
        ('K24plus', 6, [(a, b) for a in range(2) for b in range(2, 6)]),
    ]
    rng = random.Random(2026)
    for _ in range(10):
        n = rng.randint(8, 10)
        allp = [(a, b) for a in range(n) for b in range(a + 1, n)]
        m = 12
        E = rng.sample(allp, m)
        tests.append(('r%d_%d' % (n, m), n, E))
    tot = 0; bad = 0
    for nm, n, E in tests:
        cnt = 0; tmax = 0.0
        for ie in range(len(E)):
            for jf in range(len(E)):
                if jf <= ie:
                    continue
                a, b = E[ie]; c, d = E[jf]
                if len({a, b, c, d}) != 3:
                    continue
                ok, pos, dt, nv = gate(n, E, ie, jf)
                tot += 1; cnt += 1
                tmax = max(tmax, dt)
                if not ok:
                    bad += 1
                    print('VIOLATION', nm, ie, jf, 'digit pos', pos)
        print('%s: pairs %d ok, max time %.1fs' % (nm, cnt, tmax))
    print('TOTAL pairs %d, violations %d' % (tot, bad))
