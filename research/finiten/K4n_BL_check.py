import sympy as sp
import numpy as np, sys
sys.path.insert(0, 'research/finiten')
from type_engine import five_types, contract_edge, polar5

# reproduce symbolic Phis for K_{4,n}
src = open('research/finiten/Kmn_BL.py').read()
head = src.split("for x in range(m):")[0]
sys.argv = ['x', '4']
exec(head)
phis = {}
for x in range(m):
    v0 = eA[:]
    for s in range(m):
        if s != x:
            v0 = fixed_step(v0, x, s)
    cG = expand_block(v0, n - 1)
    vG = project5(cG)
    phis[x] = sp.simplify(2 * polar(vH, vG))

def pad(p, L): return np.pad(p, (0, L - len(p)))
def direct(m, nn, x):
    H = [(a, b) for a in range(m) for b in range(m, m + nn)]
    g = H.index((x, m))
    n2, e2, T = contract_edge(m + nn, H, g)
    a0, b0 = H[g]
    def img(t_):
        if t_ == b0: t_ = a0
        return T[t_]
    tu, tv, tw = img(0), img(1), img(2)
    v0 = five_types(m + nn, H, 0, 1, 2)
    v1 = five_types(n2, e2, tu, tv, tw)
    L = max([len(q) for q in v0 + v1])
    v0 = [pad(q, L) for q in v0]; v1 = [pad(q, L) for q in v1]
    return list(map(int, polar5(*v0, *v1)))

ok = True
for nn in [1, 2, 3]:
    for x in range(m):
        expr = phis[x].subs(n, nn)
        e = sp.cancel(expr)
        num, den = sp.fraction(e)
        q, r = sp.div(sp.expand(num), sp.expand(den), t)
        assert sp.simplify(r) == 0, ('not polynomial', nn, x)
        if sp.expand(q) == 0:
            coeffs = [0]
        else:
            coeffs = [int(sp.Poly(q, t).coeff_monomial(t**k)) for k in range(sp.Poly(q, t).degree() + 1)]
        d = direct(m, nn, x)
        # compare after trimming zeros
        while len(d) > len(coeffs): d.pop()
        while len(coeffs) > len(d): coeffs.pop()
        match = [int(a) for a in coeffs] == [int(b) for b in d]
        print('n=%d x=%d match=%s' % (nn, x, match), flush=True)
        ok = ok and match
print('ALL MATCH:', ok)
