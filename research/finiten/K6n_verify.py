import sympy as sp
import numpy as np, sys
sys.path.insert(0, 'research/finiten')
from type_engine import five_types

# recompute symbolic Delta for K_{m,n}
src = open('research/finiten/Kmn_delta.py').read()
head = src.split("print('Delta(K%d,n) =' % m")[0]
sys.argv = ['x', '6']
exec(head)
print('recomputed; N^m zero ok')

t3 = sp.simplify(Delta.subs(n, 3))
# clear denominators
num, den = sp.fraction(sp.cancel(t3))
q, r = sp.div(sp.expand(num), sp.expand(den), t)
print('n=3 polynomial? residual=', sp.simplify(r))
P = sp.expand(q)
coeffs = [int(sp.Poly(P, t).coeff_monomial(t**k)) for k in range(sp.Poly(P, t).degree() + 1)]
print('symbolic at n=3:', coeffs)

# direct engine
nn = 3
H = [(a, b) for a in range(6) for b in range(6, 6 + nn)]
types = five_types(6 + nn, H, 0, 1, 2)
L = max(len(x) for x in types)
A, B, Bp, E, D = [np.pad(x, (0, L - len(x))) for x in types]
d = np.convolve(B + E, Bp + E) - np.convolve(A, D - E)
direct = list(map(int, d))
print('direct  at n=3:', direct)
print('match:', coeffs == direct)
