"""R1951 no-go: naive lambda^{2a} lambda^{2b} scaling for two-class z-hub cones fails.
(T1,T2)=({u,v,w},{u}); t=2; ratio table shows non-integer values (lambda1 leftovers)."""
import sys
sys.path.insert(0, 'research/finiten')
import sympy as sp
from type_engine import delta_poly

t = sp.symbols('t')

def dp(n, edges):
    return sum(sp.Integer(int(c)) * t ** k for k, c in enumerate(delta_poly(n, edges, 0, 1, 2)[0]))

def build(a, b, T1, T2):
    edges = []; z = 3; n = 4
    for T in [T1] * a + [T2] * b:
        v = n; n += 1
        edges.append((3, v))
        for s in T: edges.append((s, v))
    return n, edges

if __name__ == '__main__':
    T1 = (0, 1, 2); T2 = (0,)
    tv = 2
    lam1 = (1 + (len(T1) + 1) * t).subs(t, tv)
    lam2 = (1 + (len(T2) + 1) * t).subs(t, tv)
    for a in range(3):
        row = []
        for b in range(3):
            if a == 0 and b == 0:
                row.append(0); continue
            n, edges = build(a, b, T1, T2)
            if len(edges) > 13:
                row.append(None); continue
            D = dp(n, edges).subs(t, tv)
            row.append(sp.nsimplify(D / (lam1 ** (2 * a) * lam2 ** (2 * b))))
        print('a=', a, row)
