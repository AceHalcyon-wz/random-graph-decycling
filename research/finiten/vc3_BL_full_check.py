import sys
sys.path.insert(0, 'research/finiten')
import sympy as sp
import vc3_BL_full_sym as F
import vc3_BL_general_sym as G

t = F.t
prof = (1, 1, 1, 1)  # a=uv, b=vw, c=uw, d=uvw
subs = {F.CS[(0, 1)]: prof[0], F.CS[(1, 2)]: prof[1], F.CS[(0, 2)]: prof[2],
        F.CS[(0, 1, 2)]: prof[3], F.CS[(0,)]: 0, F.CS[(1,)]: 0, F.CS[(2,)]: 0}

for x, S, uw in [(1, (0, 1, 2), False), (1, (0, 1, 2), True), (0, (0, 1, 2), False), (2, (0, 1, 2), False)]:
    A = sp.cancel(F.phi_case(x, S, uw).subs(subs))
    B = sp.cancel(2 * G.check_case(x, S, uw, '').subs({G.a: prof[0], G.b: prof[1], G.c: prof[2], G.d: prof[3]}))
    A = sp.expand(A); B = sp.expand(B)
    diff = sp.simplify(sp.cancel(A - B))
    print('x=%d S=%s uw=%s identical=%s' % (x, S, uw, diff == 0), flush=True)
    if diff != 0:
        print('   A-B =', diff, flush=True)
