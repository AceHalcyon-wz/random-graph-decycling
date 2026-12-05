import sympy as sp, sys, itertools
sys.path.insert(0, 'research/finiten')
import vc3_BL_general_sym as V

t = V.t
a, b, c, d = V.a, V.b, V.c, V.d

profiles = []
for vals in itertools.product(range(0, 4), repeat=4):
    if sum(vals) == 0 or sum(vals) > 6:
        continue
    profiles.append(vals)
profiles += [(4, 0, 1, 1), (0, 4, 1, 1), (1, 1, 4, 1), (1, 1, 1, 4), (5, 1, 1, 1), (1, 1, 1, 5)]

cases = []
for x in range(3):
    for S in [(0, 1), (1, 2), (0, 2), (0, 1, 2)]:
        for uw in (False, True):
            cases.append((x, S, uw))

bad = []
stats = {'cases': 0, 'bad_phi': 0}
for (x, S, uw) in cases:
    try:
        Phi = V.check_case(x, S, uw, '')
    except Exception as exc:
        print('case error', x, S, uw, type(exc).__name__, exc, flush=True)
        continue
    stats['cases'] += 1
    typidx = {frozenset({0, 1}): 0, frozenset({1, 2}): 1, frozenset({0, 2}): 2, frozenset({0, 1, 2}): 3}[frozenset(S)]
    for prof in profiles:
        if prof[typidx] < 1:
            continue
        P = sp.cancel(sp.expand(Phi.subs({a: prof[0], b: prof[1], c: prof[2], d: prof[3]})))
        cs = sp.Poly(P, t).all_coeffs()[::-1]
        neg = [k for k, cc in enumerate(cs) if cc < 0]
        if neg:
            stats['bad_phi'] += 1
            bad.append((x, tuple(S), uw, prof, neg[:6], [int(cs[k]) for k in neg[:6]]))
            if len(bad) <= 6:
                print('NEG coeff: x=%d S=%s uw=%s prof=%s tdeg=%s vals=%s' %
                      (x, S, uw, prof, neg[:6], [int(cs[k]) for k in neg[:6]]), flush=True)
print('cases', stats['cases'], 'profiles', len(profiles), 'bad_phi', stats['bad_phi'], flush=True)
