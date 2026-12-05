import sympy as sp, itertools, json, os, sys, random
sys.path.insert(0, 'research/finiten')
import vc3_BL_full_sym as F

t = F.t
S_LIST = F.S_LIST
CS = F.CS


def ok_phi(x, S, uw, vec):
    subs = {CS[T]: int(vec[i]) for i, T in enumerate(S_LIST)}
    if subs[CS[S]] < 1:
        return None
    Phi = F.phi_case(x, S, uw).subs(subs)
    P = sp.Poly(sp.cancel(sp.expand(Phi)), t)
    return all(c >= 0 for c in P.all_coeffs())


def main():
    cases = []
    for x in range(3):
        for S in S_LIST:
            if x not in S:
                continue
            for uw in (False, True):
                cases.append((x, S, uw))
    # grid: all vectors with each count in 0..2 and total <= 5
    grid = [v for v in itertools.product(range(3), repeat=7) if sum(v) <= 5]
    grid += [v for v in itertools.product(range(2), repeat=7)]
    rng = random.Random(20261030)
    rnd = [tuple(rng.randint(0, 6) for _ in range(7)) for _ in range(300)]
    allv = grid + rnd
    res = {}
    total_bad = 0
    total_ev = 0
    for (x, S, uw) in cases:
        key = 'x%d_S%s_uw%d' % (x, ''.join(map(str, S)), int(uw))
        Phi = sp.expand(F.phi_case(x, S, uw))
        bad = 0
        ev = 0
        for vec in allv:
            subs = {CS[T]: int(vec[i]) for i, T in enumerate(S_LIST)}
            if subs[CS[S]] < 1:
                continue
            P = sp.Poly(sp.cancel(sp.expand(Phi.subs(subs))), t)
            ev += 1
            if any(c < 0 for c in P.all_coeffs()):
                bad += 1
                if bad <= 2:
                    print('BAD', key, vec, flush=True)
        res[key] = {'tested': ev, 'bad': bad}
        total_bad += bad
        total_ev += ev
        print(key, 'tested', ev, 'bad', bad, flush=True)
    print('cases', len(cases), 'evaluations', total_ev, 'bad', total_bad, flush=True)
    os.makedirs('decycling_results', exist_ok=True)
    with open('decycling_results/vc3_BL_grid7.json', 'w') as f:
        json.dump({'total_tested': total_ev, 'total_bad': total_bad, 'detail': res}, f, indent=1)


if __name__ == '__main__':
    main()
