import sympy as sp, itertools, json, os, sys
sys.path.insert(0, 'research/finiten')
import vc3_BL_full_sym as F

t = F.t
S_LIST = F.S_LIST
CS = F.CS


def main():
    cases = []
    for x in range(3):
        for S in S_LIST:
            if x not in S:
                continue
            for uw in (False, True):
                cases.append((x, S, uw))
    res = {}
    total_bad = 0
    total_ev = 0
    for (x, S, uw) in cases:
        key = 'x%d_S%s_uw%d' % (x, ''.join(map(str, S)), int(uw))
        Phi = sp.expand(F.phi_case(x, S, uw))
        if isinstance(Phi, int):
            Phi = sp.Integer(Phi)
        bad = 0
        ev = 0
        # exact complement of the symbolic range: uncontracted in {0,1}, contracted in {1,2}
        for bits in itertools.product([0, 1], repeat=7):
            for extra in ([1, 2] if True else []):
                vec = list(bits)
                vec[S_LIST.index(S)] = extra
                subs = {CS[T]: int(vec[i]) for i, T in enumerate(S_LIST)}
                P = sp.Poly(sp.cancel(sp.expand(Phi.subs(subs))), t)
                ev += 1
                if any(c < 0 for c in P.all_coeffs()):
                    bad += 1
                    if bad <= 3:
                        print('BAD', key, vec, flush=True)
        res[key] = {'tested': ev, 'bad': bad}
        total_bad += bad
        total_ev += ev
        print(key, 'tested', ev, 'bad', bad, flush=True)
    print('cases', len(cases), 'evaluations', total_ev, 'bad', total_bad, flush=True)
    os.makedirs('decycling_results', exist_ok=True)
    with open('decycling_results/vc3_BL_small_window.json', 'w') as f:
        json.dump({'total_tested': total_ev, 'total_bad': total_bad, 'detail': res}, f, indent=1)


if __name__ == '__main__':
    main()
