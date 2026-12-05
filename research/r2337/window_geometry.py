# -*- coding: utf-8 -*-
"""R2338: exact geometry of the (U) window function A(kappa).
(i) sympy: A' and A'' (corrects the sign in R2335-A(iii));
(ii) Lambert-W closed form of the unique maximizer of A;
(iii) exact window root delta* (mpmath) and the certified bracket
     A(kq)/(beta*+A'(kq)) * (1 - M*delta0/(2B)) < delta* <= delta0.
Locked constants as in the authoritative document (section 1.1 / 2.3)."""
import json
import os

import mpmath as mp
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
mp.mp.dps = 60

kap, cc = sp.symbols('kappa c', positive=True)
A = kap*sp.log(cc) - (1-kap)*sp.log(1-kap) - cc*kap**2/2 + 1/(2*cc)
Ap = sp.simplify(sp.diff(A, kap))
App = sp.simplify(sp.diff(Ap, kap))
Ap_target = 1 + sp.log(cc*(1-kap)) - cc*kap
App_target = -1/(1-kap) - cc
App_doc = 1/(1-kap) - cc
check = {
    'A_minus_target': str(sp.simplify(A - (kap*sp.log(cc) - (1-kap)*sp.log(1-kap)
                                          - cc*kap**2/2 + 1/(2*cc)))),
    'Ap_minus_target': str(sp.simplify(Ap - Ap_target)),
    'App_minus_target': str(sp.simplify(App - App_target)),
    'App_minus_doc': str(sp.simplify(App - App_doc)),
    'App_at_1': str(sp.simplify(App.subs(kap, sp.Rational(1, 2)))),
}

LOCK = {
    3:  ('0.13480', '44'),
    4:  ('0.21289', '23.14'),
    6:  ('0.33452', '15.97'),
    8:  ('0.41882', '16.53'),
    10: ('0.48370', '12.97'),
}


def A_mp(k, c):
    return (k*mp.log(c) - (1-k)*mp.log(1-k) - c*k*k/2 + 1/(2*c))


def Ap_mp(k, c):
    return 1 + mp.log(c*(1-k)) - c*k


def App_mp(k, c):
    return -1/(1-k) - c


def main():
    rep = {'sympy': sp.__version__, 'mp_dps': mp.mp.dps, 'checks': check}
    # Lambert-W maximizer check (symbolic residual under W relation is
    # verified numerically for each c)
    rows = {}
    for c, (th_s, b_s) in LOCK.items():
        th = mp.mpf(th_s)
        kq = 1 - th
        b = mp.mpf(b_s)
        Aq = A_mp(kq, c)
        Apq = Ap_mp(kq, c)
        B = b + Apq
        M = -App_mp(kq, c)          # sup |A''| on the window (increasing)
        d0 = Aq / B
        # certified interval: g(d) <= d*B - Aq + M d^2/2, so g<0 at
        # d1 = d0*(1 - M*d0/(2B)) (up to the (1-eta)^2 factor)
        eta = M*d0/(2*B)
        d1 = d0*(1 - eta)
        # exact root of g(k)=beta*(kq-k)-A(k)
        kstar = mp.findroot(lambda k: b*(kq-k) - A_mp(k, c),
                            (kq - 2*d0, kq - d0/4))
        dstar = kq - kstar
        # unique maximizer of A: kappa* = 1 - W(e^{c-1})/c
        W = mp.lambertw(mp.e**(c-1))
        kmax = 1 - W/c
        Amax = A_mp(kmax, c)
        rows[str(c)] = {
            'theta_RS': th_s, 'beta_star': b_s, 'kappa_q': mp.nstr(kq, 12),
            'A_kq': mp.nstr(Aq, 18), 'Ap_kq': mp.nstr(Apq, 18),
            'B': mp.nstr(B, 18), 'M': mp.nstr(M, 18),
            'delta_linear': mp.nstr(d0, 18),
            'delta_lower_certified': mp.nstr(d1, 18),
            'delta_exact': mp.nstr(dstar, 18),
            'bracket_ok': bool(d1 < dstar <= d0),
            'kappa_max': mp.nstr(kmax, 18),
            'Ap_at_kappa_max': mp.nstr(Ap_mp(kmax, c), 6),
            'A_max': mp.nstr(Amax, 18),
            'second_order_doc_sign': mp.nstr(d0 + (d0**2)*App_mp(kq, c)/(2*B), 18),
            'delta_old_6_4': ('0.0064' if c == 3 else ('0.0147' if c == 4 else None)),
        }
        print(c, rows[str(c)], flush=True)
    rep['rows'] = rows
    with open(os.path.join(HERE, 'window_geometry.json'), 'w',
              encoding='utf-8') as f:
        json.dump(rep, f, ensure_ascii=False, indent=1)
    print(json.dumps(check, ensure_ascii=False), flush=True)


if __name__ == '__main__':
    main()
