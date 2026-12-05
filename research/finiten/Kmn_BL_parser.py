import sympy as sp, re, json, sys, os

t, n, s = sp.symbols('t n s')


def parse_log(path, m):
    out = {}
    txt = open(path, 'r', encoding='utf-8', errors='replace').read()
    for line in txt.splitlines():
        mm = re.match(r'x = (\d+) Phi = (.*)', line.strip())
        if not mm:
            continue
        x = int(mm.group(1))
        expr = sp.sympify(mm.group(2).replace('^', '**'))
        out[x] = sp.expand(expr)
    return out


def main():
    res = {}
    for m, path in [(5, 'logs/K5n_BL.log'), (6, 'logs/K6n_BL.log')]:
        base = 1 + m * t
        e = 2 * n - 2 * m + 3
        phis = parse_log(path, m)
        res[m] = {}
        for x, Phi in sorted(phis.items()):
            info = {'div': [], 'nonneg': [], 'exact': []}
            for n0 in range(1, 21):
                Pn = sp.Poly(sp.cancel(sp.expand(Phi.subs(n, n0))), t)
                e0 = 2 * n0 - 2 * m + 3
                if e0 >= 1:
                    q, r = sp.div(Pn, sp.Poly(base**e0, t))
                    info['div'].append((n0, bool(r.is_zero)))
                    if r.is_zero:
                        info['nonneg'].append((n0, all(cc >= 0 for cc in q.all_coeffs())))
                    else:
                        info['nonneg'].append((n0, False))
                    _, r2 = sp.div(q, sp.Poly(base, t))
                    info['exact'].append((n0, bool(not r2.is_zero)))
                else:
                    info['nonneg'].append((n0, all(cc >= 0 for cc in Pn.all_coeffs())))
            # all-n positivity of Q for n >= m-1 via interpolation in n
            ns = list(range(m - 1, m + 11))
            qs = []
            for n0 in ns:
                Pn = sp.Poly(sp.cancel(sp.expand(Phi.subs(n, n0))), t)
                e0 = 2 * n0 - 2 * m + 3
                q, r = sp.div(Pn, sp.Poly(base**e0, t))
                qs.append(q)
            D = max(p.degree() for p in qs)
            ok_interp = True
            detail = []
            for k in range(D + 1):
                pts = []
                for i, n0 in enumerate(ns):
                    cs = qs[i].all_coeffs()[::-1]
                    pts.append((n0, cs[k] if k < len(cs) else 0))
                poly = sp.interpolate(pts, n)
                deg = sp.degree(poly, n) if poly != 0 else -1
                if deg >= len(ns):
                    ok_interp = False
                sh = sp.Poly(sp.expand(poly.subs(n, 1 + s)), s)
                if any(cf < 0 for cf in sh.all_coeffs()):
                    ok_interp = False
                    detail.append((k, str(poly)))
            info['interp_alln_nonneg'] = ok_interp
            info['interp_bad'] = detail[:3]
            info['deg'] = D
            res[m][x] = info
            print('m=%d x=%d: div=%s nonneg=%s exact=%s alln(Q via interp on n=%d..%d)=%s degQ=%d'
                  % (m, x, all(v for _, v in info['div']), all(v for _, v in info['nonneg']),
                     all(v for _, v in info['exact']), ns[0], ns[-1], ok_interp, D), flush=True)
    os.makedirs('decycling_results', exist_ok=True)
    with open('decycling_results/bl_twin_family.json', 'w') as f:
        json.dump({str(k): {str(x): {kk: vv for kk, vv in v.items() if kk != 'interp_bad'}
                            for x, v in d.items()} for k, d in res.items()}, f, default=str, indent=1)


if __name__ == '__main__':
    main()
