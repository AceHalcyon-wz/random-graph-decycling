"""Sanity check of R1186-A(ii): sign(gamma-alpha) == sign(mu_{H/f}(u<->v) - mu_H(u<->v))."""
import itertools
from fractions import Fraction
from na_probe import try_forest, unlabeled_graphs
from na_poly import is_2conn


def mu_conn(n, E, uv, t):
    m = len(E); num = 0; den = 0
    for mask in range(1 << m):
        es = [E[i] for i in range(m) if (mask >> i) & 1]
        part = try_forest(n, es)
        if part is None:
            continue
        w = t ** len(es)
        den += w
        if part[uv[0]] == part[uv[1]]:
            num += w
    return Fraction(num, 1) / Fraction(den, 1) if den else None


def contract(n, E, a, b):
    """Identify a,b -> vertex a (drop b); keep parallel edges by not deduping."""
    mp = {}
    nxt = 0
    for v in range(n):
        if v == b:
            mp[v] = mp[a]
        else:
            mp[v] = nxt; nxt += 1
    out = []
    for (i, j) in E:
        x, y = mp[i], mp[j]
        if x != y:
            out.append(tuple(sorted((x, y))))
    return nxt, out


def main():
    bad = 0; tot = 0
    for n in (4, 5):
        for E in (unlabeled_graphs(n) or []):
            if len(E) < n or not is_2conn(n, E):
                continue
            Eset = set(E)
            pairs = [(i, j) for i in range(n) for j in range(i + 1, n)]
            for (a, b) in [x for x in pairs if x not in Eset]:
                n2, Ec = contract(n, E, a, b)
                for uv in pairs:
                    for t in (Fraction(1, 4), Fraction(4, 5)):
                        # addition side
                        p_add = mu_conn(n, sorted(E) + [(a, b)], uv, t) - mu_conn(n, sorted(E), uv, t)
                        # contraction side: uv maps through the same identification
                        mp = {}
                        nxt = 0
                        for v in range(n):
                            if v == b:
                                mp[v] = mp[a]
                            else:
                                mp[v] = nxt; nxt += 1
                        uv2 = (mp[uv[0]], mp[uv[1]])
                        p_con = mu_conn(n2, Ec, uv2, t) - mu_conn(n, sorted(E), uv, t)
                        tot += 1
                        if (p_add > 0) != (p_con > 0) or (p_add < 0) != (p_con < 0):
                            bad += 1
                            if bad <= 5:
                                print('MISMATCH', n, sorted(E), (a, b), uv, t, float(p_add), float(p_con))
    print('checked', tot, 'sign mismatches', bad)


if __name__ == '__main__':
    main()
