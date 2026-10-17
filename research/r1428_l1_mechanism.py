# -*- coding: utf-8 -*-
"""
R1428 -- machine verification of the (L1) PROOF mechanism (paper form).

Claim proved on paper (R1428): for a forest support S with X1 = S+s1,
X2 = S+s2 both forests, if P3 = (phi(X1), gamma(X2)) = ('gab','sep') then

  (M1)  in S: g, a, b pairwise disconnected;
  (M2)  gamma(X1) in {'ga','gb'};
  (M3a) if g notin e:  [u in comp_S(a) AND v in comp_S(b) AND gamma(X1)='ga'
                        AND P4 = ('ab','ga')]
                   XOR [u in comp_S(b) AND v in comp_S(a) AND gamma(X1)='gb'
                        AND P4 = ('ab','gb')];
  (M3b) if g in e (e = (g,w)): [(w in comp_S(a) AND b in comp_S(y1))
                        iff (gamma(X1)='gb' AND phi(X2)='ga'
                             AND P4 = ('ga','gb'))]
                   XOR [(w in comp_S(b) AND a in comp_S(y1))
                        iff (gamma(X1)='ga' AND phi(X2)='gb'
                             AND P4 = ('gb','ga'))].

This verifies the mechanism (not only the type-level (L1) fingerprint).

Usage: python research/r1428_l1_mechanism.py [n] [maxH]
"""
import sys
import itertools
from collections import Counter

sys.path.insert(0, ".")
sys.path.insert(0, "..")
import importlib.util


def load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def main(n=6, maxH=3):
    m10 = load("r1410", "research/r1410_verify_reduction.py")
    g, a, b, y1, y2 = n - 1, 0, 1, 2, 3
    npairs = list(itertools.combinations(range(n - 1), 2))
    star = [(g, y1), (g, y2)]
    stat = Counter()

    def comps_S(edges, mask):
        par = list(range(n))

        def find(x):
            while par[x] != x:
                par[x] = par[par[x]]
                x = par[x]
            return x
        for i, (uu, vv) in enumerate(edges):
            if mask >> i & 1:
                r1, r2 = find(uu), find(vv)
                if r1 != r2:
                    par[r1] = r2
        return [find(x) for x in range(n)]

    for maskH in range(1 << len(npairs)):
        if bin(maskH).count("1") > maxH:
            continue
        H = [npairs[i] for i in range(len(npairs)) if maskH >> i & 1]
        Nedges = set(H) | set(star)
        cands = [p for p in itertools.combinations(range(n), 2)
                 if p not in Nedges]
        for e in cands:
            u, v = e
            k = len(H)
            for nu2 in itertools.product([0, 2], repeat=k):
                S = [H[i] for i in range(k) if nu2[i] == 2]
                L = len(S)
                ES = list(S)
                fS = set(m10.forest_masks(n, ES))
                if (1 << L) - 1 not in fS:
                    continue                      # S must be a forest
                Esup = S + star
                fs = set(m10.forest_masks(n, Esup))
                X1 = ((1 << L) - 1) | (0b01 << L)   # S + s1
                X2 = ((1 << L) - 1) | (0b10 << L)   # S + s2
                if X1 not in fs or X2 not in fs:
                    continue
                ft1 = m10.type_f(Esup, X1, n, u, v, g, a, b)
                gt2 = m10.type_g(Esup, X2, n, g, a, b)
                if (ft1, gt2) != ("gab", "sep"):
                    continue
                stat["L1_instances"] += 1
                # (M1)
                cs = comps_S(ES, (1 << L) - 1)
                # careful: comps_S uses full n DSU over ES edges with mask
                # (mask over ES) -> components of S
                pairwise_sep = (cs[g] != cs[a]) and (cs[g] != cs[b]) \
                    and (cs[a] != cs[b])
                if pairwise_sep:
                    stat["M1_ok"] += 1
                else:
                    stat["M1_FAIL"] += 1
                    print("M1 FAIL", n, H, e, S, cs)
                # (M2)
                gt1 = m10.type_g(Esup, X1, n, g, a, b)
                if gt1 in ("ga", "gb"):
                    stat["M2_ok"] += 1
                else:
                    stat["M2_FAIL"] += 1
                    print("M2 FAIL", n, H, e, S, gt1)
                # P4
                ft2 = m10.type_f(Esup, X2, n, u, v, g, a, b)
                P4 = (ft2, gt1)
                if g in e:
                    # (M3b): e = (g,w); w is the non-g endpoint
                    w = v if u == g else u
                    ca, cb, cy1 = cs[a], cs[b], cs[y1]
                    cond1 = (cs[w] == ca) and (cb == cy1) and pairwise_sep
                    cond2 = (cs[w] == cb) and (ca == cy1) and pairwise_sep
                    if cond1:
                        stat["M3b_c1"] += 1
                        if gt1 == "gb" and ft2 == "ga" and \
                                P4 == ("ga", "gb"):
                            stat["M3b_c1_ok"] += 1
                        else:
                            stat["M3b_c1_FAIL"] += 1
                            print("M3b1 FAIL", n, H, e, S, P4, gt1, ft2,
                                  cs[w], ca, cb, cy1)
                    elif cond2:
                        stat["M3b_c2"] += 1
                        if gt1 == "ga" and ft2 == "gb" and \
                                P4 == ("gb", "ga"):
                            stat["M3b_c2_ok"] += 1
                        else:
                            stat["M3b_c2_FAIL"] += 1
                            print("M3b2 FAIL", n, H, e, S, P4, gt1, ft2)
                    else:
                        stat["M3b_neither"] += 1
                        print("M3b NEITHER", n, H, e, S, cs[w], ca, cb, cy1)
                else:
                    # (M3a corrected): {comp(u),comp(v)} = {comp(a),comp(b)};
                    # gamma(X1)=ga iff y1 in comp(a); P4=(ab,ga) in that case
                    ca, cb, cy1 = cs[a], cs[b], cs[y1]
                    setok = ({cs[u], cs[v]} == {ca, cb})
                    if setok:
                        stat["M3a_set_ok"] += 1
                    else:
                        stat["M3a_set_FAIL"] += 1
                        print("M3a SET FAIL", n, H, e, S, cs[u], cs[v],
                              ca, cb)
                    if cy1 == ca:
                        stat["M3a_K1a"] += 1
                        if gt1 == "ga" and P4 == ("ab", "ga"):
                            stat["M3a_K1a_ok"] += 1
                        else:
                            stat["M3a_K1a_FAIL"] += 1
                            print("M3a K1a FAIL", n, H, e, S, P4, gt1)
                    elif cy1 == cb:
                        stat["M3a_K1b"] += 1
                        if gt1 == "gb" and P4 == ("ab", "gb"):
                            stat["M3a_K1b_ok"] += 1
                        else:
                            stat["M3a_K1b_FAIL"] += 1
                            print("M3a K1b FAIL", n, H, e, S, P4, gt1)
                    else:
                        stat["M3a_K1neither"] += 1
                        print("M3a K1 NEITHER", n, H, e, S, cy1, ca, cb)
    print("== R1428 (L1) mechanism (n=%d, maxH=%d) ==" % (n, maxH))
    for kk in sorted(stat):
        print("   ", kk, stat[kk])


if __name__ == "__main__":
    nn = int(sys.argv[1]) if len(sys.argv) > 1 else 6
    mh = int(sys.argv[2]) if len(sys.argv) > 2 else 3
    main(nn, mh)
