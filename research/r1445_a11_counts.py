# -*- coding: utf-8 -*-
"""
R1445 -- A11 as a three-count inequality (candidate clean target).

W table (non-ux): W = -(p_f-p_g)(q_f-q_g) + r_f + r_g, values in
{gab,ga,gb,ab,sep}^2:
      gab  ga  gb  ab  sep
 gab   0   0   0   0  -1
 ga    0   0  +1  +1   0
 gb    0  +1   0  +1   0
 ab    0  +1  +1  +2  +1
 sep  -1   0   0  +1   0
Hence, for non-ux cells:
    V = +1[ (f,G) in {(ga,gb),(gb,ga)} ]                (N2-type)
        + 1[f=ab] + 1[G=ab]                              (R-type)
        - 1[ {f,G} == {sep,gab} ]                        (N1-type)
and V = 0 for ux cells.  Therefore
    A11 = N2 + Rab - N1     (exact identity),
where the counts run over c11-cells only, ux cells excluded.

Target: prove  N1 <= N2 + Rab  per context  (equiv A11 >= 0).

This script:
  (i)  verifies the identity A11 == N2 + Rab - N1 (all cells, all ctx);
  (ii) counts sign violations of (N2 + Rab - N1)  [== A11_neg, known 0];
  (iii) probes a surgical injection: for each N1-cell find a G-side edge e*
       whose removal breaks gab (g,a,b not all connected) and whose move
       to the f-side keeps both sides forests; report the type pair of the
       image (which bucket of N2/R it lands in) and the failure counts.

Usage: python research/r1445_a11_counts.py [n] [maxH]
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
    m = load("r1371", "research/r1371_case1_kernel.py")
    m10 = load("r1410", "research/r1410_verify_reduction.py")
    g, a, b, y1, y2 = n - 1, 0, 1, 2, 3
    npairs = list(itertools.combinations(range(n - 1), 2))
    star = [(g, y1), (g, y2)]
    stat = Counter()
    imgbuckets = Counter()
    for maskH in range(1 << len(npairs)):
        if bin(maskH).count("1") > maxH:
            continue
        H = [npairs[i] for i in range(len(npairs)) if maskH >> i & 1]
        Nedges = set(H) | set(star)
        cands = [p for p in itertools.combinations(range(n), 2)
                 if p not in Nedges]
        for e in cands:
            entries, edges, mk = m.build_case1(n, H, g, a, b, y1, y2, e)
            k = len(H)
            for jj in range(k):
                A = {}
                for (nuH, mf, mg, V) in entries:
                    aj = (mf >> jj) & 1
                    bj = (mg >> jj) & 1
                    mu = tuple(nuH[i] for i in range(k) if i != jj)
                    A.setdefault(mu, {}).setdefault((aj, bj), []).append(
                        (mf, mg, V))
                for mu, cls in A.items():
                    m11d = {(p, q): v for (p, q, v) in cls.get((1, 1), [])}
                    if not m11d:
                        continue
                    # exact W-table grid counts over c11 cells (non-ux):
                    # V = -A + B + R, where
                    #   A = #{(gab,sep),(sep,gab),(gab,ab),(ab,gab)}  (product -1)
                    #   B = #{(ga,gb),(gb,ga)}                        (product +1)
                    #   R = #{tf=ab} + #{tg=ab}                       (r-weight)
                    A_ = B = R = A11 = 0
                    n1cells = []
                    for (mf, mg), v in m11d.items():
                        tf = m10.type_f(edges, mf, n, e[0], e[1], g, a, b)
                        tg = m10.type_g(edges, mg, n, g, a, b)
                        if tf == "ux":
                            continue
                        A11 += v
                        if (tf, tg) in (("gab", "sep"), ("sep", "gab"),
                                        ("gab", "ab"), ("ab", "gab")):
                            A_ += 1
                        if (tf, tg) in (("ga", "gb"), ("gb", "ga")):
                            B += 1
                        R += (tf == "ab") + (tg == "ab")
                        if frozenset((tf, tg)) == frozenset(("sep", "gab")):
                            n1cells.append((mf, mg, tf, tg))
                    stat["ctx"] += 1
                    if A11 != B + R - A_:
                        stat["identity_fail"] += 1
                    if A11 < 0:
                        stat["A11_neg"] += 1
                    if A_ > B + R:
                        stat["A_gt_count"] += 1
                    # injection probe for N1 cells
                    for (mf, mg, tf, tg) in n1cells:
                        # find a G-side edge e2 breaking gab and movable
                        found = None
                        for i2, (xx, yy) in enumerate(edges):
                            if not (mg >> i2) & 1:
                                continue
                            if i2 in (jj,) or i2 >= len(edges) - 2:
                                # skip j itself and the two star edges
                                continue
                            # e2 must break gab on G side
                            mg2 = mg & ~(1 << i2)
                            tg2 = m10.type_g(edges, mg2, n, g, a, b)
                            if tg2 == "gab":
                                continue
                            # movable to f side: mf + e2 forest?
                            mf2 = mf | (1 << i2)
                            # forest check on the remaining side only needs
                            # mg2 forest (auto) and mf2 forest
                            ok = True
                            par = list(range(n))

                            def find(z):
                                while par[z] != z:
                                    par[z] = par[par[z]]
                                    z = par[z]
                                return z
                            for i3, (u3, v3) in enumerate(edges):
                                if (mf2 >> i3) & 1:
                                    r1, r2 = find(u3), find(v3)
                                    if r1 == r2:
                                        ok = False
                                        break
                                    par[r1] = r2
                            if not ok:
                                continue
                            tf2 = m10.type_f(edges, mf2, n, e[0], e[1],
                                            g, a, b)
                            found = (tf2, tg2)
                            break
                        if found is None:
                            stat["n1_no_move"] += 1
                        else:
                            tf2, tg2 = found
                            if tf2 == "ux":
                                imgbuckets["ux"] += 1
                            elif frozenset((tf2, tg2)) == \
                                    frozenset(("sep", "gab")):
                                imgbuckets["N1"] += 1
                            elif (tf2, tg2) in (("ga", "gb"), ("gb", "ga")):
                                imgbuckets["N2"] += 1
                            elif tf2 == "ab" or tg2 == "ab":
                                imgbuckets["R"] += 1
                            else:
                                imgbuckets["other(%s,%s)" % (tf2, tg2)] += 1
    print("== R1445 A11 counts (n=%d, maxH=%d) ==" % (n, maxH))
    for kk in sorted(stat):
        print("   ", kk, stat[kk])
    print("   image buckets of naive e* move:")
    for kk, c in imgbuckets.most_common(20):
        print("     %-14s %d" % (kk, c))


if __name__ == "__main__":
    nn = int(sys.argv[1]) if len(sys.argv) > 1 else 6
    mh = int(sys.argv[2]) if len(sys.argv) > 2 else 3
    main(nn, mh)
