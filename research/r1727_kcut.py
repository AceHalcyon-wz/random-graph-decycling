# -*- coding: utf-8 -*-
"""R1727: k-vertex-cut determinant expansion of the disjoint-pair Kahn difference.

Cut S = {0,1,..,k-1};  N = H + M, V(H) cap V(M) = S, E(H) cap E(M) = empty.
For a forest F write pi(F) for the partition of S given by F-connectivity, and
    u_pi   = sum_{F forest of M, pi(F)=pi} t^{|F|}
    u_pi^f = sum_{F forest of M, pi(F)=pi, f in F} t^{|F|-1}
    A_pi   = sum_{F forest of H, F joins no two vertices of a pi-block} t^{|F|}
    A_pi^e = sum_{F forest of H, same condition, e in F} t^{|F|-1}
Then Z(N) = sum_pi u_pi A_pi and, with D = d_e, d_f the formal derivatives,
    Delta_ef(N) = (sum w_pi A_pi)(sum u_sigma a_sigma) - (sum u_pi A_pi)(sum w_sigma a_sigma)
                = sum_{pi<sigma} (A_pi a_sigma - A_sigma a_pi)(w_pi u_sigma - u_pi w_sigma),
    w_pi := u_pi^f,  a_pi := A_pi^e .
k=2 (patterns d,c) leaves ONE pair and collapses to the product of R1725-B.

Verified exactly here for k=3 (5 patterns, 10 pairs).
"""
import json, os, random, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from r1725a_twocut import RDSU, pmul, psub, padd
from r1725_final import zS_poly, ptrim

OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                   'decycling_results', 'cavity')
PATS3 = [(0, 0, 0), (0, 0, 1), (0, 1, 0), (0, 1, 1), (0, 1, 2)]


def canon(d, k=3):
    lab = {}
    out = []
    for v in range(k):
        r = d.find(v)
        if r not in lab:
            lab[r] = len(lab)
        out.append(lab[r])
    return tuple(out)


def enum_forests_buckets(n, edges, mark):
    """Return {pattern: (poly_all, poly_with_mark)} over forests; mark = edge index."""
    m = len(edges)
    out = {}
    for mask in range(1 << m):
        d = RDSU(n)
        ok = True
        for i in range(m):
            if mask >> i & 1 and not d.union(*edges[i]):
                ok = False
                break
        if not ok:
            continue
        k = bin(mask).count('1')
        pt = canon(d)
        a, b = out.setdefault(pt, ([0] * (m + 1), [0] * (m + 1)))
        a[k] += 1
        if mask >> mark & 1:
            b[k - 1] += 1
    for pt in out:
        for arr in out[pt]:
            while len(arr) > 1 and arr[-1] == 0:
                arr.pop()
    return out


def nopi_buckets(n, edges, mark, pats=PATS3):
    m = len(edges)
    out = {p: ([0] * (m + 1), [0] * (m + 1)) for p in pats}
    for mask in range(1 << m):
        d = RDSU(n)
        ok = True
        for i in range(m):
            if mask >> i & 1 and not d.union(*edges[i]):
                ok = False
                break
        if not ok:
            continue
        k = bin(mask).count('1')
        for p in pats:
            bad = False
            for a in range(3):
                for b in range(a + 1, 3):
                    if p[a] == p[b] and d.find(a) == d.find(b):
                        bad = True
                        break
                if bad:
                    break
            if bad:
                continue
            out[p][0][k] += 1
            if mask >> mark & 1:
                out[p][1][k - 1] += 1
    res = {}
    for p in pats:
        aa, bb = out[p]
        while len(aa) > 1 and aa[-1] == 0:
            aa.pop()
        while len(bb) > 1 and bb[-1] == 0:
            bb.pop()
        res[p] = (aa, bb)
    return res


def main():
    rng = random.Random(31)
    bad = tot = negcoef = zbad = 0
    for _ in range(25):
        nH, nM = rng.randint(5, 6), rng.randint(4, 5)
        EH = [(i, i + 1) for i in range(nH - 1)]
        while len(EH) < rng.randint(nH, min(nH + 1, 8)):
            u, v = rng.randrange(nH), rng.randrange(nH)
            if u != v:
                EH.append((min(u, v), max(u, v)))
        EM = [(i, i + 1) for i in range(nM - 1)]
        while len(EM) < rng.randint(nM, min(nM + 1, 7)):
            u, v = rng.randrange(nM), rng.randrange(nM)
            if u != v:
                EM.append((min(u, v), max(u, v)))
        remap = {0: 0, 1: 1, 2: 2}
        for v in range(3, nM):
            remap[v] = nH + v - 3
        nN = nH + max(0, nM - 3)
        EN = list(EH) + [(remap[u], remap[v]) for u, v in EM]
        if len(EN) > 12:
            continue
        e = rng.randrange(len(EH))
        fl = rng.randrange(len(EM))
        f = len(EH) + fl
        D = psub(pmul(zS_poly(nN, EN, (f,), (e,)), zS_poly(nN, EN, (e,), (f,))),
                 pmul(zS_poly(nN, EN, (e, f)), zS_poly(nN, EN, (), (e, f))))
        U = enum_forests_buckets(nM, EM, fl)
        A = nopi_buckets(nH, EH, e)
        # Z(N) = sum_pi u_pi A_pi   (check)
        Zsum = [0]
        for p in PATS3:
            up = U.get(p, ([0], [0]))[0]
            Zsum = padd(Zsum, pmul(up, A[p][0]))
        tot += 1
        if ptrim(Zsum) != ptrim(zS_poly(nN, EN)):
            zbad += 1
            print('Z DECOMP FAIL nH=%d nM=%d\n sum=%s\n Z=%s'
                  % (nH, nM, ptrim(Zsum), ptrim(zS_poly(nN, EN))))
        rhs = [0]
        for i in range(len(PATS3)):
            for j in range(i + 1, len(PATS3)):
                p, q = PATS3[i], PATS3[j]
                up, wq = U.get(p, ([0], [0]))[0], U.get(q, ([0], [0]))[1]
                uq, wp = U.get(q, ([0], [0]))[0], U.get(p, ([0], [0]))[1]
                Ap, aq = A[p][0], A[q][1]
                Aq, ap = A[q][0], A[p][1]
                X = psub(pmul(Ap, aq), pmul(Aq, ap))
                Y = psub(pmul(wp, uq), pmul(up, wq))
                rhs = padd(rhs, pmul(X, Y))
        if ptrim(D) != ptrim(rhs):
            bad += 1
            print('R1727 FAIL nH=%d nM=%d e=%d f=%d\n D=%s\n RHS=%s'
                  % (nH, nM, e, f, ptrim(D), ptrim(rhs)))
        if any(c < 0 for c in D):
            negcoef += 1
            print('  negative coefficient', nH, nM, e, f, ptrim(D))
    print('R1727: Z-decomposition failures %d, determinant-expansion failures %d / %d,'
          ' Delta with a negative coefficient %d' % (zbad, bad, tot, negcoef))
    os.makedirs(OUT, exist_ok=True)
    json.dump(dict(zbad=zbad, bad=bad, tot=tot, negcoef=negcoef),
              open(os.path.join(OUT, 'r1727_kcut.json'), 'w'))


if __name__ == '__main__':
    main()
