# -*- coding: utf-8 -*-
"""R2334-C: bilinear (two-graph) test.

polar(v_A, v_B) for two BASE-CLASS graphs A,B with the same terminal labels and
DISJOINT edge-variable sets.  Q(v)=ab+ac+bc+c^2+cn-ne, so
2*B(v,w) = a_v b_w+a_w b_v+a_v c_w+a_w c_v+b_v c_w+b_w c_v
          +2 c_v c_w + c_v n_w+c_w n_v - n_v e_w-n_w e_v.
"""
import sys, itertools, random, json
import numpy as np
sys.path.insert(0, r'D:\Users\15272\Desktop\AI4MATH\research\r2333')


def vvec(edges, nv, u, v, w, m, offset=0):
    """5-tuple of dicts code->coeff; code is base-3 over m variables with global index offset."""
    out = [dict() for _ in range(5)]
    PW = [3 ** (offset + i) for i in range(m)]
    for mask in range(1 << m):
        par = list(range(nv))
        ok = True
        mm, i = mask, 0
        while mm:
            if mm & 1:
                a, b = edges[i]
                ra, rb = a, b
                while par[ra] != ra:
                    par[ra] = par[par[ra]]
                    ra = par[ra]
                while par[rb] != rb:
                    par[rb] = par[par[rb]]
                    rb = par[rb]
                if ra == rb:
                    ok = False
                    break
                par[ra] = rb
            mm >>= 1
            i += 1
        if not ok:
            continue
        code = 0
        for i in range(m):
            if mask >> i & 1:
                code += PW[i]
        r = []
        for x in range(nv):
            y = x
            while par[y] != y:
                y = par[y]
            r.append(y)
        ru, rv, rw = r[u], r[v], r[w]
        if ru == rv == rw:
            k = 4
        elif ru == rv:
            k = 1
        elif rv == rw:
            k = 2
        elif ru == rw:
            k = 3
        else:
            k = 0
        out[k][code] = out[k].get(code, 0) + 1
    return out


def muladd(dst, A, B, coef):
    for ka, va in A.items():
        for kb, vb in B.items():
            k = ka + kb
            dst[k] = dst.get(k, 0) + coef * va * vb


def polar2(A, B):
    """2*B(v_A,v_B) as dict."""
    n1, a1, b1, c1, e1 = A
    n2, a2, b2, c2, e2 = B
    out = {}
    for X, Y in [(a1, b2), (a2, b1), (a1, c2), (a2, c1), (b1, c2), (b2, c1)]:
        muladd(out, X, Y, 1)
    muladd(out, c1, c2, 2)
    muladd(out, c1, n2, 1)
    muladd(out, c2, n1, 1)
    muladd(out, n1, e2, -1)
    muladd(out, n2, e1, -1)
    return {k: v for k, v in out.items() if v != 0}


def random_base(nv, mlo, mhi, rng, nt=None):
    """random base-class graph: edges only between a terminal and a non-terminal"""
    term = [0, 1, 2]
    nonterm = list(range(3, nv))
    cand = [(t, x) for t in term for x in nonterm]
    m = rng.randint(mlo, min(mhi, len(cand)))
    return rng.sample(cand, m)


def main():
    rng = random.Random(4242)
    rep = {'pairs': 0, 'odd': 0, 'neg': [], 'negc': 0}
    for nv in [4, 5, 6, 7]:
        for t in range(30):
            A = random_base(nv, 2, min(8, 3 * (nv - 3)), rng)
            B = random_base(nv, 2, min(8, 3 * (nv - 3)), rng)
            if not A or not B:
                continue
            for (u, v, w) in [(0, 1, 2), (0, 2, 1), (1, 0, 2), (2, 1, 0)]:
                va = vvec(A, nv, u, v, w, len(A), 0)
                vb = vvec(B, nv, u, v, w, len(B), len(A))
                p2 = polar2(va, vb)
                rep['pairs'] += 1
                if any(c % 2 for c in p2.values()):
                    rep['odd'] += 1
                neg = {k: c for k, c in p2.items() if c < 0}
                if neg:
                    rep['negc'] += 1
                    if len(rep['neg']) < 6:
                        rep['neg'].append({'n': nv, 'A': A, 'B': B, 'T': (u, v, w),
                                           'min': min(p2.values()),
                                           'negcount': len(neg)})
        print(f'n={nv}: pairs {rep["pairs"]} odd {rep["odd"]} negpairs {rep["negc"]}', flush=True)
    print('FINAL pairs', rep['pairs'], 'odd', rep['odd'], 'negpairs', rep['negc'])
    with open(r'D:\Users\15272\Desktop\AI4MATH\research\r2333\bilinear.json', 'w') as f:
        json.dump({'pairs': rep['pairs'], 'odd': rep['odd'], 'negpairs': rep['negc'],
                   'examples': rep['neg']}, f, indent=1)


if __name__ == '__main__':
    main()
