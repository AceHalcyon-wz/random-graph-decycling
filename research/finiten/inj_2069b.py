"""R2069: the two-forest injection target for T >= 0.

T = Z_uv Z_vw + Z_uw (Z - Z_5) - Z_5 Z_1  (all Z_pi = EXACT connectivity classes
of {u,v,w} among forests of H).  Hence
    T = [Z_uv Z_vw + Z_uw Z_vw + Z_uv Z_uw + Z_uw Z_1] - Z_1 Z_5,
i.e.  T >= 0 (coeff.-wise) <=>  n1*e  <=  ab + bc + ca + n1*c.

Tests:
 (A) monomial-level sign scan of T, of ab - n1 e, of ab+bc+ca+n1c-n1e  (same thing);
 (B) for every "bad" pair (F in class 1, G in class 5): count edges e of G with
     e not in F, such that (G-e) has class in {uv,vw,uw} and (F+e) has class in
     {uv,vw,uw}.  ('valid transfer')
 (C) per-monomial-bucket bipartite matching bad -> positive pairs (augmenting paths).
"""
import sys
from collections import defaultdict
sys.path.insert(0, '.')


def forests(n, edges):
    m = len(edges)
    out = []
    for mask in range(1 << m):
        par = list(range(n))

        def find(x):
            while par[x] != x:
                par[x] = par[par[x]]
                x = par[x]
            return x
        ok = True
        for i, (a, b) in enumerate(edges):
            if (mask >> i) & 1:
                ra, rb = find(a), find(b)
                if ra == rb:
                    ok = False
                    break
                par[ra] = rb
        if ok:
            out.append(mask)
    return out


def clsmask(n, edges, mask, u, v, w):
    par = list(range(n))

    def find(x):
        while par[x] != x:
            par[x] = par[par[x]]
            x = par[x]
        return x
    for i, (a, b) in enumerate(edges):
        if (mask >> i) & 1:
            ra, rb = find(a), find(b)
            if ra != rb:
                par[ra] = rb
    su, sv, sw = find(u), find(v), find(w)
    if su == sv == sw:
        return '5'
    if su == sv:
        return 'uv'
    if su == sw:
        return 'uw'
    if sv == sw:
        return 'vw'
    return '1'


def bucket(n, edges, masks, u, v, w, all_edges):
    """dict monomial(exponent tuple over all edge slots) -> list of masks"""
    d = defaultdict(list)
    for mk in masks:
        key = tuple(all_edges.index(i) if False else i for i in range(len(edges)) if (mk >> i) & 1)
        d[key].append(mk)
    return d


okpairs = {('uv','vw'),('vw','uv'),('uv','uw'),('uw','uv'),('vw','uw'),('uw','vw'),('1','uw')}


def analyse(name, n, edges, u, v, w):
    FS = forests(n, edges)
    cls = {mk: clsmask(n, edges, mk, u, v, w) for mk in FS}
    bycls = defaultdict(list)
    for mk in FS:
        bycls[cls[mk]].append(mk)
    n1, e5 = bycls['1'], bycls['5']
    a, b, c = bycls['uv'], bycls['vw'], bycls['uw']

    # (A) monomial sign scan of T and of ab-n1e
    def poly_sign(pairs):
        """pairs: list of (maskF, maskG, sign_list) folded by monomial"""
        d = defaultdict(int)
        for mF, mG in pairs:
            key = tuple(sorted([i for i in range(len(edges)) if (mF >> i) & 1] +
                               [i for i in range(len(edges)) if (mG >> i) & 1]))
            d[key] += 1
        return d
    Tpos = poly_sign([(F, G) for F in a for G in b] + [(F, G) for F in a for G in c] +
                     [(F, G) for F in b for G in c] + [(F, G) for F in c for G in n1])
    Tneg = poly_sign([(F, G) for F in n1 for G in e5])
    negT = {k: Tpos.get(k, 0) - Tneg.get(k, 0) for k in set(Tpos) | set(Tneg)}
    negT = {k: x for k, x in negT.items() if x < 0}
    abpos = poly_sign([(F, G) for F in a for G in b])
    negAB = {k: abpos.get(k, 0) - Tneg.get(k, 0) for k in set(abpos) | set(Tneg)}
    negAB = {k: x for k, x in negAB.items() if x < 0}

    # (B) valid transfers
    bad = [(F, G) for F in n1 for G in e5]
    stats = defaultdict(int)
    good_pairs_by_mono = defaultdict(list)
    bad_by_mono = defaultdict(list)
    for F, G in bad:
        key = tuple(sorted([i for i in range(len(edges)) if (F >> i) & 1] +
                           [i for i in range(len(edges)) if (G >> i) & 1]))
        bad_by_mono[key].append((F, G))
        vals = []
        for i in range(len(edges)):
            if not ((G >> i) & 1):
                continue
            if (F >> i) & 1:
                continue          # e already in F: transfer ill-defined
            Fp, Gp = F | (1 << i), G & ~(1 << i)
            cf = clsmask(n, edges, Fp, u, v, w)
            cg = clsmask(n, edges, Gp, u, v, w)
            if (cf, cg) in okpairs:
                vals.append((i, Fp, Gp, cf, cg))
        if vals:
            stats['bad_with_valid'] += 1
        else:
            stats['bad_without'] += 1
        for i, Fp, Gp, cf, cg in vals:
            good_pairs_by_mono[key].append((Fp, Gp))
    for key in good_pairs_by_mono:
        good_pairs_by_mono[key] = list(set(good_pairs_by_mono[key]))
    # (C) matching per bucket
    match_ok = 0
    match_bad = []
    for key, bs in bad_by_mono.items():
        gs = good_pairs_by_mono.get(key, [])
        # simple augmenting path
        matchG = {}

        def try_aug(bi, seen):
            F, G = bi
            for i in range(len(edges)):
                if not ((G >> i) & 1) or ((F >> i) & 1):
                    continue
                Fp, Gp = F | (1 << i), G & ~(1 << i)
                cf = clsmask(n, edges, Fp, u, v, w)
                cg = clsmask(n, edges, Gp, u, v, w)
                if (cf, cg) not in okpairs:
                    continue
                gp = (Fp, Gp)
                if gp in seen:
                    continue
                seen.add(gp)
                if gp not in matchG or try_aug(matchG[gp], seen):
                    matchG[gp] = bi
                    return True
            return False
        allm = all(try_aug(bi, set()) for bi in bs)
        if allm:
            match_ok += 1
        else:
            match_bad.append((key, len(bs), len(gs)))
    print(f"{name}: |1|={len(n1)} |5|={len(e5)} |uv|={len(a)} |vw|={len(b)} |uw|={len(c)} "
          f"negT={len(negT)} negAB={len(negAB)} bad={len(bad)} "
          f"with_valid={stats['bad_with_valid']} without={stats['bad_without']} "
          f"buckets_ok={match_ok}/{len(bad_by_mono)}")
    if match_bad[:2]:
        print("   match failures:", match_bad[:2])
    return len(negT) == 0, len(negAB) == 0, stats['bad_without'] == 0, not match_bad


C3 = [(0, 1), (1, 2), (2, 0)]
C4 = [(0, 1), (1, 2), (2, 3), (3, 0)]
C5 = [(0, 1), (1, 2), (2, 3), (3, 4), (4, 0)]
K4 = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]
W4 = [(0, 1), (1, 2), (2, 3), (3, 0), (0, 4), (1, 4), (2, 4), (3, 4)]
diamond = [(0, 1), (1, 2), (0, 3), (3, 2)]          # u=0,v=1,w=2
bowtie = [(0, 1), (1, 2), (2, 0), (0, 3), (3, 2)]   # u=0,v=2,w=3
K33 = [(a, 3 + b) for a in range(3) for b in range(3)]

tests = [
    ('C3', 3, C3, 0, 1, 2),
    ('C4', 4, C4, 0, 1, 2),
    ('C5', 5, C5, 0, 1, 2),
    ('diamond', 4, diamond, 0, 1, 2),
    ('bowtie', 4, bowtie, 0, 2, 3),
    ('K4', 4, K4, 0, 2, 3),
    ('W4', 5, W4, 0, 1, 2),
    ('K33', 6, K33, 0, 1, 3),
    ('K4t', 4, K4, 0, 1, 2),
]
res = []
for nm, n, E, uu, vv, ww in tests:
    res.append(analyse(nm, n, E, uu, vv, ww))
print("summary T>=0:", sum(r[0] for r in res), "/", len(res),
      "| ab>=n1e:", sum(r[1] for r in res), "/", len(res),
      "| every bad pair has valid transfer:", sum(r[2] for r in res), "/", len(res),
      "| matching:", sum(r[3] for r in res), "/", len(res))
