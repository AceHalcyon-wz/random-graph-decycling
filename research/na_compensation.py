"""R1191 -- compensation inequality: exact reduction + symbolic verdicts.

GAP-43 / OPEN-NEW-COMPENSATION-INEQ, in its exact algebraic form.

Let H be a finite multigraph with positive edge weights w, and let
    Z = sum over forests F of w(F)          (w(F) = prod_{e in F} w_e)
    X = 1{u~v in F},  Y = 1{a~b in F},
    D = 1{not X} 1{not Y} 1{cross-paired}   ("cross" = u~a&v~b or u~b&v~a)
    Bad = 1{not X} 1{not Y} 1{not cross}.

Splitting Z into the five terminal-membership classes
    XY (both), Xo (X only), Yo (Y only), D, Bad
gives, with ZX, ZY, ZXY, ZD the usual unnormalised sums:

(R1191-A)  THE FIVE-CLASS IDENTITY (unconditional):
       N := ZX*ZY - Z*(ZXY - ZD)
          == Z_notX * Z_notY - Z_Bad * Z.
   Equivalently, for the normalised forest measure mu,
       Cov_mu(X,Y) <= mu[D]   <=>   mu[Bad] <= mu[notX] * mu[notY].

(R1191-B)  DELETION-CONTRACTION RECURSION.  For any edge e of H with weight w,
       N(H) = N(H-e) + w*M + w^2*N(H/e),
       M := ZnotX(H-e)*ZnotY(H/e) + ZnotX(H/e)*ZnotY(H-e)
            - ZBad(H-e)*Z(H/e) - ZBad(H/e)*Z(H-e).
   So N >= 0 follows by induction on |E| from M >= 0 plus the base case
   (all weights zero: Bad = 1, notX = notY = 1, N = 0, tight).

(R1191-C)  Symbolic verdicts on the kernel families left by the exact
   2-terminal module reduction: cycle / theta / smallest 3-connected.
"""
import itertools
import random
import sys

import sympy as sp

U, V, A, B = 0, 1, 2, 3
TNAMES = 'uvab'
KEYS = ('Z', 'ZX', 'ZY', 'ZXY', 'ZD', 'ZnotX', 'ZnotY', 'ZBad',
        'XY', 'Xo', 'Yo', 'D', 'Bad')


def _find(par, x):
    r = x
    while par[r] != r:
        r = par[r]
    while par[x] != r:
        par[x], x = r, par[x]
    return r


def forest_stats(n, edges, terms):
    """Exact symbolic weight sums of the five terminal classes."""
    u, v, a, b = terms
    m = len(edges)
    tot = {k: sp.Integer(0) for k in KEYS}
    for mask in range(1 << m):
        par = list(range(n))
        ok = True
        w = sp.Integer(1)
        for k in range(m):
            if (mask >> k) & 1:
                i, j, wk = edges[k]
                ri, rj = _find(par, i), _find(par, j)
                if ri == rj:
                    ok = False
                    break
                par[ri] = rj
                w = w * wk
        if not ok:
            continue
        X = _find(par, u) == _find(par, v)
        Y = _find(par, a) == _find(par, b)
        cross = ((_find(par, u) == _find(par, a) and _find(par, v) == _find(par, b)) or
                 (_find(par, u) == _find(par, b) and _find(par, v) == _find(par, a)))
        tot['Z'] += w
        if X:
            tot['ZX'] += w
        if Y:
            tot['ZY'] += w
        if X and Y:
            tot['ZXY'] += w
            tot['XY'] += w
        elif X:
            tot['Xo'] += w
        elif Y:
            tot['Yo'] += w
        else:
            if cross:
                tot['ZD'] += w
                tot['D'] += w
            else:
                tot['ZBad'] += w
                tot['Bad'] += w
        if not X:
            tot['ZnotX'] += w
        if not Y:
            tot['ZnotY'] += w
    return tot


def N_original(s):
    return sp.expand(s['ZX'] * s['ZY'] - s['Z'] * (s['ZXY'] - s['ZD']))


def N_polarised(s):
    return sp.expand(s['ZnotX'] * s['ZnotY'] - s['ZBad'] * s['Z'])


# ------------------------------------------------------------------ surgery
def delete_edge(n, edges, k):
    return n, [e for i, e in enumerate(edges) if i != k]


def contract_edge(n, edges, k, terms):
    i, j = edges[k][0], edges[k][1]
    mp, nxt = {}, 0
    for x in range(n):
        if x != j:
            mp[x] = nxt
            nxt += 1

    def r(x):
        return mp[i] if x == j else mp[x]

    out = []
    for t, e in enumerate(edges):
        if t == k:
            continue
        x, y = r(e[0]), r(e[1])
        if x != y:
            out.append((x, y, e[2]))
    return nxt, out, tuple(r(x) for x in terms)


def syms_of(edges):
    seen, out = set(), []
    for e in edges:
        if e[2] not in seen:
            seen.add(e[2])
            out.append(e[2])
    return out


def verdict(N, syms, label, npts=4000):
    """Return (tag, witness).  tag in ZERO / POS-COEFF / POS-SOS2 / NUMERIC / NEG."""
    if N == 0:
        return 'ZERO', None
    N = sp.expand(N)
    poly = sp.Poly(N, *syms)
    if all(c > 0 for c in poly.coeffs()):
        return 'POS-COEFF', None
    subs = {s: s ** 2 for s in syms}
    try:
        N2 = sp.expand(N.subs(subs, simultaneous=True))
        if all(c > 0 for c in sp.Poly(N2, *syms).coeffs()):
            return 'POS-SOS2', None
    except Exception:
        pass
    f = sp.lambdify(syms, N, 'numpy')
    rng = random.Random(7)
    best = None
    for _ in range(npts):
        pts = [10 ** rng.uniform(-1.5, 1.0) for _ in syms]
        try:
            val = float(f(*pts))
        except Exception:
            continue
        if best is None or val < best[0]:
            best = (val, pts)
    if best is not None and best[0] < -1e-9:
        return 'NEG', best
    return 'NUMERIC', best


# ------------------------------------------------------------------ patterns
def cycle_patterns():
    t = sp.symbols('t1:9')
    P = []
    e4 = [(0, 1, t[0]), (1, 2, t[1]), (2, 3, t[2]), (3, 0, t[3])]
    P.append(('C4 alternating (u,a,v,b)', 4, e4, (0, 2, 1, 3)))
    P.append(('C4 paired (u,v,a,b)', 4, e4, (0, 1, 2, 3)))
    e3 = [(0, 1, t[0]), (1, 2, t[1]), (2, 0, t[2])]
    seen = set()
    for coin in [(U, V), (U, A), (U, B), (V, A), (V, B), (A, B)]:
        groups = {0: set(coin), 1: set(), 2: set()}
        rest = [x for x in (U, V, A, B) if x not in coin]
        groups[1].add(rest[0])
        groups[2].add(rest[1])
        key = tuple(sorted(tuple(sorted(g)) for g in groups.values()))
        if key in seen:
            continue
        seen.add(key)
        loc = {}
        for vi, g in groups.items():
            for x in g:
                loc[x] = vi
        P.append(('C3 coincid %s%s' % (TNAMES[coin[0]], TNAMES[coin[1]]),
                  3, e3, (loc[U], loc[V], loc[A], loc[B])))
    e2 = [(0, 1, t[0]), (0, 1, t[1])]
    done = set()
    for r in range(1, 3):
        for bl in itertools.product(range(r), repeat=4):
            if len(set(bl)) != r:
                continue
            if max(bl) != r - 1 or sorted(set(bl)) != list(range(r)):
                continue
            mp, norm = {}, []
            for x in bl:
                if x not in mp:
                    mp[x] = len(mp)
                norm.append(mp[x])
            key = tuple(norm)
            if key in done:
                continue
            done.add(key)
            P.append(('C2 partition %s' % (key,), 2, e2,
                      (key[U], key[V], key[A], key[B])))
    P.append(('C1 all coincident', 1, [], (0, 0, 0, 0)))
    return P


def _canon(pat):
    Js, Jt, arcs = pat[0], pat[1], pat[2:]
    best = None
    for perm in itertools.permutations(range(3)):
        for flip in (0, 1):
            a2 = tuple(tuple(reversed(arcs[perm[i]])) if flip else arcs[perm[i]]
                       for i in range(3))
            cand = ((Jt if flip else Js), (Js if flip else Jt)) + a2
            if best is None or cand < best:
                best = cand
    return best


def theta_patterns():
    pats = set()
    locs = ['s', 't', 0, 1, 2]
    for ass in itertools.product(locs, repeat=4):
        Js = tuple(sorted(x for x, l in zip((U, V, A, B), ass) if l == 's'))
        Jt = tuple(sorted(x for x, l in zip((U, V, A, B), ass) if l == 't'))
        arc_terms = [tuple(x for x, l in zip((U, V, A, B), ass) if l == i)
                     for i in range(3)]
        perms = [list(itertools.permutations(arc)) for arc in arc_terms]
        for os_ in itertools.product(*perms):
            pats.add(_canon((Js, Jt, os_[0], os_[1], os_[2])))
    P = []
    for pat in sorted(pats):
        Js, Jt, arcs = pat[0], pat[1], pat[2:]
        vid, nxt = {}, 2
        edges, syms = [], []
        sidx = 0
        for arc in arcs:
            prev = 0
            for term in arc:
                if term not in vid:
                    vid[term] = nxt
                    nxt += 1
                w = sp.Symbol('w%d' % sidx)
                sidx += 1
                syms.append(w)
                edges.append((prev, vid[term], w))
                prev = vid[term]
            w = sp.Symbol('w%d' % sidx)
            sidx += 1
            syms.append(w)
            edges.append((prev, 1, w))
        for term in Js:
            vid[term] = 0
        for term in Jt:
            vid[term] = 1
        label = 'theta Js=%s Jt=%s arcs=%s' % (
            ''.join(TNAMES[x] for x in Js) or '-',
            ''.join(TNAMES[x] for x in Jt) or '-',
            [''.join(TNAMES[x] for x in arc) or '-' for arc in arcs])
        P.append((label, nxt, edges, (vid[U], vid[V], vid[A], vid[B])))
    return P


def threeconn_patterns():
    t = sp.symbols('x1:13')
    P = []
    ek = [(0, 1, t[0]), (0, 2, t[1]), (0, 3, t[2]),
          (1, 2, t[3]), (1, 3, t[4]), (2, 3, t[5])]
    P.append(('K4 (u,v,a,b)', 4, ek, (0, 1, 2, 3)))
    P.append(('K4-uv (u,v,a,b)', 4, ek[1:], (0, 1, 2, 3)))
    ek2 = [e for e in ek if set(e[:2]) != {0, 2}]
    P.append(('K4-ua (u,v,a,b)', 4, ek2, (0, 1, 2, 3)))
    rim = [(0, 1, t[0]), (1, 2, t[1]), (2, 3, t[2]), (3, 0, t[3])]
    spokes = [(4, 0, t[4]), (4, 1, t[5]), (4, 2, t[6]), (4, 3, t[7])]
    ew = rim + spokes
    P.append(('W4 paired (u,v,a,b)', 5, ew, (0, 1, 2, 3)))
    P.append(('W4 alternating (u,a,v,b)', 5, ew, (0, 2, 1, 3)))
    K23 = [(0, 3, t[0]), (0, 4, t[1]), (0, 5, t[2]),
           (1, 3, t[3]), (1, 4, t[4]), (1, 5, t[5]),
           (2, 3, t[6]), (2, 4, t[7]), (2, 5, t[8])]
    P.append(('K33 (u,v,a,b)', 6, K23, (0, 1, 2, 3)))
    return P


# ------------------------------------------------------------------ driver
def run(patterns, do_dc=True):
    stats_rows = []
    n_neg = 0
    for (label, n, edges, terms) in patterns:
        syms = syms_of(edges)
        s = forest_stats(n, edges, terms)
        N1 = N_original(s)
        N2 = N_polarised(s)
        id_ok = sp.expand(N1 - N2) == 0
        tag, wit = verdict(N2, syms, label)
        # normalised readouts at w = 1
        one = {s_: sp.Integer(1) for s_ in syms}
        vals = {k: s[k].subs(one) for k in ('Z', 'XY', 'Xo', 'Yo', 'D', 'Bad')}
        row = (label, id_ok, tag, vals)
        stats_rows.append(row)
        flag = '  <<< NEG' if tag == 'NEG' else ''
        print('%-42s id=%-5s %-12s  Z=%-6s XY=%-5s Xo=%-5s Yo=%-5s D=%-5s Bad=%-5s%s'
              % (label, id_ok, tag, vals['Z'], vals['XY'], vals['Xo'],
                 vals['Yo'], vals['D'], vals['Bad'], flag))
        if tag == 'NEG':
            n_neg += 1
            print('      witness:', wit)
        if do_dc and len(edges) >= 2:
            bad = 0
            mpos = 0
            mneg = 0
            for k in range(len(edges)):
                w = edges[k][2]
                _, ed = delete_edge(n, edges, k)
                nc, ec, tc = contract_edge(n, edges, k, terms)
                s0 = forest_stats(n, ed, terms)
                s1 = forest_stats(nc, ec, tc)
                N0 = N_polarised(s0)
                N1c = N_polarised(s1)
                M = sp.expand(s0['ZnotX'] * s1['ZnotY'] + s1['ZnotX'] * s0['ZnotY']
                              - s0['ZBad'] * s1['Z'] - s1['ZBad'] * s0['Z'])
                rhs = sp.expand(N0 + w * M + w ** 2 * N1c)
                if sp.expand(N2 - rhs) != 0:
                    bad += 1
                mtag, _ = verdict(M, syms, label)
                if mtag in ('POS-COEFF', 'POS-SOS2', 'ZERO'):
                    mpos += 1
                else:
                    mneg += 1
            print('      DC: recursion mismatches=%d ; M verdicts POS=%d other=%d'
                  % (bad, mpos, mneg))
    print('TOTAL NEG patterns:', n_neg)
    return stats_rows


if __name__ == '__main__':
    which = sys.argv[1] if len(sys.argv) > 1 else 'cycle'
    if which in ('cycle',):
        run(cycle_patterns())
    elif which in ('theta',):
        run(theta_patterns(), do_dc=False)
    elif which in ('3conn',):
        run(threeconn_patterns())
    elif which == 'small':
        run(cycle_patterns()[:2] + threeconn_patterns())
