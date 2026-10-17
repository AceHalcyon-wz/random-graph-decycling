"""na_kernel.py -- Symbolic engine for the weighted arboreal gas 4-terminal problem.

R1190 reduced the sign condition of GAP-39/GAP-43 to the compensation inequality

    Cov_mu(X, Y) <= mu[D]                                       (*)

for the forest measure mu on a finite multigraph H (P(F) ~ prod of edge weights),
with four terminals u, v, a, b and
    X = [u~v],  Y = [a~b],
    D = [not X][not Y][ (u~a & v~b) or (u~b & v~a) ]   (cross-paired).

Writing  Z, ZX, ZY, ZXY, ZD  for the unnormalized weights,  (*)  is equivalent to

    N := ZX * ZY - Z * (ZXY - ZD) >= 0.                         (**)

This script computes N exactly (sympy) on the kernel families left over by the
exact 2-terminal module reduction (see na_reduction_check.py):

  * cycle kernels  C2/C3/C4 (all terminal-coincidence patterns)
  * theta kernels  (three s-t arcs carrying the terminals; canonical patterns)
  * K4, K4-e, wheel W4       (smallest 3-connected kernels)

A pattern is CLOSED if N expands with all coefficients >= 0 (a proof of (**) for
that pattern, since weights are positive).
"""
import itertools
import sympy as sp

U, V, A, B = 0, 1, 2, 3  # terminal codes for pattern canonicalisation
TNAMES = 'uvab'


def engine(n, edges, u, v, a, b):
    """edges: list of (i, j, sympy symbol).  Return (Z, ZX, ZY, ZXY, ZD, N)."""
    m = len(edges)
    Z = sp.Integer(0); ZX = sp.Integer(0); ZY = sp.Integer(0)
    ZXY = sp.Integer(0); ZD = sp.Integer(0)
    for mask in range(1 << m):
        par = list(range(n))

        def find(x):
            while par[x] != x:
                par[x] = par[par[x]]
                x = par[x]
            return x

        ok = True
        w = sp.Integer(1)
        for idx in range(m):
            if (mask >> idx) & 1:
                i, j = edges[idx][0], edges[idx][1]
                ri, rj = find(i), find(j)
                if ri == rj:
                    ok = False
                    break
                par[ri] = rj
                w = w * edges[idx][2]
        if not ok:
            continue
        X = find(u) == find(v)
        Y = find(a) == find(b)
        D = (not X) and (not Y) and (
            (find(u) == find(a) and find(v) == find(b)) or
            (find(u) == find(b) and find(v) == find(a)))
        Z += w
        if X:
            ZX += w
        if Y:
            ZY += w
        if X and Y:
            ZXY += w
        if D:
            ZD += w
    N = sp.expand(ZX * ZY - Z * (ZXY - ZD))
    return Z, ZX, ZY, ZXY, ZD, N


def report(N, syms, label, verbose=False):
    if N == 0:
        print('%-46s  N = 0 (trivial)' % label)
        return 0, []
    poly = sp.Poly(N, *sorted(syms, key=str))
    coeffs = poly.coeffs()
    negs = [(m, c) for m, c in zip(poly.monoms(), coeffs) if c < 0]
    mn = min(coeffs)
    print('%-46s  terms=%-4d min_coeff=%-4s %s' %
          (label, len(coeffs), mn, 'NEG!' if negs else 'OK'))
    if negs:
        for m, c in negs[:6]:
            print('      neg monomial %s : %s' % (m, c))
    if verbose:
        print('      N =', N)
    return mn, negs


# ---------------------------------------------------------------- cycle kernels
def run_cycles():
    print('== cycle kernels ==')
    t = sp.symbols('t1:9')
    bad = 0
    # C4, alternating order u,a,v,b (crossing pairs)
    edges = [(0, 1, t[0]), (1, 2, t[1]), (2, 3, t[2]), (3, 0, t[3])]
    Z, ZX, ZY, ZXY, ZD, N = engine(4, edges, 0, 2, 1, 3)
    mn, ng = report(N, t[:4], 'C4 alternating (u,a,v,b)', verbose=True)
    # hand-derived closed form check
    t1, t2, t3, t4 = t[:4]
    closed = sp.expand(t1 * t3 * (1 + t1 + t3) + t2 * t4 * (1 + t2 + t4)
                       + (t1 * t3 - t2 * t4) ** 2)
    print('      closed-form check (alt):', sp.expand(N - closed) == 0)
    bad += 1 if ng else 0
    # C4, paired order u,v,a,b (non-crossing pairs)
    Z, ZX, ZY, ZXY, ZD, N = engine(4, edges, 0, 1, 2, 3)
    mn, ng = report(N, t[:4], 'C4 paired (u,v,a,b)', verbose=True)
    bad += 1 if ng else 0
    # C3: one coincidence (6 choices), triangle with edges t1,t2,t3
    e3 = [(0, 1, t[0]), (1, 2, t[1]), (2, 0, t[2])]
    seen = set()
    for coin in [(U, V), (U, A), (U, B), (V, A), (V, B), (A, B)]:
        groups = {0: set(coin), 1: set(), 2: set()}
        rest = [x for x in (U, V, A, B) if x not in coin]
        groups[1].add(rest[0]); groups[2].add(rest[1])
        key = tuple(sorted(tuple(sorted(g)) for g in groups.values()))
        if key in seen:
            continue
        seen.add(key)
        loc = {}
        for vi, g in groups.items():
            for x in g:
                loc[x] = vi
        Z, ZX, ZY, ZXY, ZD, N = engine(3, e3, loc[U], loc[V], loc[A], loc[B])
        lab = 'C3 coincid %s%s' % (TNAMES[coin[0]], TNAMES[coin[1]])
        mn, ng = report(N, t[:3], lab, verbose=True)
        bad += 1 if ng else 0
    # C2: two parallel edges; set partitions of terminals into <= 2 blocks
    e2 = [(0, 1, t[0]), (0, 1, t[1])]
    done = set()
    terms = (U, V, A, B)
    for r in range(1, 3):
        for blocks in itertools.product(range(r), repeat=4):
            if len(set(blocks)) != r:
                continue
            if max(blocks) != r - 1 or sorted(set(blocks)) != list(range(r)):
                continue
            norm = []
            mp = {}
            for bl in blocks:
                if bl not in mp:
                    mp[bl] = len(mp)
                norm.append(mp[bl])
            key = tuple(norm)
            if key in done:
                continue
            done.add(key)
            Z, ZX, ZY, ZXY, ZD, N = engine(2, e2, key[U], key[V], key[A], key[B])
            lab = 'C2 partition %s' % (key,)
            mn, ng = report(N, t[:2], lab)
            bad += 1 if ng else 0
    # C1: single vertex (fully degenerate)
    Z, ZX, ZY, ZXY, ZD, N = engine(1, [], 0, 0, 0, 0)
    report(N, [], 'C1 all coincident')
    return bad


# ---------------------------------------------------------------- theta kernels
def _canon(pat):
    """pat = (Js, Jt, arc0, arc1, arc2), terminals as ints.  Quotient by
    S_3 (arc permutations) x Z_2 (flip s<->t, reversing each arc)."""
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
    return sorted(pats)


def run_theta():
    print('== theta kernels ==')
    pats = theta_patterns()
    print('canonical patterns:', len(pats))
    bad = 0
    worst = None
    for k, pat in enumerate(pats):
        Js, Jt, arcs = pat[0], pat[1], pat[2:]
        # vertices: 0 = s, 1 = t, then one vertex per arc-terminal
        vid = {}
        nxt = 2
        edges = []
        syms = []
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
        Z, ZX, ZY, ZXY, ZD, N = engine(nxt, edges, vid[U], vid[V], vid[A], vid[B])
        lab = 'theta Js=%s Jt=%s arcs=%s' % (
            ''.join(TNAMES[x] for x in Js) or '-',
            ''.join(TNAMES[x] for x in Jt) or '-',
            [''.join(TNAMES[x] for x in arc) or '-' for arc in arcs])
        if N == 0:
            continue
        poly = sp.Poly(N, *sorted(syms, key=str))
        coeffs = poly.coeffs()
        negs = [c for c in coeffs if c < 0]
        if negs:
            bad += 1
            print('NEG: %s  min=%s' % (lab, min(negs)))
        if worst is None or min(coeffs) < worst[0]:
            worst = (min(coeffs), lab)
    print('theta patterns with N != 0 checked; NEG count =', bad)
    if worst:
        print('worst min coeff = %s at %s' % worst)
    return bad


# ------------------------------------------------------- 3-connected appetizers
def run_3conn():
    print('== small 3-connected kernels ==')
    t = sp.symbols('x1:13')
    bad = 0
    # K4: vertices 0,1,2,3 = u,v,a,b
    ek = [(0, 1, t[0]), (0, 2, t[1]), (0, 3, t[2]),
          (1, 2, t[3]), (1, 3, t[4]), (2, 3, t[5])]
    Z, ZX, ZY, ZXY, ZD, N = engine(4, ek, 0, 1, 2, 3)
    mn, ng = report(N, t[:6], 'K4 (u,v,a,b)', verbose=True)
    bad += 1 if ng else 0
    # K4 minus edge (u,v)
    Z, ZX, ZY, ZXY, ZD, N = engine(4, ek[1:], 0, 1, 2, 3)
    mn, ng = report(N, t[1:6], 'K4 - uv', verbose=True)
    bad += 1 if ng else 0
    # K4 minus edge (u,a)
    ek2 = [e for e in ek if set(e[:2]) != {0, 2}]
    Z, ZX, ZY, ZXY, ZD, N = engine(4, ek2, 0, 1, 2, 3)
    mn, ng = report(N, [e[2] for e in ek2], 'K4 - ua', verbose=True)
    bad += 1 if ng else 0
    # wheel W4: hub 4, rim 0-1-2-3-0; terminals rim, both pairings
    rim = [(0, 1, t[0]), (1, 2, t[1]), (2, 3, t[2]), (3, 0, t[3])]
    spokes = [(4, 0, t[4]), (4, 1, t[5]), (4, 2, t[6]), (4, 3, t[7])]
    ew = rim + spokes
    Z, ZX, ZY, ZXY, ZD, N = engine(5, ew, 0, 1, 2, 3)
    mn, ng = report(N, t[:8], 'W4 paired (u,v,a,b)')
    bad += 1 if ng else 0
    Z, ZX, ZY, ZXY, ZD, N = engine(5, ew, 0, 2, 1, 3)
    mn, ng = report(N, t[:8], 'W4 alternating (u,a,v,b)')
    bad += 1 if ng else 0
    return bad


if __name__ == '__main__':
    import sys
    which = sys.argv[1] if len(sys.argv) > 1 else 'all'
    total = 0
    if which in ('all', 'cycle'):
        total += run_cycles()
    if which in ('all', 'theta'):
        total += run_theta()
    if which in ('all', '3conn'):
        total += run_3conn()
    print('TOTAL NEGATIVE-COEFFICIENT FAILURES:', total)
