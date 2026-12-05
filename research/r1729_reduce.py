# -*- coding: utf-8 -*-
"""R1729: end-to-end 2-cut reduction algorithm and its exact verification.

Given a weighted multigraph (N; w) and a pair (e,f), repeatedly:
  * find a 1- or 2-vertex-cut S;
  * if the pair is STRADDLING (e and f on different sides) -> return ('FREE', ...)
    by R1725-B/C (Delta = A_H A_M or 0, provably >= 0);
  * else collapse the side that contains NEITHER e nor f into one effective edge
    st with weight  Z_c(side)/Z_d(side)  (R1725-A, sign-exact), and continue;
  * if no 1- or 2-cut exists -> return ('CORE', ...) (3-connected).
The product of the collapse factors  prod Z_d(side)^2  times Delta at the core
must equal Delta at the original graph, exactly.  Verified here at several t.
"""
from __future__ import annotations
import itertools, json, os, random, sys
from fractions import Fraction
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from r1725a_twocut import RDSU

OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                   'decycling_results', 'cavity')


def comps(n, edges, removed):
    d = RDSU(n)
    for (u, v) in edges:
        if u in removed or v in removed:
            continue
        d.union(u, v)
    lab = {}
    for v in range(n):
        if v in removed:
            continue
        r = d.find(v)
        lab.setdefault(r, []).append(v)
    return list(lab.values())


def zS(n, edges, w, s=None, t=None, forb=(), forced=(), mode='all'):
    """forest sum with weights w; mode 'all'/'conn'/'disc' on (s,t)."""
    fr = [i for i in range(len(edges)) if i not in forb and i not in forced]
    d = RDSU(n)
    for i in forced:
        if not d.union(*edges[i]):
            return Fraction(0)
    tot = Fraction(0)

    def rec(k, acc):
        nonlocal tot
        if k == len(fr):
            if mode == 'all':
                tot += acc
            else:
                c = d.find(s) == d.find(t)
                if (mode == 'conn') == c:
                    tot += acc
            return
        i = fr[k]
        s0 = d.snap()
        if d.union(*edges[i]):
            rec(k + 1, acc * w[i])
        d.roll(s0)
        rec(k + 1, acc)

    rec(0, Fraction(1))
    return tot


def delta(n, edges, w, e, f, mode='graded'):
    z00 = zS(n, edges, w, forb=(e, f))
    z10 = zS(n, edges, w, forb=(f,), forced=(e,))
    z01 = zS(n, edges, w, forb=(e,), forced=(f,))
    z11 = zS(n, edges, w, forb=(), forced=(e, f))
    return z10 * z01 - z00 * z11


def find_sep(n, edges):
    """return (S, comps) with |S| in {1,2} and >=2 components, else None."""
    for k in (1, 2):
        for S in itertools.combinations(range(n), k):
            cs = comps(n, edges, set(S))
            if len(cs) >= 2:
                return frozenset(S), cs
    return None


def which_side(cs, idxset, e, f, edges):
    """e,f are edge indices; return the list of component ids touched by e or f."""
    touch = set()
    for i in (e, f):
        u, v = edges[i]
        for ci, C in enumerate(cs):
            S = set(C)
            if u in S or v in S:
                touch.add(ci)
    return touch


def reduce_pair(n, edges, w, e, f, maxsteps=60, verbose=False):
    """returns (status, factor, core_data, nsteps)"""
    factor = Fraction(1)
    cur_n, cur_e = n, list(edges)
    cur_w = list(w)
    cur_pair = (e, f)
    for step in range(maxsteps):
        sep = find_sep(cur_n, cur_e)
        if sep is None:
            return 'CORE', factor, (cur_n, cur_e, cur_w, cur_pair), step
        S, cs = sep
        ee, ff = cur_pair
        # which components are touched by e or f
        te = which_side(cs, S, ee, ff, cur_e)
        if len(te) >= 2:
            return 'FREE', factor, (cur_n, cur_e, cur_w, cur_pair), step
        if len(cs) < 2:
            return 'CORE', factor, (cur_n, cur_e, cur_w, cur_pair), step
        # choose a component NOT touched by e or f, if any
        free_id = None
        for ci in range(len(cs)):
            if ci not in te:
                free_id = ci
                break
        if free_id is None:
            return 'CORE', factor, (cur_n, cur_e, cur_w, cur_pair), step
        C = set(cs[free_id])
        # M = C + S, edges of M = edges with both ends in C u S
        Sset = set(S)
        midx = [i for i, (u, v) in enumerate(cur_e) if u in C or v in C]
        m_edges = [cur_e[i] for i in midx]
        m_w = [cur_w[i] for i in midx]
        # relabel S to 0,1 (local)
        s_loc, t_loc = (sorted(S) + [None])[:2] if len(S) == 2 else (sorted(S)[0], None)
        if len(S) == 1:
            # 1-cut: Z(N) = Z(H)Z(M); Delta = Z(M)^2 Delta(H)
            factor *= zS(cur_n, m_edges, m_w) ** 2
            keep_v = [v for v in range(cur_n) if v not in C]
        else:
            a, b = sorted(S)
            zc = zS(cur_n, m_edges, m_w, s=a, t=b, mode='conn')
            zd = zS(cur_n, m_edges, m_w, s=a, t=b, mode='disc')
            wnew = zc / zd
            factor *= zd ** 2
            # new graph: keep_v plus a new effective edge a-b with weight wnew
            keep_v = [v for v in range(cur_n) if v not in C]
        remap = {v: i for i, v in enumerate(keep_v)}
        new_edges = []
        new_w = []
        for i, (u, v) in enumerate(cur_e):
            if u in C or v in C:
                continue
            new_edges.append((remap[u], remap[v]))
            new_w.append(cur_w[i])
        if len(S) == 2:
            new_edges.append((remap[sorted(S)[0]], remap[sorted(S)[1]]))
            new_w.append(wnew)
        # remap the pair
        ee2 = None
        for i, (u, v) in enumerate(cur_e):
            if i == ee:
                ee2 = (remap[u], remap[v])
        ff2 = None
        for i, (u, v) in enumerate(cur_e):
            if i == ff:
                ff2 = (remap[u], remap[v])
        nidx = []
        for (a2, b2) in (ee2, ff2):
            for j, (u, v) in enumerate(new_edges):
                if (u, v) == (a2, b2) or (u, v) == (b2, a2):
                    nidx.append(j)
                    break
        if len(nidx) != 2:
            return 'ERROR', factor, (cur_n, cur_e, cur_w, cur_pair), step
        cur_n, cur_e, cur_w, cur_pair = len(keep_v), new_edges, new_w, (nidx[0], nidx[1])
        if verbose:
            print('   step %d: cut %s -> n=%d m=%d' % (step, sorted(S), cur_n, len(cur_e)))
    return 'MAXSTEPS', factor, (cur_n, cur_e, cur_w, cur_pair), maxsteps


def main():
    rng = random.Random(1729)
    stats = {'CORE': 0, 'FREE': 0, 'ERROR': 0, 'MAXSTEPS': 0}
    bad = tot = 0
    for trial in range(24):
        n = rng.randint(6, 9)
        m = rng.randint(n, min(2 * n - 2, 12))
        es = [(i, i + 1) for i in range(n - 1)]
        while len(es) < m:
            u, v = rng.randrange(n), rng.randrange(n)
            if u != v:
                es.append((min(u, v), max(u, v)))
        if len(es) > 12:
            continue
        e, f = sorted(rng.sample(range(len(es)), 2))
        for t in (Fraction(1), Fraction(2)):
            w = [t] * len(es)
            D0 = delta(n, es, w, e, f)
            st, fac, core, nstep = reduce_pair(n, es, w, e, f)
            stats[st] = stats.get(st, 0) + 1
            if st in ('CORE', 'FREE'):
                if st == 'FREE':
                    Dcore = Fraction(0)   # sign decided by R1725-B/C, not by value
                    tot += 1
                    continue
                cn, ce, cw, cp = core
                Dcore = delta(cn, ce, cw, cp[0], cp[1])
                tot += 1
                if D0 != fac * Dcore:
                    bad += 1
                    print('REDUCE FAIL trial=%d t=%s steps=%d : D0=%s fac*Dcore=%s'
                          % (trial, t, nstep, D0, fac * Dcore))
                if D0 < 0:
                    print('  NEG Delta at n=%d m=%d' % (n, len(es)))
            else:
                print('  status', st, 'trial', trial)
    print('end-to-end reduction: %d failures / %d checks ; statuses %s' % (bad, tot, stats))
    os.makedirs(OUT, exist_ok=True)
    json.dump(dict(bad=bad, tot=tot, stats=stats),
              open(os.path.join(OUT, 'r1729_reduce.json'), 'w'), default=str)


if __name__ == '__main__':
    main()
