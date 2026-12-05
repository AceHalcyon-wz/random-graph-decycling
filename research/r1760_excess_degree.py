# -*- coding: utf-8 -*-
"""R1760: excess degree q_max of the argmax face and the chain-side (L) bound.

Setting: G = K + chains, M = chain-contracted kernel multigraph (R1757-C/D).
A*(M) = argmax_A [ |A| - Exc_M(A) ],  Exc_M(A) = sum_comp (e_c-v_c)^+ of M[A].

Two statements are exercised here.

(A) PROVED reduction.  Every A in A* with q = Exc_M(A) contains a maximum
    induced pseudoforest A' of M (R1757-B) with |A \\ A'| = q = |A| - k_max(M).
    Hence  #{A in A* : Exc_M(A)=q} <= N_kmax(M) * C(n_K, q),  and since every
    top-layer set of G cuts exactly Exc_M(A) chains with m_i positions each,
        N_kmax(G) <= N_kmax(M) * sum_{q=0}^{q_max} C(n_K,q) * C(h,q) * m_max^q
                  <= N_kmax(M) * (q_max+1) * (n_K * h * m_max)^{q_max}.
    So (L) on the 2-core follows from (L) on M plus q_max = o(n/log n).

(B) MEASUREMENT.  q_max over the argmax face A* of random ER kernels
    (and a few structured kernels for contrast).

usage: python research/r1760_excess_degree.py [ncases] [seed]
"""
from __future__ import annotations
import io, json, os, random, sys, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from r1757_chain_cut import (kmax_exact, excess_pf, is_pf, er_graph, core_two,
                             decompose)  # noqa: E402

OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                   'decycling_results', 'finiten')


def face_profile(nK, kedge, chains):
    """k_max(M), N_kmax(M) and the excess profile of the argmax face."""
    Medges = list(kedge) + [(x, y) for (x, y, m) in chains]
    kM, NkM, _ = kmax_exact(nK, Medges)
    best = -10 ** 9
    arg = []
    for A in range(1 << nK):
        vs = [i for i in range(nK) if (A >> i) & 1]
        na = len(vs)
        idx = {v: j for j, v in enumerate(vs)}
        Ke = [(idx[u], idx[v]) for (u, v) in kedge if (A >> u) & 1 and (A >> v) & 1]
        if not is_pf(na, Ke):
            # tau = infinity: A is not admissible for the chain formula
            continue
        Ce = [(idx[u], idx[v]) for (u, v, m) in chains if (A >> u) & 1 and (A >> v) & 1]
        exc = excess_pf(na, Ke + Ce)
        val = na - exc
        if val > best:
            best, arg = val, [(A, exc)]
        elif val == best:
            arg.append((A, exc))
    assert best == kM, (best, kM)
    excs = sorted(set(e for (_, e) in arg))
    return dict(kM=kM, NkM=NkM, narg=len(arg), qmax=max(excs), excs=excs,
                narg_pos=sum(1 for (_, e) in arg if e >= 1))


def main():
    ncases = int(sys.argv[1]) if len(sys.argv) > 1 else 14
    seed = int(sys.argv[2]) if len(sys.argv) > 2 else 20261028
    rng = random.Random(seed)
    rep = dict(cores=[], struct=[])
    done = 0
    t0 = time.time()
    while done < ncases:
        G = er_graph(24, 3.0, rng)
        al, E = core_two(24, G)
        nv = len(al)
        if nv < 10 or nv > 24:
            continue
        mp = {v: i for i, v in enumerate(al)}
        Em = [(mp[u], mp[v]) for (u, v) in E]
        dec = decompose(nv, Em)
        if dec is None:
            continue
        branch, kedge, chains, sum_m = dec
        nK = len(branch)
        if nK > 17:
            continue
        km = {v: i for i, v in enumerate(branch)}
        Ke = [(km[u], km[v]) for (u, v) in kedge]
        Ch = [(km[u], km[v], m) for (u, v, m) in chains]
        pr = face_profile(nK, Ke, Ch)
        rec = dict(n_core=nv, nK=nK, mK=len(Ke), nch=len(Ch), sum_m=sum_m,
                   m_max=max([m for (_, _, m) in Ch], default=1), **pr)
        rep['cores'].append(rec)
        print('  core n=%2d | K n=%2d m=%2d ch=%2d m_max=%d | kM=%2d NkM=%3d '
              'narg=%3d qmax=%d excs=%s  (%.1fs)'
              % (nv, nK, len(Ke), len(Ch), rec['m_max'], pr['kM'], pr['NkM'],
                 pr['narg'], pr['qmax'], pr['excs'], time.time() - t0), flush=True)
        done += 1
    qs = [c['qmax'] for c in rep['cores']]
    print('[QMAX] cases=%d  qmax values=%s  max=%d' % (len(qs), qs, max(qs)))
    os.makedirs(OUT, exist_ok=True)
    p = os.path.join(OUT, 'r1760_excess_degree.json')
    io.open(p, 'w', encoding='utf-8').write(json.dumps(rep, indent=1))
    print('saved ->', p)


if __name__ == '__main__':
    main()
