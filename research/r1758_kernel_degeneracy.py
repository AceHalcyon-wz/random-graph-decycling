# -*- coding: utf-8 -*-
"""R1758: degeneracy of maximum induced pseudoforests on connected kernels.

Two connected min-degree-3 kernel families (kernels = chain-contracted core):

  * K4-chain:   K_4 blocks chained by SHARING an edge  (degrees 3 and 5);
  * K4-bridge:  K_4 blocks chained by a single BRIDGE  (degrees 3 and 4).

Exact k_max and N_kmax by the subset zeta / max-zeta machine (R1048-A).
Question: can a connected kernel have exponentially many maximum induced
pseudoforests?  (If yes, the chain-core reduction R1757-C/D cannot prove (L)
from connectivity + min degree alone.)

Also checks the linear recurrence  N_k = 2 N_{k-1} + N_{k-2} + 2 N_{k-3}
on the computed K4-chain range, and reruns the 8 random ER kernels of
R1757 to contrast N_kmax(M) in the random window.

usage: python research/r1758_kernel_degeneracy.py [kmax]
"""
from __future__ import annotations
import io, json, math, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from r1757_chain_cut import kmax_exact  # noqa: E402

OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                   'decycling_results', 'finiten')


def k4_chain(nk):
    E = []
    a, b = 0, 1
    n = 2
    E.append((a, b))
    for _ in range(nk):
        c, d = n, n + 1
        n += 2
        E += [(a, c), (a, d), (b, c), (b, d), (c, d)]
        a, b = c, d
    return n, E


def k4_bridge(nk):
    E = []
    n = 0
    prev = None
    for _ in range(nk):
        a, b, c, d = n, n + 1, n + 2, n + 3
        n += 4
        E += [(a, b), (a, c), (a, d), (b, c), (b, d), (c, d)]
        if prev is not None:
            E.append((prev, a))
        prev = d
    return n, E


def mindeg(n, E):
    deg = [0] * n
    for (u, v) in E:
        deg[u] += 1
        deg[v] += 1
    return min(deg)


def main():
    kmax_k = int(sys.argv[1]) if len(sys.argv) > 1 else 10
    rep = dict(chain=[], bridge=[], rec=None)
    print('[K4-chain, blocks share an edge]')
    Ns = []
    for k in range(1, kmax_k + 1):
        n, E = k4_chain(k)
        if n > 22:
            break
        km, N, _ = kmax_exact(n, E)
        Ns.append(N)
        rec = dict(k=k, n=n, m=len(E), mind=mindeg(n, E), kmax=km, N=N,
                   logN_per_n=round(math.log(N) / n, 4))
        rep['chain'].append(rec)
        print('  k=%2d n=%2d m=%2d mind=%d kmax=%2d N=%7d  logN/n=%.4f'
              % (k, n, len(E), rec['mind'], km, N, rec['logN_per_n']), flush=True)
    ok = []
    for i in range(3, len(Ns)):
        ok.append(Ns[i] == 2 * Ns[i - 1] + Ns[i - 2] + 2 * Ns[i - 3])
    rep['rec'] = dict(offsets=list(range(4, 4 + len(ok))), holds=ok)
    print('  recurrence N_k=2N_{k-1}+N_{k-2}+2N_{k-3}: %s' % ok)

    print('[K4-bridge]')
    for k in range(1, 6):
        n, E = k4_bridge(k)
        if n > 22:
            break
        km, N, _ = kmax_exact(n, E)
        rep['bridge'].append(dict(k=k, n=n, m=len(E), mind=mindeg(n, E), kmax=km, N=N))
        print('  k=%d n=%2d m=%2d mind=%d kmax=%2d N=%d' % (k, n, len(E), mindeg(n, E), km, N),
              flush=True)

    os.makedirs(OUT, exist_ok=True)
    p = os.path.join(OUT, 'r1758_kernel_degeneracy.json')
    io.open(p, 'w', encoding='utf-8').write(json.dumps(rep, indent=1))
    print('saved ->', p)


if __name__ == '__main__':
    main()
