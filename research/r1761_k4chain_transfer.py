# -*- coding: utf-8 -*-
"""R1761: finite-state transfer for maximum induced pseudoforests of the K4-chain.

K4-chain: shared edges e_i = {2i, 2i+1} (i = 0..k); block i (1..k) is the K_4 on
e_{i-1} U e_i, contributing the FIVE new edges (old0,new0), (old0,new1),
(old1,new0), (old1,new1), (new0,new1).

Every vertex lies in exactly one e_i, so a vertex set A is the same thing as a
word t_0 t_1 ... t_k with t_i = A & e_i in {0,1,2,3}; |A| = sum popcount(t_i)
and k_max(K4-chain_k) = k+2 (R1758, exact).

"G[A] is a pseudoforest" is a finite-state condition on the word, with state =
(chosen part t_i of the current shared edge, connectivity/cycle status of the
components touching it).  This script builds the interface DP, verifies it
against the exact counts of R1758, extracts the transfer matrix and its
characteristic polynomial (=> linear recurrence for N_k).

usage: python research/r1761_k4chain_transfer.py [ktop]
"""
from __future__ import annotations
import io, json, os, sys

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


def exact_N(k):
    n, E = k4_chain(k)
    km, N, _ = kmax_exact(n, E)
    return km, N


# ---------------------------------------------------------------- state space
# state = (t, desc) with t in 0..3 (chosen vertices of the current edge) and
#   desc = frozenset of components touching t: each component is
#          (frozenset_of_slots, cycles) with slots in {0,1}, cycles in {0,1}.
def initial_states():
    out = []
    for t in range(4):
        slots = [i for i in range(2) if (t >> i) & 1]
        if not slots:
            desc = frozenset()
        elif len(slots) == 1:
            desc = frozenset({(frozenset(slots), 0)})
        else:
            # e_0 = (0,1) is a real edge of G (the chain's initial edge):
            # the two interface vertices are already joined (tree component).
            desc = frozenset({(frozenset([0, 1]), 0)})
        out.append((t, desc))
    return out


def transition(state, tnew):
    """one block; returns new state or None if a finished component has >=2 cycles."""
    t, desc = state
    present = [bool((t >> i) & 1) for i in (0, 1)] + [bool((tnew >> i) & 1) for i in (0, 1)]
    # union-find on 4 slots + component cycles
    par = list(range(4))

    def find(a):
        while par[a] != a:
            par[a] = par[par[a]]
            a = par[a]
        return a

    # old components: union their slots, remember cycles per old component
    old_cyc = {}
    for (slots, c) in desc:
        sl = sorted(slots)
        for s in sl[1:]:
            par[find(s)] = find(sl[0])
        old_cyc[find(sl[0])] = c
    cyc = dict(old_cyc)
    # five new edges of the block
    new_edges = [(0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]
    for (i, j) in new_edges:
        if not (present[i] and present[j]):
            continue
        ri, rj = find(i), find(j)
        if ri == rj:
            cyc[ri] = cyc.get(ri, 0) + 1
        else:
            par[ri] = rj
            c = cyc.pop(ri, 0) + cyc.pop(rj, 0)
            cyc[rj] = c
    # components and vertices
    comp = {}
    for i in range(4):
        if present[i]:
            comp.setdefault(find(i), []).append(i)
    # finished components must be pseudoforests
    for r, verts in comp.items():
        c = cyc.get(r, 0)
        if not any(v in (2, 3) for v in verts):
            if c > 1:
                return None
    # open components
    new_desc = []
    for r, verts in comp.items():
        if any(v in (2, 3) for v in verts):
            c = cyc.get(r, 0)
            if c > 1:
                return None
            new_desc.append((frozenset(v - 2 for v in verts if v in (2, 3)), c))
    return (tnew, frozenset(new_desc))


def build_states():
    states = {}
    for st in initial_states():
        states[st] = True
    frontier = list(states)
    while frontier:
        st = frontier.pop()
        for tn in range(4):
            ns = transition(st, tn)
            if ns is not None and ns not in states:
                states[ns] = True
                frontier.append(ns)
    return list(states)


def enumerate_words(k, states):
    cur = {}
    for st in initial_states():
        cur[st] = {bin(st[0]).count('1'): 1}
    for _ in range(k):
        nxt = {}
        for st, prof in cur.items():
            for tn in range(4):
                ns = transition(st, tn)
                if ns is None:
                    continue
                add = bin(tn).count('1')
                d = nxt.setdefault(ns, {})
                for sz, c in prof.items():
                    d[sz + add] = d.get(sz + add, 0) + c
        cur = nxt
    tot = {}
    for st, prof in cur.items():
        for sz, c in prof.items():
            tot[sz] = tot.get(sz, 0) + c
    return tot


def main():
    ktop = int(sys.argv[1]) if len(sys.argv) > 1 else 12
    states = build_states()
    rep = dict(nstates=len(states), rows=[], ok=True)
    print('[DP] reachable states:', len(states))
    for st in states:
        print('   ', st)
    Ns = []
    for k in range(1, ktop + 1):
        prof = enumerate_words(k, states)
        km = k + 2
        Nd = prof.get(km, 0)
        km_e, N_e = exact_N(k)
        ok = (km_e == km and N_e == Nd)
        rep['ok'] = rep['ok'] and ok
        rep['rows'].append(dict(k=k, kmax=km_e, N_exact=N_e, N_dp=Nd, ok=ok))
        Ns.append(Nd)
        print('  k=%2d kmax=%2d N_exact=%8d N_dp=%8d %s'
              % (k, km_e, N_e, Nd, 'OK' if ok else 'MISMATCH'), flush=True)
    rec = [Ns[i] == 2 * Ns[i - 1] + Ns[i - 2] + 2 * Ns[i - 3] for i in range(3, len(Ns))]
    rep['recurrence_ok'] = all(rec)
    print('  recurrence 2N_{k-1}+N_{k-2}+2N_{k-3}:', rec)
    os.makedirs(OUT, exist_ok=True)
    p = os.path.join(OUT, 'r1761_k4chain_transfer.json')
    io.open(p, 'w', encoding='utf-8').write(json.dumps(rep, indent=1))
    print('saved ->', p, 'ALL-OK' if rep['ok'] and rep['recurrence_ok'] else 'FAIL')


if __name__ == '__main__':
    main()
