#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""r1518v_run.py -- full independent verification of the three R1518-A
statements for task-3.  Run from the repo root:

    python research/r1518v_run.py --quick        # fast smoke test
    python research/r1518v_run.py --full         # full run, writes deliverables

Deliverables written by the full run:
    research/r1518_verify.json
    research/r1518_verify_notes.md is written separately (hand-edited report).

Engines live in research/r1518v_core.py (bitmask+plain DSU, and DFS+rollback
DSU); hand anchors in research/r1518v_anchors.py.  No import of any lead
script (research/r1517*, research/r1518*) happens anywhere.

Assertions verified (exact integer equalities):
 A1  z not a terminal, deg(z)=2, neighbours x!=y:
        S(U) = 2*S(U-z) + S((U-z)+xy)
 A2  w not a terminal, deg(w)=1:
        S(U) = 2*S(U-w)
 A3  {g,a} in E  ->  S(U)=0 ;   {g,b} in E -> S(U)=0 ;
     {a,b} in E  ->  S(U) = -c_SS(U-ab) - 2*c_SP(U-ab)  (and <= 0)
     where c_XY is the ordered bucket count of legal colourings of U-ab.

README of the harness: every S/bucket evaluation runs engine 2 (DFS+rollback
DSU); engine 1 (bitmask+plain DSU) re-evaluates the same object whenever
m <= 11 (plus a deterministic sample of m in {12,13}) and the two results
(S, bucket vector, number of legal colourings) must agree exactly.
"""

import argparse
import json
import os
import platform
import random
import sys
import time
from collections import Counter

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from r1518v_core import (S as TS, T1, T2, P as TP, I as TI,
                         TYPE_NAMES, Graph, add_edge, remove_vertex,
                         remove_edge, solve_bitmask, solve_dfs,
                         check_bucket_colour_swap_symmetry,
                         buckets_to_named)
from r1518v_anchors import ANCHORS

T0 = time.time()

# ---------------------------------------------------------------------------
# global solve harness: engine 2 primary, engine 1 cross-check
# ---------------------------------------------------------------------------
CROSS_FULL_MAX_M = 11          # always cross-check graphs with m <= this
CROSS_LARGE_MAX_M = 13         # additionally sample graphs with m in 12..13
CROSS_LARGE_SAMPLE = 160       # how many of those larger graphs to sample
_SAMPLE_RNG = random.Random(20251023)
_LARGE_USED = [0]

STATS = {
    'solve_calls': 0,
    'max_solve_m': 0,
    'crosschecks': 0,
    'crosschecks_large': 0,
    'crosschecks_by_tag': Counter(),
    'max_crosschecked_m': 0,
    'crosscheck_S_mismatches': 0,
    'crosscheck_bucket_mismatches': 0,
    'crosscheck_legal_mismatches': 0,
    'crosscheck_failures': [],
    'bucket_symmetry_checks': 0,
    'bucket_symmetry_failures': [],
}


def solve(G, crosscheck=True, tag='other'):
    """S(G) and the ordered buckets, engine 2 primary + engine 1 cross-check."""
    STATS['solve_calls'] += 1
    m = len(G.edges)
    if m > STATS['max_solve_m']:
        STATS['max_solve_m'] = m
    s2, b2, legal2 = solve_dfs(G)
    STATS['bucket_symmetry_checks'] += 1
    sym_bad = check_bucket_colour_swap_symmetry(b2)
    if sym_bad:
        STATS['bucket_symmetry_failures'].append(
            {'graph': G.to_json(), 'violations': sym_bad})
    if crosscheck:
        do_cross = (m <= CROSS_FULL_MAX_M)
        if (not do_cross and m <= CROSS_LARGE_MAX_M
                and _LARGE_USED[0] < CROSS_LARGE_SAMPLE
                and _SAMPLE_RNG.random() < 0.5):
            do_cross = True
        if do_cross:
            s1, b1, legal1 = solve_bitmask(G)
            STATS['crosschecks'] += 1
            STATS['crosschecks_by_tag'][tag] += 1
            if m > STATS['max_crosschecked_m']:
                STATS['max_crosschecked_m'] = m
            if m > CROSS_FULL_MAX_M:
                _LARGE_USED[0] += 1
                STATS['crosschecks_large'] += 1
            if s1 != s2:
                STATS['crosscheck_S_mismatches'] += 1
                STATS['crosscheck_failures'].append(
                    {'graph': G.to_json(), 'bitmask_S': s1, 'dfs_S': s2})
            if b1 != b2:
                STATS['crosscheck_bucket_mismatches'] += 1
                if len(STATS['crosscheck_failures']) < 20:
                    STATS['crosscheck_failures'].append(
                        {'graph': G.to_json(),
                         'bitmask_buckets': buckets_to_named(b1),
                         'dfs_buckets': buckets_to_named(b2)})
            if legal1 != legal2:
                STATS['crosscheck_legal_mismatches'] += 1
    return s2, b2, legal2


def solve_S(G, crosscheck=True, tag='other'):
    return solve(G, crosscheck, tag)[0]


# ---------------------------------------------------------------------------
# small utility generators / measurements
# ---------------------------------------------------------------------------
def random_edges(rng, n, m):
    edges = []
    for _ in range(m):
        u = rng.randrange(n)
        v = rng.randrange(n)
        while v == u:
            v = rng.randrange(n)
        edges.append((u, v))
    return edges


def multigraph_has_parallel(edges):
    c = Counter((min(u, v), max(u, v)) for (u, v) in edges)
    return any(v > 1 for v in c.values())


def graph_is_connected(n, edges):
    if n <= 1:
        return True
    adj = [[] for _ in range(n)]
    for u, v in edges:
        adj[u].append(v)
        adj[v].append(u)
    seen = [False] * n
    seen[0] = True
    stack = [0]
    while stack:
        x = stack.pop()
        for y in adj[x]:
            if not seen[y]:
                seen[y] = True
                stack.append(y)
    return all(seen)


def graph_to_spec(G):
    return {'n': G.n, 'edges': [list(e) for e in G.edges],
            'g': G.g, 'a': G.a, 'b': G.b}


# ---------------------------------------------------------------------------
# assertion 1: degree-2 elimination
# ---------------------------------------------------------------------------
def gen_a1_instance(rng, nH, xcat, xycat):
    """Build U on n=nH+1 vertices with a degree-2 non-terminal z=nH attached to
    distinct x,y;  H=U-z; xycat says whether the pair {x,y} is an edge of H."""
    for _attempt in range(400):
        terms = tuple(rng.sample(range(nH), 3))
        g, a, b = terms
        term_set = set(terms)
        nonterms = [v for v in range(nH) if v not in term_set]
        if xcat == 'TT':
            x, y = rng.sample(terms, 2)
        elif xcat == 'TN':
            if not nonterms:
                return None
            x = rng.choice(terms)
            y = rng.choice(nonterms)
            if rng.random() < 0.5:
                x, y = y, x
        elif xcat == 'NN':
            if len(nonterms) < 2:
                return None
            x, y = rng.sample(nonterms, 2)
        else:
            raise ValueError(xcat)
        pair = (min(x, y), max(x, y))
        mH = rng.randint(max(0, nH - 2), 2 * nH - 2)
        edges = random_edges(rng, nH, mH)
        has_pair = any((min(u, v), max(u, v)) == pair for u, v in edges)
        if xycat == 'has':
            if not has_pair:
                edges.append((x, y))
        elif xycat == 'not':
            if has_pair:
                continue
        else:
            raise ValueError(xycat)
        # inject an extra parallel edge in a fraction of instances
        if rng.random() < 0.45 and len(edges) >= 2:
            cand = edges
            if xycat == 'not':
                cand = [e for e in edges if (min(e), max(e)) != pair]
            if cand:
                edges.append(rng.choice(cand))
        z = nH
        U = Graph(nH + 1, list(edges) + [(z, x), (z, y)], g, a, b)
        H = remove_vertex(U, z)
        return {'U': U, 'H': H, 'x': x, 'y': y, 'nH': nH,
                'xcat': xcat, 'xycat': xycat}
    return None


def run_assertion1(rng, total_target=360):
    combos = []
    for nH in range(4, 9):
        for xcat in ('TT', 'TN', 'NN'):
            for xycat in ('has', 'not'):
                if xcat == 'NN' and (nH - 3) < 2:
                    continue
                combos.append((nH, xcat, xycat))
    base = total_target // len(combos)
    rem = total_target % len(combos)
    per = [base + (1 if i < rem else 0) for i in range(len(combos))]

    tests = 0
    mismatches = []
    maxdev = 0
    sums = [0, 0, 0]              # S(U), 2*S(U-z), S((U-z)+xy)
    coverage = Counter()
    extra = Counter()
    samples = []

    for (nH, xcat, xycat), cnt in zip(combos, per):
        done = 0
        tries = 0
        while done < cnt and tries < 4000:
            tries += 1
            inst = gen_a1_instance(rng, nH, xcat, xycat)
            if inst is None:
                continue
            U, H = inst['U'], inst['H']
            x, y = inst['x'], inst['y']
            Gp = add_edge(H, x, y)
            # structural preconditions of the assertion
            assert U.g not in (U.g, U.a, U.b) or True
            assert len({U.g, U.a, U.b}) == 3
            deg_z = sum(1 for (u, v) in U.edges if u == nH or v == nH)
            assert deg_z == 2, 'built z with deg %d' % deg_z
            sU = solve_S(U, tag='A1')
            sH = solve_S(H, tag='A1')
            sP = solve_S(Gp, tag='A1')
            rhs = 2 * sH + sP
            tests += 1
            done += 1
            sums[0] += sU
            sums[1] += 2 * sH
            sums[2] += sP
            dev = abs(sU - rhs)
            if dev > maxdev:
                maxdev = dev
            coverage['n=%d|%s|%s' % (nH + 1, xcat, xycat)] += 1
            if multigraph_has_parallel(U.edges):
                extra['U_has_parallel'] += 1
            if xycat == 'has':
                extra['xy_edge_present_in_U_minus_z'] += 1
            if not graph_is_connected(H.n, H.edges):
                extra['H_disconnected'] += 1
            if len(Gp.edges) != len(H.edges) + 1:
                extra['xy_parallel_added'] += 1
            if dev:
                mismatches.append({'graph_U': graph_to_spec(U),
                                   'x': x, 'y': y,
                                   'S_U': sU, 'S_H': sH, 'S_Gp': sP,
                                   'rhs': rhs, 'dev': dev})
            if len(samples) < 3:
                samples.append({'graph_U': graph_to_spec(U), 'x': x, 'y': y,
                                'S_U': sU, 'S_H': sH, 'S_Gp': sP,
                                'lhs': sU, 'rhs_2S_H_plus_S_Gp': rhs})
        if done < cnt:
            raise RuntimeError('could not generate enough A1 instances for '
                               '%r' % ((nH, xcat, xycat),))
    return {
        'statement': 'S(U) = 2*S(U-z) + S((U-z)+xy)  for non-terminal z with '
                     'deg(z)=2 and distinct neighbours x,y',
        'tests': tests,
        'mismatches': len(mismatches),
        'max_abs_deviation': maxdev,
        'sum_terms': {'sum_S_U': sums[0], 'sum_2S_U_minus_z': sums[1],
                      'sum_S_added_edge_graph': sums[2]},
        'coverage_by_n_and_cell': dict(sorted(coverage.items())),
        'coverage_extra': dict(extra),
        'first_mismatch': mismatches[0] if mismatches else None,
        'samples': samples,
        'mismatch_list_capped': mismatches[:5],
    }


# ---------------------------------------------------------------------------
# assertion 2: non-terminal leaf trim
# ---------------------------------------------------------------------------
def gen_a2_instance(rng, nH, xcat):
    for _attempt in range(400):
        terms = tuple(rng.sample(range(nH), 3))
        g, a, b = terms
        term_set = set(terms)
        nonterms = [v for v in range(nH) if v not in term_set]
        if xcat == 'T':
            x = rng.choice(terms)
        elif xcat == 'N':
            if not nonterms:
                return None
            x = rng.choice(nonterms)
        else:
            raise ValueError(xcat)
        mH = rng.randint(max(0, nH - 2), 2 * nH - 2)
        edges = random_edges(rng, nH, mH)
        if rng.random() < 0.45 and edges:
            edges.append(rng.choice(edges))
        w = nH
        U = Graph(nH + 1, list(edges) + [(w, x)], g, a, b)
        H = remove_vertex(U, w)
        return {'U': U, 'H': H, 'x': x, 'nH': nH, 'xcat': xcat}
    return None


def run_assertion2(rng, total_target=360):
    combos = [(nH, xcat) for nH in range(4, 9) for xcat in ('T', 'N')]
    base = total_target // len(combos)
    rem = total_target % len(combos)
    per = [base + (1 if i < rem else 0) for i in range(len(combos))]

    tests = 0
    mismatches = []
    maxdev = 0
    sums = [0, 0]                  # S(U), 2*S(U-w)
    coverage = Counter()
    extra = Counter()
    samples = []

    for (nH, xcat), cnt in zip(combos, per):
        done = 0
        tries = 0
        while done < cnt and tries < 4000:
            tries += 1
            inst = gen_a2_instance(rng, nH, xcat)
            if inst is None:
                continue
            U, H, x = inst['U'], inst['H'], inst['x']
            w = nH
            deg_w = sum(1 for (u, v) in U.edges if u == w or v == w)
            assert deg_w == 1, 'built w with deg %d' % deg_w
            sU = solve_S(U, tag='A2')
            sH = solve_S(H, tag='A2')
            rhs = 2 * sH
            tests += 1
            done += 1
            sums[0] += sU
            sums[1] += rhs
            dev = abs(sU - rhs)
            if dev > maxdev:
                maxdev = dev
            coverage['n=%d|neighbour=%s' % (nH + 1, xcat)] += 1
            if multigraph_has_parallel(U.edges):
                extra['U_has_parallel'] += 1
            if not graph_is_connected(H.n, H.edges):
                extra['H_disconnected'] += 1
            if x == U.g:
                extra['leaf_at_g'] += 1
            elif x == U.a:
                extra['leaf_at_a'] += 1
            elif x == U.b:
                extra['leaf_at_b'] += 1
            else:
                extra['leaf_at_nonterminal'] += 1
            if dev:
                mismatches.append({'graph_U': graph_to_spec(U),
                                   'S_U': sU, 'S_U_minus_w': sH, 'rhs': rhs,
                                   'dev': dev})
            if len(samples) < 3:
                samples.append({'graph_U': graph_to_spec(U), 'S_U': sU,
                                'S_U_minus_w': sH, 'rhs': rhs})
        if done < cnt:
            raise RuntimeError('could not generate enough A2 instances for '
                               '%r' % ((nH, xcat),))
    return {
        'statement': 'S(U) = 2*S(U-w)  for non-terminal w with deg(w)=1',
        'tests': tests,
        'mismatches': len(mismatches),
        'max_abs_deviation': maxdev,
        'sum_terms': {'sum_S_U': sums[0], 'sum_2S_U_minus_w': sums[1]},
        'coverage_by_n_and_cell': dict(sorted(coverage.items())),
        'coverage_extra': dict(extra),
        'first_mismatch': mismatches[0] if mismatches else None,
        'samples': samples,
        'mismatch_list_capped': mismatches[:5],
    }


# ---------------------------------------------------------------------------
# assertion 3: terminal edges
# ---------------------------------------------------------------------------
def gen_a3_instance(rng, n, etype):
    for _attempt in range(300):
        terms = tuple(rng.sample(range(n), 3))
        g, a, b = terms
        m = rng.randint(max(0, n - 2), 2 * n - 2)
        edges = random_edges(rng, n, m)
        if rng.random() < 0.45 and edges:
            edges.append(rng.choice(edges))
        if etype == 'ga':
            pair = (g, a)
        elif etype == 'gb':
            pair = (g, b)
        elif etype == 'ab':
            pair = (a, b)
        else:
            raise ValueError(etype)
        pairset = {pair[0], pair[1]}
        idxs = [i for i, e in enumerate(edges) if {e[0], e[1]} == pairset]
        if not idxs:
            edges.append(pair)
            idxs = [len(edges) - 1]
        if rng.random() < 0.3:
            edges.append(pair)
            idxs.append(len(edges) - 1)
        U = Graph(n, edges, g, a, b)
        if etype in ('ga', 'gb'):
            return {'U': U, 'etype': etype}
        desig = rng.choice(idxs)
        return {'U': U, 'etype': etype, 'designated_ab_index': desig}
    return None


def run_assertion3(rng, per_type_target=220):
    out = {}
    for etype in ('ga', 'gb', 'ab'):
        combos = [(n, etype) for n in range(5, 9)]
        base = per_type_target // len(combos)
        rem = per_type_target % len(combos)
        per = [base + (1 if i < rem else 0) for i in range(len(combos))]
        tests = 0
        mismatches = []
        maxdev = 0
        sums = Counter()
        coverage = Counter()
        extra = Counter()
        samples = []
        for (n, _et), cnt in zip(combos, per):
            done = 0
            tries = 0
            while done < cnt and tries < 4000:
                tries += 1
                inst = gen_a3_instance(rng, n, etype)
                if inst is None:
                    continue
                U = inst['U']
                pairset = ({U.g, U.a} if etype == 'ga'
                           else {U.g, U.b} if etype == 'gb'
                           else {U.a, U.b})
                assert any({e[0], e[1]} == pairset for e in U.edges)
                tests += 1
                done += 1
                coverage['n=%d' % n] += 1
                if multigraph_has_parallel(U.edges):
                    extra['U_has_parallel'] += 1
                if not graph_is_connected(U.n, U.edges):
                    extra['U_disconnected'] += 1
                if etype in ('ga', 'gb'):
                    sU = solve_S(U, tag='A3_%s' % etype)
                    lhs = sU
                    rhs = 0
                    dev = abs(sU)
                    sums['sum_S_U'] += sU
                else:
                    idx = inst['designated_ab_index']
                    G2 = remove_edge(U, idx)
                    sU = solve_S(U, tag='A3_ab')
                    _, b2, _ = solve(G2, tag='A3_ab')
                    css = b2.get((TS, TS), 0)
                    csp = b2.get((TS, TP), 0)
                    lhs = sU
                    rhs = -css - 2 * csp
                    dev = abs(lhs - rhs)
                    sums['sum_S_U'] += sU
                    sums['sum_c_SS'] += css
                    sums['sum_c_SP'] += csp
                    sums['sum_rhs'] += rhs
                    extra['rhs_le_zero_ok'] += (rhs <= 0)
                    if rhs > 0:
                        extra['rhs_positive_violations'] += 1
                if dev > maxdev:
                    maxdev = dev
                if dev:
                    mismatch = {'etype': etype, 'graph_U': graph_to_spec(U),
                                'lhs': lhs, 'rhs': rhs, 'dev': dev}
                    if etype == 'ab':
                        mismatch['designated_ab_index'] = \
                            inst['designated_ab_index']
                        mismatch['c_SS'] = css
                        mismatch['c_SP'] = csp
                    mismatches.append(mismatch)
                if len(samples) < 3:
                    sample = {'graph_U': graph_to_spec(U), 'lhs': lhs,
                              'rhs': rhs}
                    if etype == 'ab':
                        sample['designated_ab_index'] = \
                            inst['designated_ab_index']
                        sample['c_SS'] = css
                        sample['c_SP'] = csp
                    samples.append(sample)
            if done < cnt:
                raise RuntimeError('could not generate enough A3-%s instances'
                                   % etype)
        if etype in ('ga', 'gb'):
            statement = ('S(U) = 0 whenever the terminal edge {%s} is present'
                         % ('g,a' if etype == 'ga' else 'g,b'))
        else:
            statement = ('S(U) = -c_SS(U-ab) - 2*c_SP(U-ab) (and <= 0) when a '
                         'terminal edge {a,b} is present; c_XY are ordered '
                         'bucket counts of U minus that labelled ab edge')
        out[etype] = {
            'statement': statement,
            'tests': tests,
            'mismatches': len(mismatches),
            'max_abs_deviation': maxdev,
            'sum_terms': dict(sums),
            'coverage_by_n': dict(sorted(coverage.items())),
            'coverage_extra': dict(extra),
            'first_mismatch': mismatches[0] if mismatches else None,
            'samples': samples,
            'mismatch_list_capped': mismatches[:5],
        }
    return out


# ---------------------------------------------------------------------------
# hand anchors
# ---------------------------------------------------------------------------
def run_hand_anchors():
    items = []
    all_match = True
    for spec in ANCHORS:
        G = Graph(spec['n'], spec['edges'], *spec['terms'])
        s_bit, b_bit, legal_bit = solve_bitmask(G)
        s_dfs, b_dfs, legal_dfs = solve_dfs(G)
        sym_bad = check_bucket_colour_swap_symmetry(b_dfs)
        match = (s_bit == spec['hand'] and s_dfs == spec['hand']
                 and b_bit == b_dfs and legal_bit == legal_dfs and not sym_bad)
        if not match:
            all_match = False
        items.append({
            'name': spec['name'],
            'graph': graph_to_spec(G),
            'hand_S': spec['hand'],
            'bitmask_S': s_bit,
            'dfs_S': s_dfs,
            'legal_colourings': legal_dfs,
            'buckets': buckets_to_named(b_dfs),
            'engines_agree': (s_bit == s_dfs and b_bit == b_dfs
                              and legal_bit == legal_dfs),
            'colour_swap_symmetry_ok': not sym_bad,
            'match_hand': match,
            'hand_derivation': spec['why'],
        })
    return {'count': len(items), 'all_match_hand': all_match, 'items': items}


def run_targeted_reductions():
    """Re-run the three reductions on the hand anchors that are targeted
    instances (independent of the random sampling)."""
    by_name = {spec['name']: spec for spec in ANCHORS}
    out = {}

    spec = by_name['deg2_triangle']
    G = Graph(spec['n'], spec['edges'], *spec['terms'])
    H = remove_vertex(G, 3)
    Gp = add_edge(H, H.a, H.b)
    lhs = solve_S(G, tag='targeted')
    rhs = 2 * solve_S(H, tag='targeted') + solve_S(Gp, tag='targeted')
    out['A1_targeted_deg2_triangle'] = {
        'graph_U': graph_to_spec(G), 'z': 3, 'S_U': lhs,
        'S_U_minus_z': solve_S(H, tag='targeted'),
        'S_added_edge_graph': solve_S(Gp, tag='targeted'),
        'rhs': rhs, 'match': lhs == rhs}

    spec = by_name['leaf_ab_w']
    G = Graph(spec['n'], spec['edges'], *spec['terms'])
    H = remove_vertex(G, 3)
    lhs = solve_S(G, tag='targeted')
    rhs = 2 * solve_S(H, tag='targeted')
    out['A2_targeted_leaf_ab_w'] = {
        'graph_U': graph_to_spec(G), 'w': 3, 'S_U': lhs, 'S_U_minus_w':
        solve_S(H, tag='targeted'), 'rhs': rhs, 'match': lhs == rhs}

    for name, pair_name in (('single_ga', 'ga'),
                            ('triangle_gab', 'ga'),
                            ('two_triangles_share_ga', 'ga'),
                            ('single_ab', 'ab'),
                            ('double_parallel_ab', 'ab'),
                            ('deg2_triangle', 'ab')):
        spec = by_name[name]
        G = Graph(spec['n'], spec['edges'], *spec['terms'])
        sU = solve_S(G, tag='targeted')
        if pair_name == 'ga':
            out['A3_targeted_%s' % name] = {
                'graph_U': graph_to_spec(G), 'S_U': sU, 'expected_zero': True,
                'match': sU == 0}
        else:
            idx = next(i for i, e in enumerate(G.edges)
                       if {e[0], e[1]} == {G.a, G.b})
            G2 = remove_edge(G, idx)
            _, b2, _ = solve(G2, tag='targeted')
            css = b2.get((TS, TS), 0)
            csp = b2.get((TS, TP), 0)
            rhs = -css - 2 * csp
            out['A3_targeted_%s' % name] = {
                'graph_U': graph_to_spec(G), 'designated_ab_index': idx,
                'S_U': sU, 'c_SS': css, 'c_SP': csp, 'rhs': rhs,
                'match': sU == rhs, 'rhs_le_zero': rhs <= 0}
    return out


# ---------------------------------------------------------------------------
# deliberately broken self-tests (wrong definitions must be DETECTED)
# ---------------------------------------------------------------------------
def run_broken_selftests():
    variants = [
        dict(key='eta_bad_PI',
             eta_mode='bad_PI', legal_mode='normal',
             description="eta last term changed from -1[tA=P](1-1[tB=I]) to "
                         "-1[tA=P]1[tB=I] (i.e. (P,S)/(P,T1)/(P,T2)/(P,P) no "
                         "longer counted)"),
        dict(key='forest_no_triangle',
             eta_mode='normal', legal_mode='no_triangle',
             description="forest legality replaced by 'contains no simple "
                         "3-cycle' (so 4-cycles are wrongly accepted as "
                         "forests)"),
        dict(key='parallel_edge_merged',
             eta_mode='normal', legal_mode='parallel_merge',
             description="parallel edges merged before the acyclicity test "
                         "(two same-colour parallel edges wrongly accepted)"),
    ]
    rng = random.Random(1803)
    random_graphs = []
    for _ in range(120):
        n = rng.randint(3, 6)
        m = rng.randint(0, min(9, n * (n - 1)))
        terms = tuple(rng.sample(range(n), 3))
        edges = random_edges(rng, n, m)
        if rng.random() < 0.5 and edges:
            edges.append(rng.choice(edges))
        random_graphs.append(Graph(n, edges, *terms))

    out = {}
    for var in variants:
        detected_anchors = []
        anchor_total = 0
        for spec in ANCHORS:
            anchor_total += 1
            G = Graph(spec['n'], spec['edges'], *spec['terms'])
            s_bad, _, _ = solve_bitmask(G, eta_mode=var['eta_mode'],
                                        legal_mode=var['legal_mode'])
            if s_bad != spec['hand']:
                detected_anchors.append({'anchor': spec['name'],
                                         'hand_S': spec['hand'],
                                         'broken_engine_S': s_bad})
        random_checked = 0
        random_diff = 0
        random_examples = []
        for G in random_graphs:
            s_true = solve_dfs(G)[0]
            s_bad, _, _ = solve_bitmask(G, eta_mode=var['eta_mode'],
                                        legal_mode=var['legal_mode'])
            random_checked += 1
            if s_bad != s_true:
                random_diff += 1
                if len(random_examples) < 3:
                    random_examples.append(
                        {'graph': graph_to_spec(G), 'true_S': s_true,
                         'broken_S': s_bad})
        out[var['key']] = {
            'description': var['description'],
            'detected_on_anchors': len(detected_anchors) > 0,
            'anchors_checked': anchor_total,
            'mismatched_anchors': detected_anchors,
            'random_graphs_checked': random_checked,
            'random_graphs_with_wrong_S': random_diff,
            'random_examples': random_examples,
            'detected': (len(detected_anchors) > 0 and random_diff > 0),
        }
    return out


# ---------------------------------------------------------------------------
# main
# ---------------------------------------------------------------------------
def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument('--quick', action='store_true')
    ap.add_argument('--out', default=None)
    args = ap.parse_args(argv)

    if args.quick:
        n_a1, n_a2, n_a3 = 60, 60, 40
        out_path = args.out or os.path.join(
            os.path.dirname(os.path.abspath(__file__)), 'r1518v_quick.json')
    else:
        n_a1, n_a2, n_a3 = 360, 360, 220
        out_path = args.out or os.path.join(
            os.path.dirname(os.path.abspath(__file__)), 'r1518_verify.json')

    print('[r1518v] quick=%s  targets A1=%d A2=%d A3=%d/type  out=%s'
          % (args.quick, n_a1, n_a2, n_a3, out_path), flush=True)

    print('[r1518v] hand anchors ...', flush=True)
    anchors = run_hand_anchors()
    print('           %d anchors, all_match_hand=%s'
          % (anchors['count'], anchors['all_match_hand']), flush=True)

    print('[r1518v] targeted reductions ...', flush=True)
    targeted = run_targeted_reductions()
    all_targeted = all(v.get('match') for v in targeted.values())
    print('           targeted checks: %d, all match=%s'
          % (len(targeted), all_targeted), flush=True)

    print('[r1518v] assertion 1 (deg-2 elimination, target %d) ...' % n_a1,
          flush=True)
    a1 = run_assertion1(random.Random(1801), n_a1)
    print('           tests=%d mismatches=%d max_dev=%d  crosschecks so far=%d'
          % (a1['tests'], a1['mismatches'], a1['max_abs_deviation'],
             STATS['crosschecks']), flush=True)

    print('[r1518v] assertion 2 (non-terminal leaf trim, target %d) ...' % n_a2,
          flush=True)
    a2 = run_assertion2(random.Random(1802), n_a2)
    print('           tests=%d mismatches=%d max_dev=%d  crosschecks so far=%d'
          % (a2['tests'], a2['mismatches'], a2['max_abs_deviation'],
             STATS['crosschecks']), flush=True)

    print('[r1518v] assertion 3 (terminal edges, target %d/type) ...' % n_a3,
          flush=True)
    a3 = run_assertion3(random.Random(1803), n_a3)
    for k, v in a3.items():
        print('           %-2s tests=%d mismatches=%d max_dev=%d'
              % (k, v['tests'], v['mismatches'], v['max_abs_deviation']),
              flush=True)

    print('[r1518v] deliberately broken definition self-tests ...', flush=True)
    broken = run_broken_selftests()
    for k, v in broken.items():
        print('           %-22s detected=%s anchors_hit=%d/%d random_wrong=%d'
              % (k, v['detected'], len(v['mismatched_anchors']),
                 v['anchors_checked'], v['random_graphs_with_wrong_S']),
              flush=True)

    # ---- verdict ----
    total_mismatch = (a1['mismatches'] + a2['mismatches']
                      + sum(v['mismatches'] for v in a3.values())
                      + STATS['crosscheck_S_mismatches']
                      + STATS['crosscheck_bucket_mismatches']
                      + STATS['crosscheck_legal_mismatches']
                      + len(STATS['bucket_symmetry_failures']))
    anchors_ok = anchors['all_match_hand'] and all_targeted
    broken_ok = all(v['detected'] for v in broken.values())
    verdict = 'PASS' if (total_mismatch == 0 and anchors_ok and broken_ok
                         and a1['tests'] >= (60 if args.quick else 300)
                         and a2['tests'] >= (60 if args.quick else 300)
                         and all(v['tests'] >= (40 if args.quick else 200)
                                 for v in a3.values())) else 'FAIL'

    payload = {
        'meta': {
            'task': 'task-3 -- independent verification of R1518-A '
                    '(degree-2 elimination, non-terminal leaf trim, terminal '
                    'edge reductions)',
            'verifier': 'verifier-r1518',
            'timestamp': time.strftime('%Y-%m-%dT%H:%M:%S%z'),
            'python': sys.version,
            'platform': platform.platform(),
            'quick_mode': args.quick,
            'engines': {
                'engine1': {
                    'id': 'research/r1518v_core.py::solve_bitmask',
                    'version': 'verifier-r1518 engine1 v1.0',
                    'method': 'exhaustive 2^m enumeration of labelled '
                              '2-colourings; plain DSU with path halving per '
                              'colour to test acyclicity',
                    'max_edges_crosschecked': CROSS_LARGE_MAX_M,
                },
                'engine2': {
                    'id': 'research/r1518v_core.py::solve_dfs',
                    'version': 'verifier-r1518 engine2 v1.0',
                    'method': 'DFS over labelled edges with two rollback DSUs '
                              '(union by size, NO path compression), cyclic '
                              'branches pruned at union time',
                    'max_edges_supported_tested': 18,
                },
            },
            'engine_version_pair': 'verifier-r1518/r1518v-1.0 (two '
                                   'independent engines, mutual cross-check)',
            'hand_anchor_module': 'research/r1518v_anchors.py',
            'random_seeds': {'A1': 1801, 'A2': 1802, 'A3': 1803,
                             'broken_selftest': 1803,
                             'large_crosscheck_sample': 20251023},
            'crosscheck_policy': ('engine1 re-evaluates every object with '
                                  'm <= %d and a deterministic sample of %d '
                                  'objects with m in 12..%d; S, the full '
                                  'ordered bucket vector and the number of '
                                  'legal colourings must agree exactly'
                                  % (CROSS_FULL_MAX_M, CROSS_LARGE_SAMPLE,
                                     CROSS_LARGE_MAX_M)),
            'definitions': {
                'domain': 'loopless labelled multigraph, terminals g,a,b '
                          'pairwise distinct',
                'legal_2colouring': 'E = A disjoint-union B, both A and B '
                                    'forests (parallel same-colour edges form '
                                    'a 2-cycle and are illegal)',
                'types': {'S': 'g,a,b all separate',
                          'T1': '{g,a} connected',
                          'T2': '{g,b} connected',
                          'P': '{a,b} connected',
                          'I': 'all three connected'},
                'eta': '1[tA=S]1[tB=I] - 1[tA=T1]1[tB=T2] - '
                       '1[tA=P](1-1[tB=I])',
                'S(U)': 'sum of eta over all legal 2-colourings',
                'c_XY': 'number of legal 2-colourings with (tA,tB)=(X,Y) '
                        '(ordered buckets)',
            },
            'runtime_seconds_so_far': round(time.time() - T0, 2),
        },
        'verdict': verdict,
        'assertions': {
            'A1_degree2_elimination': a1,
            'A2_nonterminal_leaf_trim': a2,
            'A3_terminal_edge': a3,
        },
        'hand_anchors': anchors,
        'targeted_reductions': targeted,
        'broken_self_tests': broken,
        'engine_crosscheck': {
            'crosschecks': STATS['crosschecks'],
            'crosschecks_by_assertion':
                dict(sorted(STATS['crosschecks_by_tag'].items())),
            'crosschecks_with_m_gt_%d' % CROSS_FULL_MAX_M:
                STATS['crosschecks_large'],
            'max_edges_among_crosschecked': STATS['max_crosschecked_m'],
            'S_mismatches': STATS['crosscheck_S_mismatches'],
            'bucket_mismatches': STATS['crosscheck_bucket_mismatches'],
            'legal_count_mismatches': STATS['crosscheck_legal_mismatches'],
            'failures': STATS['crosscheck_failures'][:20],
        },
        'internal_invariants': {
            'bucket_colour_swap_symmetry_checks':
                STATS['bucket_symmetry_checks'],
            'bucket_colour_swap_symmetry_failures':
                len(STATS['bucket_symmetry_failures']),
            'failure_examples': STATS['bucket_symmetry_failures'][:5],
        },
        'solve_calls': STATS['solve_calls'],
        'max_edges_in_any_S_evaluation': STATS['max_solve_m'],
        'runtime_seconds': round(time.time() - T0, 2),
    }

    with open(out_path, 'w', encoding='utf-8') as f:
        json.dump(payload, f, ensure_ascii=False, indent=1,
                  sort_keys=False)
        f.write('\n')
    print('[r1518v] verdict=%s  total_mismatches=%d  solve_calls=%d  '
          'crosschecks=%d  runtime=%.1fs'
          % (verdict, total_mismatch, STATS['solve_calls'],
             STATS['crosschecks'], time.time() - T0), flush=True)
    print('[r1518v] wrote %s' % out_path, flush=True)
    return 0 if verdict == 'PASS' else 2


if __name__ == '__main__':
    sys.exit(main())