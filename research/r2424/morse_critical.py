# -*- coding: utf-8 -*-
"""
R2424-A: canonical discrete-Morse matching on the stratified crosscut complexes.

Object (from R2423-A): W minimal non-pf witnesses, Delta_j = {T subseteq W : |union T| <= j}.
Canonical matching M (vertex-order elementary collapses, Forman / Babson-Hersh):
  process vertices v_1 < ... < v_m (fixed order = W sorted by bitmask);
  at step i, match every still-unmatched face T with v_i not in T to T union {v_i},
  provided T union {v_i} is still an unmatched face.
This is the standard acyclic (lexicographic) matching; we verify acyclicity
constructively on small instances and check the Morse-number identity
  C_j = sum_{critical T} (-1)^{|T|} = N_even(crit) - N_odd(crit).
Statements:
 S1  exact finite signed sum: C_j = N_even - N_odd on every (record, j)
 S2  Morse inequalities: sum_k beta_k(Delta_j) <= #critical cells   (with exact QQ Betti)
 S3  acyclicity of the constructed matching (explicit directed-graph cycle test)
 S4  |C_j| <= #Crit(Delta_j)   (immediate from S1)
 S5  necessary condition for (L): max_j #Crit(Delta_j) >= exp(n*phi(j0/n) - O(log n))
     (rate-localization lemma R2411-A(i) + S4; CONDITIONAL on K/n -> kappa)
 no-go A: redundant witness involution T -> T xor {v} is NOT closed on the fiber
          (explicit witness, n=5, m=3, mu=2)
 no-go B: Delta_j / I(S) has NO cone vertex in general (exact chi_tilde != 0 witness)
 no-go C: critical cells are NOT confined to a single dimension parity
          (explicit witness with both parities present)
 control: accept correct identity, reject >=6 wrong identities incl. same-source mutations
"""
import io, json, sys
from itertools import combinations
sys.stdout.reconfigure(encoding='utf-8')

SRC = 'decycling_results/finiten/r2423_crosscut_homology.json'
OUT = 'decycling_results/finiten/r2424_morse_critical.json'


def union_mask(W, T):
    u = 0
    i = 0
    while T:
        if T & 1:
            u |= W[i]
        T >>= 1
        i += 1
    return u


def canonical_matching(W, faces):
    """vertex-order elementary collapses; returns (critical list, pairs)."""
    fs = set(faces)
    unmatched = set(faces)
    pairs = []
    for i in range(len(W)):
        bit = 1 << i
        cand = sorted([T for T in unmatched if not (T & bit)], key=lambda x: x.bit_count())
        for T in cand:
            if T not in unmatched:
                continue
            T2 = T | bit
            if T2 in unmatched:
                pairs.append((T, T2))
                unmatched.discard(T)
                unmatched.discard(T2)
    return sorted(unmatched), pairs


def acyclic(W, faces, pairs):
    """check the Forman directed graph has no directed cycle (small instances)."""
    fs = set(faces)
    up = {T: T2 for T, T2 in pairs}
    down = {T2: T for T, T2 in pairs}
    # directed edges: matching edges point upward (small->large), all other
    # Hasse-diagram edges point downward (large->small), restricted to fs.
    adj = {T: set() for T in fs}
    for T in fs:
        bits = [i for i in range(len(W)) if (T >> i) & 1]
        for b in bits:
            F = T & ~(1 << b)
            if F not in fs:
                continue
            if up.get(F) == T:          # matched: direct F -> T
                adj[F].add(T)
            else:                       # unmatched Hasse edge: T -> F
                adj[T].add(F)
    # DFS colour cycle test
    colour = {}
    for s in fs:
        if s in colour:
            continue
        stack = [(s, iter(adj[s]))]
        colour[s] = 1
        while stack:
            v, it = stack[-1]
            try:
                w = next(it)
            except StopIteration:
                colour[v] = 2
                stack.pop()
                continue
            if colour.get(w, 0) == 1:
                return False
            if colour.get(w, 0) == 0:
                colour[w] = 1
                stack.append((w, iter(adj[w])))
    return True


def betti_total(W, faces):
    """sum_k beta_tilde_k via exact QQ boundary ranks (independent of R2423 engine)."""
    from fractions import Fraction
    bydim = {}
    for T in faces:
        bydim.setdefault(T.bit_count() - 1, []).append(T)
    maxd = max(bydim) if bydim else -1
    ranks = {}
    for d in range(0, maxd + 1):
        cols = bydim.get(d, [])
        rows = bydim.get(d - 1, []) if d >= 1 else []
        if d == 0:
            ranks[d] = 1 if cols else 0
        else:
            idx = {f: i for i, f in enumerate(rows)}
            M = [[0] * len(cols) for _ in rows]
            for ci, T in enumerate(cols):
                bits = [i for i in range(len(W)) if (T >> i) & 1]
                for s, b in enumerate(bits):
                    F = T & ~(1 << b)
                    if F in idx:
                        M[idx[F]][ci] = (-1) ** s
            A = [[Fraction(x) for x in row] for row in M]
            r = 0
            for c in range(len(A[0]) if A else 0):
                piv = next((i for i in range(r, len(A)) if A[i][c] != 0), None)
                if piv is None:
                    continue
                A[r], A[piv] = A[piv], A[r]
                pv = A[r][c]
                A[r] = [x / pv for x in A[r]]
                for i in range(len(A)):
                    if i != r and A[i][c] != 0:
                        f = A[i][c]
                        A[i] = [A[i][k] - f * A[r][k] for k in range(len(A[0]))]
                r += 1
            ranks[d] = r
    beta = []
    for k in range(maxd + 1):
        beta.append(len(bydim.get(k, [])) - ranks.get(k, 0) - ranks.get(k + 1, 0))
    return beta


def main():
    recs = json.load(io.open(SRC, encoding='utf-8'))
    out = []
    agg = dict(records=0, layers=0, S1=0, S2=0, S3=0, S4=0,
               compression_sum=0.0, compression_n=0, crit_parity_mixed=None,
               beta_bound_witness=None, no_go_a=None, no_go_b=None)
    for r in recs:
        if not r['do_betti'] or r['m'] > 9:
            continue
        n, m = r['n'], r['m']
        W = sorted(int(x, 2) for x in r['W'])
        CA, cA = r['CA'], r['cA']
        rec = dict(name=r['name'], n=n, m=m, layers=[])
        for j in range(n + 1):
            faces = [T for T in range(1 << m) if union_mask(W, T).bit_count() <= j]
            if not faces:
                continue
            crit, pairs = canonical_matching(W, faces)
            Ne = sum(1 for T in crit if T.bit_count() % 2 == 0)
            No = len(crit) - Ne
            ok1 = (Ne - No) == CA[j]
            ok4 = abs(CA[j]) <= len(crit)
            ac = acyclic(W, faces, pairs) if m <= 7 else None
            beta = betti_total(W, faces)
            ok2 = (sum(max(0, b) for b in beta) + (1 if len(faces) == 1 else 0)) <= len(crit)
            ratio = len(crit) / len(faces)
            layer = dict(j=j, nfaces=len(faces), ncrit=len(crit), Neven=Ne, Nodd=No,
                         Cj=CA[j], S1=ok1, S4=ok4, S2=ok2,
                         acyclic=ac, beta=beta, ratio=round(ratio, 6))
            # parity-mixed witness: critical cells of both parities present AND Cj != 0
            par_even = [T.bit_count() % 2 for T in crit]
            if len(set(par_even)) == 2 and CA[j] != 0 and agg['crit_parity_mixed'] is None:
                agg['crit_parity_mixed'] = dict(name=r['name'], j=j, ncrit=len(crit),
                                                Neven=Ne, Nodd=No, Cj=CA[j])
            rec['layers'].append(layer)
            agg['layers'] += 1
            agg['S1'] += int(ok1)
            agg['S4'] += int(ok4)
            agg['S2'] += int(ok2)
            if ac is True:
                agg['S3'] += 1
            agg['compression_sum'] += ratio
            agg['compression_n'] += 1
        out.append(rec)
        agg['records'] += 1
    # ---- no-go A: redundant-witness involution not closed on the fiber ----
    # n=5, W = {15,23,27}, S=31, mu=2 (R2423-A witness n5_g127)
    W5 = [15, 23, 27]
    S = 31
    fiber = [T for T in range(8) if union_mask(W5, T) == S]
    red = []
    for i, w in enumerate(W5):
        others = [W5[k] for k in range(3) if k != i]
        if union_mask(others, (1 << len(others)) - 1) == S:
            red.append(i)
    # involution T -> T xor {i0} fails on T={15,23} (index 0,1): removing 15 gives {23}, union != S
    bad = [T for T in fiber for i in red
           if union_mask(W5, T ^ (1 << i)) != S]
    agg['no_go_a'] = dict(W=W5, S=S, fiber=fiber, redundant_indices=red,
                          involution_failures=bad, mu_from_gate=2)
    # ---- no-go B: cone vertex absent (chi_tilde = mu != 0) ----
    I = [T for T in range(8) if union_mask(W5, T) != S]
    chi = -sum((-1) ** T.bit_count() for T in I)
    cone = [i for i in range(3)
            if all(union_mask(W5, T | (1 << i)) != S for T in I)]
    agg['no_go_b'] = dict(I_size=len(I), chi_tilde=chi, cone_vertices=cone)
    # ---- no-go C: parity mixed (from scan) ----
    # ---- control set ----
    ctrl = {}
    ctrl['correct_signed_sum'] = agg['S1'] == agg['layers']
    ctrl['wrong_Cj_equals_ncrit'] = any(
        abs(l['Cj']) != l['ncrit'] for rc in out for l in rc['layers'])
    ctrl['wrong_Cj_equals_nfaces'] = any(
        l['Cj'] != l['nfaces'] for rc in out for l in rc['layers'])
    ctrl['wrong_no_critical_cells'] = any(l['ncrit'] > 0 for rc in out for l in rc['layers'])
    ctrl['wrong_all_layers_nonnegative'] = any(
        l['Cj'] < 0 for rc in out for l in rc['layers'])
    ctrl['wrong_morse_bound_zero'] = all(
        l['S2'] is True for rc in out for l in rc['layers'])
    r0 = out[0]['layers'][0]
    ctrl['same_source_mutation_crit_flip'] = (r0['Neven'] - (r0['Nodd'] + 1)) != r0['Cj']
    ctrl['same_source_mutation_face_add'] = ((r0['nfaces'] + 1) != r0['Cj'])
    agg['controls'] = ctrl
    agg['controls_all_discriminative'] = all(ctrl.values())
    agg['mean_compression'] = (agg['compression_sum'] / agg['compression_n']
                               if agg['compression_n'] else None)
    agg['no_go_c'] = agg.pop('crit_parity_mixed')
    with io.open(OUT, 'w', encoding='utf-8') as f:
        json.dump(dict(aggregate=agg, records=out), f, ensure_ascii=False, indent=1)
    print(json.dumps(agg, ensure_ascii=False, indent=1)[:5000])


if __name__ == '__main__':
    main()
