# -*- coding: utf-8 -*-
"""R1322d v2: quadratic forms of degree>=5 coefficients of X'(x), CORRECTED.

Bucketing must be by the TARGET partition (after merge), matching the state
machinery:  A'^s <- valid S with merged partition a~b FALSE;
            B'^s <- valid S with merged partition a~b TRUE.

Gate: c_a(v) computed via quadratic form must equal [x^a] of the symbolic
computation (Xp_sym) for random numeric states.
"""
import itertools
import json
import random
import sys
from fractions import Fraction
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from decycling.paths import out  # noqa: E402
from research.r1293_k4m_transfer import PARTS, SUBSETS4, st2, merge_blocks  # noqa: E402
from research.r1320_star_cone import state_of, X_of_state  # noqa: E402


def slot_of(key):
    return st2(PARTS[key >> 1], key & 1)


def ab_of_slot(slot):
    pi = PARTS[slot >> 1]
    return pi[1] == pi[3]


def contrib_lists():
    """For each slot i and monomial b: coefficient alpha such that
    A'^s (or B'^s by target ab) coefficient of x^b = sum_i alpha_i v_i.
    Returns four dicts keyed by ('A0','A1','B0','B1'), each: dict slot -> dict mono -> int.
    """
    outs = {k: {} for k in ('A0', 'A1', 'B0', 'B1')}
    for idx in range(30):
        pi = PARTS[idx >> 1]
        eps = idx & 1
        for S in SUBSETS4:
            blocks = [pi[i] for i in S]
            if len(set(blocks)) != len(blocks):
                continue
            pi2 = merge_blocks(pi, S)
            target_ab = (pi2[1] == pi2[3])
            key = ('B' if target_ab else 'A') + str(eps)
            a = [0, 0, 0, 0]
            for i in S:
                a[i] += 1
            d = outs[key].setdefault(idx, {})
            t = tuple(a)
            d[t] = d.get(t, 0) + 1
    return outs


def build_C(a):
    outs = contrib_lists()
    A1, A0, B1, B0 = outs['A1'], outs['A0'], outs['B1'], outs['B0']
    C = [[0] * 30 for _ in range(30)]
    n = 4
    for b in itertools.product(range(n + 1), repeat=4):
        c = tuple(a[i] - b[i] for i in range(4))
        if not all(0 <= x <= n for x in c):
            continue
        for i, di in A1.items():
            ci = di.get(b, 0)
            if not ci:
                continue
            for j, dj in B0.items():
                cj = dj.get(c, 0)
                if cj:
                    C[i][j] += ci * cj
        for i, di in A0.items():
            ci = di.get(b, 0)
            if not ci:
                continue
            for j, dj in B1.items():
                cj = dj.get(c, 0)
                if cj:
                    C[i][j] -= ci * cj
    return C


def cval(C, v):
    s = 0
    for i in range(30):
        if not v[i]:
            continue
        for j in range(30):
            if C[i][j] and v[j]:
                s += C[i][j] * v[i] * v[j]
    return s


def rand_net(rng, nve, p):
    nv = 4 + nve
    edges = [(0, 2)]
    for i in range(nv):
        for j in range(i + 1, nv):
            if (i, j) != (0, 2) and rng.random() < p:
                edges.append((i, j))
    wts = [Fraction(rng.randint(1, 3)) for _ in range(len(edges))]
    return nv, edges, wts


def main():
    import sympy as sp
    from research.r1322b_star_probes import Xp_sym
    rng = random.Random(13224)
    x0, x1, x2, x3 = sp.symbols("x0:4", positive=True)
    xs = [x0, x1, x2, x3]

    # ---- gate: quadratic form vs symbolic coefficient ----
    test_monos = [(2, 2, 1, 0), (2, 1, 1, 1), (1, 0, 2, 2), (3, 1, 0, 0), (2, 1, 0, 1)]
    Ccache = {a: build_C(a) for a in test_monos}
    gate_ok = True
    for rep in range(4):
        nv, edges, wts = rand_net(rng, 1, 0.5)
        if len(edges) > 9:
            continue
        v = state_of(nv, edges, 0, wts)
        P = Xp_sym(v, xs)
        pol = sp.Poly(P, x0, x1, x2, x3)
        for a in test_monos:
            coeff_sym = pol.coeff_monomial(x0 ** a[0] * x1 ** a[1] * x2 ** a[2] * x3 ** a[3])
            coeff_form = cval(Ccache[a], v)
            if sp.Integer(coeff_form) != coeff_sym:
                gate_ok = False
                print("GATE FAIL", a, coeff_form, coeff_sym, flush=True)
    print("gate (form == symbolic coeff):", "PASS" if gate_ok else "FAIL", flush=True)

    # ---- re-extract the six degree-5 monomials ----
    MONOS = [(2, 2, 1, 0), (1, 2, 2, 0), (2, 0, 1, 2), (1, 0, 2, 2),
             (2, 1, 1, 1), (1, 1, 2, 1)]
    rep_out = {}
    for a in MONOS:
        C = Ccache.get(a) or build_C(a)
        Ccache[a] = C
        bad_real = 0
        ntest = 0
        for rep in range(20):
            nv, edges, wts = rand_net(rng, rng.choice([1, 2]), 0.5)
            if len(edges) > 9:
                continue
            v = state_of(nv, edges, 0, wts)
            ntest += 1
            if cval(C, v) != 0:
                bad_real += 1
        gen_nz = 0
        for rep in range(20):
            v = [0] * 30
            for s in (0, 1):
                for k in range(15):
                    if s == 1 and not (PARTS[k][0] == PARTS[k][2]):
                        continue
                    v[st2(PARTS[k], s)] = rng.choice([0, 1, 2])
            if cval(C, v) != 0:
                gen_nz += 1
        supp = [(i, j, C[i][j]) for i in range(30) for j in range(30) if C[i][j]]
        rep_out[str(a)] = {"nz": len(supp), "real_bad": bad_real,
                           "real_tests": ntest, "gen_nz": gen_nz,
                           "supp": supp}
        print(a, "nz:", len(supp), "real_bad:", bad_real, "/", ntest,
              "gen_nz:", gen_nz, "/20", flush=True)
        # print support in readable form
        for (i, j, c) in supp:
            print("    ", PARTS[i >> 1], "e%d" % (i & 1), " x ",
                  PARTS[j >> 1], "e%d" % (j & 1), ":", c, flush=True)
    p = out("finiten", "r1322d_deg5_forms_v2.json")
    with open(p, "w", encoding="utf-8") as fh:
        json.dump(rep_out, fh, ensure_ascii=False, indent=1)
    print("saved:", p)


if __name__ == "__main__":
    main()
