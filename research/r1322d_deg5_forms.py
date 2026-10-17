# -*- coding: utf-8 -*-
"""R1322d: extract the degree-5 coefficient quadratic forms of X'(x).

c_a(v) := [x^a] Q(A(x)v) as a quadratic form v^T C_a v (30x30, integer).
Then:
  - test c_a(realizable) == 0 (random networks),
  - test c_a(generic) != 0,
  - print support/structure of C_a for the 6 generic-nonzero monomials.
"""
import itertools
import json
import random
import sys
from fractions import Fraction
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from decycling.paths import out  # noqa: E402
from research.r1293_k4m_transfer import PARTS, PIDX, SUBSETS4, st2, merge_blocks  # noqa: E402
from research.r1320_star_cone import state_of, X_of_state, FLAGS  # noqa: E402


def slot_info():
    info = []
    for idx in range(30):
        pi = PARTS[idx >> 1]
        eps = idx & 1
        uv, ab, cross = FLAGS[pi]
        info.append((pi, eps, uv, ab, cross))
    return info


SLOT = slot_info()


def polyT(pi):
    d = {}
    for S in SUBSETS4:
        blocks = [pi[i] for i in S]
        if len(set(blocks)) != len(blocks):
            continue
        a = [0, 0, 0, 0]
        for i in S:
            a[i] += 1
        d[tuple(a)] = d.get(tuple(a), 0) + 1
    return d


def polyP0(pi):
    """valid S that do NOT make a~b (for partitions with a~b false)."""
    d = {}
    for S in SUBSETS4:
        blocks = [pi[i] for i in S]
        if len(set(blocks)) != len(blocks):
            continue
        ca = pi[1]
        cb = pi[3]
        meets_a = any(pi[i] == ca for i in S)
        meets_b = any(pi[i] == cb for i in S)
        if meets_a and meets_b:
            continue
        a = [0, 0, 0, 0]
        for i in S:
            a[i] += 1
        d[tuple(a)] = d.get(tuple(a), 0) + 1
    return d


def linear_forms(which):
    """which in {'A0','A1','B0','B1'}: returns dict slot -> poly dict."""
    out_ = {}
    for idx, (pi, eps, uv, ab, cross) in enumerate(SLOT):
        key = ('A' if not ab else 'B') + str(eps)
        if key != which:
            continue
        if not ab:
            if which[0] == 'A':
                d = polyP0(pi)
                # A' counts P0 (S not connecting), but also note: for A bucket we
                # must use P0 only for partitions with a~b false.
                out_[idx] = d
        else:
            out_[idx] = polyT(pi)
    return out_


def monomial_decompositions(a, degmax=4):
    res = []
    for b in itertools.product(range(degmax + 1), repeat=4):
        c = tuple(a[i] - b[i] for i in range(4))
        if all(0 <= x <= degmax for x in c):
            res.append((b, c))
    return res


def build_C(a):
    """Quadratic form matrix C (30x30) with c_a(v) = sum_ij C[i][j] v_i v_j."""
    CA0 = linear_forms('A0')
    CA1 = linear_forms('A1')
    CB0 = linear_forms('B0')
    CB1 = linear_forms('B1')
    C = [[0] * 30 for _ in range(30)]
    for (b, c) in monomial_decompositions(a):
        # A'1_b * B'0_c
        for i, di in CA1.items():
            ci = di.get(b, 0)
            if ci == 0:
                continue
            for j, dj in CB0.items():
                cj = dj.get(c, 0)
                if cj:
                    C[i][j] += ci * cj
        # - A'0_b * B'1_c
        for i, di in CA0.items():
            ci = di.get(b, 0)
            if ci == 0:
                continue
            for j, dj in CB1.items():
                cj = dj.get(c, 0)
                if cj:
                    C[i][j] -= ci * cj
    return C


def cval(C, v):
    s = 0
    for i in range(30):
        if v[i] == 0:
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


MONOS = [(2, 2, 1, 0), (1, 2, 2, 0), (2, 0, 1, 2), (1, 0, 2, 2),
         (2, 1, 1, 1), (1, 1, 2, 1)]


def main():
    rng = random.Random(13223)
    report = {}
    Cs = {}
    for a in MONOS:
        C = build_C(a)
        Cs[a] = C
        # realizable tests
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
        # generic tests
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
        nz = sum(1 for i in range(30) for j in range(30) if C[i][j])
        # structure: list nonzero (i,j,coef) for small supports
        supp = [(i, j, C[i][j]) for i in range(30) for j in range(30) if C[i][j]]
        report[str(a)] = {"rows": len([1 for i in range(30) if any(C[i][j] for j in range(30))]),
                          "nz": nz, "real_bad": bad_real, "real_tests": ntest,
                          "gen_nz": gen_nz}
        print(a, "nz:", nz, "real_bad:", bad_real, "/", ntest,
              "gen_nz:", gen_nz, "/20", flush=True)
        with open(out("finiten", "r1322d_C_%s.json" % "_".join(map(str, a))),
                  "w", encoding="utf-8") as fh:
            json.dump({"mono": a, "supp": supp}, fh)
    p = out("finiten", "r1322d_deg5_forms.json")
    with open(p, "w", encoding="utf-8") as fh:
        json.dump(report, fh, ensure_ascii=False, indent=1)
    print("saved:", p)


if __name__ == "__main__":
    main()
