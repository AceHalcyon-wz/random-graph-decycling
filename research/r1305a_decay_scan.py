# -*- coding: utf-8 -*-
"""R1305a: layer-vanishing structure + large-scale decay scan (m=1..8) + value level.

Part A (structure, weight-independent): for every partition sigma of (u,v,a,b)
and eps, compute the layer polynomials d_sigma,i (disc), e_sigma,i (all legal)
and check the vanishing claims:
    d1_3 == 0 ?   d1_4 == 0 ?   e1_4 == 0 ?   d0_4 == 0 ?   d0_3 == 0 ?
Predicted by three-line arguments: d1_3=0 (3-point S either contains {u,v}
[illegal since eps=1 => u~v] or contains {a,b} [double-hit => conn]);
d1_4 = e1_4 = 0 (S=T contains u,v); d0_4 = 0 (S=T contains a,b => double-hit).
If these hold: C_7 = C_8 = 0 identically (report as PROVED-in-program).

Part B (scan): adversarial+random directions on many graphs; count for m in 1..8:
   pos[m] = #(C_m > 0), nz[m] = #(C_m != 0); also value-level min over t-grid.
This checks: (i) is C_4 <= 0 robust (more graphs)? (ii) is C_3 > 0 frequent?
(iii) is C_m == 0 for m >= 5 in ADVERSARIAL directions too (deg=4 not just
sample bias)?

Landed: finiten/r1305a_decay_scan.json
"""
import itertools
import json
import random
import sys
from fractions import Fraction as Fr
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
sys.path.insert(0, str(Path(__file__).resolve().parent))
from decycling.paths import out  # noqa: E402
from r1301b_ray_ladder import ray_coeffs  # noqa: E402
from r1303d_classdecomp import PARTS, PIDX, class_polys  # noqa: E402


def part_a():
    res = {}
    for name, f in (("d1_3", 3), ("d1_4", 4), ("e1_3", 3), ("e1_4", 4),
                    ("d0_3", 3), ("d0_4", 4), ("e0_3", 3), ("e0_4", 4)):
        arr = []
        for idx, p in enumerate(PARTS):
            e, c, d = class_polys(p)
            S_all = e[f] if f <= 4 else {}
            D_disc = d[f] if f <= 4 else {}
            C_conn = c[f] if f <= 4 else {}
            if name.startswith("d1_"):
                # disc layer for eps=1 classes only: class value here is sigma-only;
                # eps-conditional: for eps=1 the "effective" sigma satisfy u~v.
                # We record disc==0 for ALL sigma (stronger) plus effective-only.
                arr.append(len(D_disc))
            elif name.startswith("e1_"):
                arr.append(len(S_all))
            elif name.startswith("d0_"):
                arr.append(len(D_disc))
            else:
                arr.append(len(S_all))
        res[name] = arr
    # effective classes: eps=1 -> u~v (p[0]==p[1]); eps=0 -> u,v diff blocks
    res["note_eff1"] = [i for i, p in enumerate(PARTS) if p[0] == p[1]]
    res["note_eff0"] = [i for i, p in enumerate(PARTS) if p[0] != p[1]]
    # stricter: lengths for effective classes only
    strict = {}
    for name, f, eff in (("d1_3_eff", 3, "eff1"), ("d1_4_eff", 4, "eff1"),
                         ("e1_4_eff", 4, "eff1"), ("d0_4_eff", 4, "eff0"),
                         ("d0_3_eff", 3, "eff0")):
        vals = []
        for idx, p in enumerate(PARTS):
            if eff == "eff1" and p[0] != p[1]:
                continue
            if eff == "eff0" and p[0] == p[1]:
                continue
            e, c, d = class_polys(p)
            which = d[f] if name.startswith("d") else e[f]
            vals.append(len(which))
        strict[name] = vals
    res["strict"] = strict
    return res


def main():
    rng = random.Random(13050)
    A = part_a()
    print("Part A layer sizes:")
    for k in ("d1_3", "d1_4", "e1_4", "d0_4", "d0_3", "e1_3", "e0_4"):
        arr = A[k]
        print("  %s: nonzero classes = %d / 15 (sizes %s)" %
              (k, sum(1 for x in arr if x), sorted(set(arr))), flush=True)
    print("  strict:", {k: sorted(set(v)) for k, v in A["strict"].items()}, flush=True)

    # graph library
    tests = []
    EN0 = [(0, 2), (0, 4), (1, 4), (2, 4), (3, 4), (0, 5), (1, 5), (2, 5), (3, 5)]
    tests.append(("K42e0-u", 6, EN0, [1] * 9, 60))
    tests.append(("K42e0-w", 6, EN0, [1, 2, 3, 5, 8, 2, 3, 1, 5], 60))
    EN1 = [(0, 2)] + [(i, 4 + h) for h in range(3) for i in range(4)]
    tests.append(("K43e0-u", 7, EN1, [1] * 13, 20))
    for rep in range(14):
        nv = rng.choice([5, 6, 6, 7, 7, 8])
        EN = [(0, 2)]
        pool = [(u, v) for u in range(4) for v in range(4, nv)]
        rng.shuffle(pool)
        EN += pool[:rng.randint(3, min(7, len(pool)))]
        EN += [(a, b) for (a, b) in [(0, 1), (1, 2), (2, 3), (0, 3)] if rng.random() < 0.4]
        wts = [rng.choice([1, 2, 3, 5]) for _ in EN]
        tests.append(("rnd%d_%d" % (nv, rep), nv, EN, wts, 60))

    # direction families
    base_dirs = []
    for _ in range(30):
        base_dirs.append([Fr(rng.randint(1, 30), rng.randint(1, 30)) for _ in range(4)])
    for t in (2, 10):
        for w in itertools.product(range(-2, 3), repeat=4):
            base_dirs.append([Fr(t) ** x for x in w])
    for i in range(4):
        for big in (100, 10000):
            v = [Fr(1)] * 4
            v[i] = Fr(big)
            base_dirs.append(v)
            v2 = [Fr(1)] * 4
            v2[i] = Fr(1, big)
            base_dirs.append(v2)

    stats = {str(m): {"pos": 0, "nz": 0} for m in range(0, 9)}
    stats["n_eval"] = 0
    value_pos = 0
    examples = {}
    tgrid = [Fr(1, 10), Fr(1), Fr(3), Fr(10), Fr(100), Fr(10**4), Fr(10**8)]
    for (name, nv, EN, wts, ndirs) in tests:
        E = [(u, v, Fr(w)) for (u, v), w in zip(EN, wts)]
        dirs = base_dirs[:ndirs]
        for x0 in dirs:
            C, _ = ray_coeffs(nv, E, 0, 1, 3, (0, 1, 2, 3), tuple(x0))
            stats["n_eval"] += 1
            for m in range(0, 9):
                cm = C.get(m, 0)
                if cm != 0:
                    stats[str(m)]["nz"] += 1
                if cm > 0:
                    stats[str(m)]["pos"] += 1
                    if str(m) not in examples:
                        examples[str(m)] = {"graph": name, "EN": EN, "wts": wts,
                                            "x0": [str(x) for x in x0], "C": str(cm)}
            X0 = C.get(0, 0)
            if X0 < 0:
                for t in tgrid:
                    val = sum(co * t**m for m, co in C.items())
                    if val > 0:
                        value_pos += 1
                        examples.setdefault("VALUE_POS",
                                            {"graph": name, "x0": [str(x) for x in x0],
                                             "t": str(t), "val": str(val)})
                        break
    print("scan:", stats["n_eval"], "evals", flush=True)
    for m in range(0, 9):
        print("  m=%d: nonzero %d, positive %d" % (m, stats[str(m)]["nz"], stats[str(m)]["pos"]),
              flush=True)
    print("value-level positive count:", value_pos, flush=True)
    for k, v in examples.items():
        print("  example", k, ":", json.dumps(v, ensure_ascii=False)[:250], flush=True)
    stats["value_pos"] = value_pos
    stats["examples"] = examples
    stats["partA"] = A
    fn = out("finiten", "r1305a_decay_scan.json")
    with open(fn, "w", encoding="utf-8") as fh:
        json.dump(stats, fh, ensure_ascii=False, indent=1)
    print("saved:", fn, flush=True)


if __name__ == "__main__":
    main()
