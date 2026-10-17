# -*- coding: utf-8 -*-
"""R1306a: per-class-pair sign check of the star-law value via the (-e,e)-bijection.

Using the bijection lemma (R1305-E):
    A1(t) = w_e * sum_{F1 in dom} omega * d1(merge(sigma(F1)); t)
    E1(t) = w_e * sum_{F1 in dom} omega * e1(merge(sigma(F1)); t)
where dom = {eps=0 forests with u!~v}, and d1/e1 are the disc/all transversal
layer generating functions of the class merge(sigma(F1)) (eps=1 role).

Hence the WHOLE star-law value decomposes pair-by-pair:
    X'(t) = w_e * sum_{(F1 in dom, F2 in eps0)} omega1 omega2 * G_{s1,s0}(t)
with s1 = sigma(F1) (u!~v class), s0 = sigma(F2), and
    G_{s1,s0}(t) = d1(merge(s1); t) * e0(s0; t) - d0(s1; t) * e1(merge(s1); t).

If G_{s1,s0}(t) <= 0 (or >= 0) for ALL 10 x 10 class pairs and all t > 0, then
the star law's value-level sign follows WITHOUT any further input
(weights are positive).  Any mixed sign requires the W-weighted combination.

Scan: many graphs x weight families x x0 directions x t-grid; count per-pair
signs of G and of the weighted sum.

Landed: finiten/r1306a_pairG.json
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
from r1303d_classdecomp import PARTS, PIDX, class_polys  # noqa: E402
from r1305d_bij_gate import merge_uv  # noqa: E402

POLY = {PIDX[p]: class_polys(p) for p in PARTS}
EFF0 = [i for i, p in enumerate(PARTS) if p[0] != p[1]]   # 10 classes


def poly_val(idx, x0, t):
    """value of layer-gen-func (e/d) at star weights x0 and scale t."""
    e, c, d = POLY[idx]
    val = Fr(0)
    for i in range(5):
        s = Fr(0)
        for ex, co in e[i].items():
            ws = Fr(1)
            for k in range(4):
                ws *= x0[k] ** ex[k]
            s += co * ws
        val += s * (t ** i)
    return val


def poly_val_d(idx, x0, t):
    e, c, d = POLY[idx]
    val = Fr(0)
    for i in range(5):
        s = Fr(0)
        for ex, co in d[i].items():
            ws = Fr(1)
            for k in range(4):
                ws *= x0[k] ** ex[k]
            s += co * ws
        val += s * (t ** i)
    return val


def main():
    rng = random.Random(13060)
    tgrid = [Fr(1, 4), Fr(1, 2), Fr(1), Fr(2), Fr(4), Fr(16), Fr(256)]
    dirs = []
    for _ in range(12):
        dirs.append([Fr(rng.randint(1, 12), rng.randint(1, 12)) for _ in range(4)])
    for t0 in (Fr(1, 8), Fr(1), Fr(8), Fr(64)):
        dirs.append([t0, t0, t0, t0])
    for i in range(4):
        v = [Fr(1)] * 4
        v[i] = Fr(50)
        dirs.append(v)
        v2 = [Fr(1)] * 4
        v2[i] = Fr(1, 50)
        dirs.append(v2)

    pos = 0
    neg = 0
    zero = 0
    pos_examples = {}
    for x0 in dirs:
        for t in tgrid:
            for s1 in EFF0:
                s1m = PIDX[merge_uv(PARTS[s1])]
                d1m = poly_val_d(s1m, x0, t)
                e1m = poly_val(s1m, x0, t)
                for s0 in range(15):
                    e0s0 = poly_val(s0, x0, t)
                    d0s0 = poly_val_d(s0, x0, t)
                    G = d1m * e0s0 - d0s0 * e1m
                    if G > 0:
                        pos += 1
                        if (s1, s0) not in pos_examples:
                            pos_examples[(s1, s0)] = (str(t), str(x0), str(G))
                    elif G < 0:
                        neg += 1
                    else:
                        zero += 1
    print("G sign counts: pos=%d neg=%d zero=%d" % (pos, neg, zero), flush=True)
    if pos_examples:
        print("positive examples (first 8):", flush=True)
        for k, v in list(pos_examples.items())[:8]:
            print("   s1=%s s0=%s : t=%s x0=%s G=%s" %
                  (PARTS[k[0]], PARTS[k[1]], v[0], v[1], v[2]), flush=True)
    data = {"pos": pos, "neg": neg, "zero": zero,
            "pos_examples": {str(k): v for k, v in list(pos_examples.items())[:20]}}
    fn = out("finiten", "r1306a_pairG.json")
    with open(fn, "w", encoding="utf-8") as fh:
        json.dump(data, fh, ensure_ascii=False, indent=1)
    print("saved:", fn, flush=True)


if __name__ == "__main__":
    main()
