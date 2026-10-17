# -*- coding: utf-8 -*-
"""R1079 (P1a-facing, (L) side): overlap structure of MAXIMUM pseudoforest sets.

The needle statement is N_{k_max} = e^{o(n)}, i.e. the minimum pseudoforest-deletion
set is essentially unique.  Here we measure the STRUCTURE of that non-uniqueness:
dump all A with |A| in {k_max, k_max-1} and report
   - the pairwise Hamming distance |A xor A'| distribution (2 = one flip => "flip gas",
     Theta(n) = genuinely different optima),
   - the flip graph degree (how many single-vertex exchanges are realised),
   - whether every maximum set is reachable from the first by single flips.

Same memory-lean transform as R1078 (int16 + in-place max-zeta + chunked popcount).
usage: python research/finiten/pf_maxset_overlap.py n=26 seeds=6
ASCII-only source (D-79); output via decycling.paths.out (D-56).
"""
import itertools
import json
import sys
import time
from collections import Counter
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from decycling.paths import out                                       # noqa: E402
from research.finiten.lp_load_field import sample_er                  # noqa: E402

CH = 1 << 24


def pf_masks(n, u, v, ks):
    """return {k: list of masks A with G[A] pseudoforest and A.bit_count() == k}"""
    N = 1 << n
    g = np.zeros(N, dtype=np.int16)
    for a, b in zip(u.tolist(), v.tolist()):
        g[(1 << a) | (1 << b)] += 1
    for i in range(n):
        gv = g.reshape(1 << (n - 1 - i), 2, 1 << i)
        gv[:, 1, :] += gv[:, 0, :]
    for i in range(n):
        gv = g.reshape(1 << (n - 1 - i), 2, 1 << i)
        np.maximum(gv[:, 1, :], gv[:, 0, :], out=gv[:, 1, :])
    res = {k: [] for k in ks}
    for s in range(0, N, CH):
        e = min(N, s + CH)
        pc = np.bitwise_count(np.arange(s, e, dtype=np.uint32))
        ok = g[s:e] <= 0
        for k in ks:
            m = ok & (pc == k)
            if m.any():
                res[k].extend((s + np.nonzero(m)[0]).tolist())
    return res


def main():
    a = dict(x.split("=") for x in sys.argv[1:]) if len(sys.argv) > 1 else {}
    n = int(a.get("n", "26"))
    c = float(a.get("c", "3"))
    seeds = int(a.get("seeds", "4"))
    rows = []
    for sd in range(seeds):
        t0 = time.time()
        u, v = sample_er(n, c, 991 * n + 7 * sd + int(10 * c))
        # first pass: find k_max
        N = 1 << n
        g = np.zeros(N, dtype=np.int16)
        for x, y in zip(u.tolist(), v.tolist()):
            g[(1 << x) | (1 << y)] += 1
        for i in range(n):
            gv = g.reshape(1 << (n - 1 - i), 2, 1 << i)
            gv[:, 1, :] += gv[:, 0, :]
        for i in range(n):
            gv = g.reshape(1 << (n - 1 - i), 2, 1 << i)
            np.maximum(gv[:, 1, :], gv[:, 0, :], out=gv[:, 1, :])
        best = -1
        for s in range(0, N, CH):
            e = min(N, s + CH)
            pc = np.bitwise_count(np.arange(s, e, dtype=np.uint32))
            ok = g[s:e] <= 0
            if ok.any():
                best = max(best, int(pc[ok].max()))
        del g
        ks = [best, best - 1]
        sets = pf_masks(n, u, v, ks)
        A = sets[best]
        Ad = sets[best - 1]
        dists = Counter()
        for x, y in itertools.combinations(A, 2):
            dists[bin(x ^ y).count("1")] += 1
        # flip degrees: A -> A' with |xor| == 2
        flipdeg = []
        for x in A:
            d = sum(1 for y in A if bin(x ^ y).count("1") == 2)
            flipdeg.append(d)
        # A (size k) -> subsets of size k-1 that are pf (always true: deletion keeps pf)
        conn = 0
        sset = set(Ad)
        for x in A:
            for i in range(n):
                if (x >> i) & 1:
                    if x ^ (1 << i) in sset:
                        conn += 1
        rec = {"n": n, "c": c, "seed": sd, "k_max": best,
               "N_kmax": len(A), "N_kmax_1": len(Ad),
               "pairwise_dist_hist": dict(dists),
               "flipdeg_mean": float(np.mean(flipdeg)) if flipdeg else 0.0,
               "flipdeg_max": int(max(flipdeg)) if flipdeg else 0,
               "kmax_to_kmax1_deletion_edges": conn,
               "secs": time.time() - t0}
        rows.append(rec)
        print("n=%d sd=%d k_max=%d |  N_kmax=%d N_{kmax-1}=%d  xor-dist hist=%s  "
              "flipdeg(mean/max)=%.2f/%d  [%.0fs]"
              % (n, sd, best, len(A), len(Ad), dict(dists),
                 rec["flipdeg_mean"], rec["flipdeg_max"], time.time() - t0), flush=True)
    p = out("finiten", "pf_maxset_overlap_n%d.json" % n)
    Path(p).write_text(json.dumps(rows, indent=1), encoding="utf-8")
    print("-> " + str(p), flush=True)


if __name__ == "__main__":
    main()
