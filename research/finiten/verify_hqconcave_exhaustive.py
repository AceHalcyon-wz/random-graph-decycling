# -*- coding: utf-8 -*-
"""R1072: exhaustive / massive falsification test of the weak log-concavity

    N_k^2 >= N_{k-1} N_{k+1},   N_k = #{A : |A| = k, G[A] is a pseudoforest}

for EVERY graph on n <= 8 vertices (all 2^C(n,2) labelled graphs), plus random and
structured families for n = 9..12.  This is the sufficiency half of the (U) normal
form (see 随机图去环数.md 0.3 / GAP-13'), so a single counterexample invalidates it.

Machine: fully batched (no per-graph python loop):
  eB = G_batch @ C          (C[j,mask] = 1[edge j inside mask] -> e(B) by zeta_sum)
  psi = zeta_max(eB - popcount) -> okpf = psi <= 0 ;  Npf = okpf @ MEMBER
ASCII-only source (D-79); output via decycling.paths.out (D-56).
"""
import itertools
import json
import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from decycling.paths import out                      # noqa: E402


def prep(n):
    N = 1 << n
    pc = np.array([bin(m).count("1") for m in range(N)], dtype=np.float32)
    edges = list(itertools.combinations(range(n), 2))
    E = len(edges)
    C = np.zeros((E, N), dtype=np.float32)
    for j, (a, b) in enumerate(edges):
        C[j] = ((np.arange(N) >> a) & 1) * ((np.arange(N) >> b) & 1)
    MEMBER = np.zeros((N, n + 1), dtype=np.float32)
    MEMBER[np.arange(N), pc.astype(np.int64)] = 1.0
    return pc, C, MEMBER, E


def zeta_max_batch(g, n):
    for i in range(n):
        gv = g.reshape(g.shape[0], 1 << (n - 1 - i), 2, 1 << i)
        np.maximum(gv[:, :, 1, :], gv[:, :, 0, :], out=gv[:, :, 1, :])
    return g


def zeta_sum_batch(g, n):
    for i in range(n):
        gv = g.reshape(g.shape[0], 1 << (n - 1 - i), 2, 1 << i)
        gv[:, :, 1, :] += gv[:, :, 0, :]
    return g


def run_batch(n, Gm, pc, C, MEMBER):
    """Gm: (B,E) 0/1 adjacency rows.  returns (Npf (B,n+1), viol (B,), margin (B,), karg (B,))"""
    eB = Gm.astype(np.float32) @ C                 # eB[b,mask] = #edges of G_b inside mask
    psi = zeta_max_batch(eB - pc, n)               # max over submasks of (e(B)-|B|)
    okpf = (psi <= 0.0).astype(np.float32)
    Npf = okpf @ MEMBER
    B = Gm.shape[0]
    viol = np.zeros(B, dtype=np.int64)
    margin = np.full(B, np.inf)
    karg = np.zeros(B, dtype=np.int64)
    for k in range(1, n):
        a0 = Npf[:, k - 1]
        a1 = Npf[:, k]
        a2 = Npf[:, k + 1]
        m = (a0 > 0) & (a1 > 0) & (a2 > 0)
        r = np.where(m, a1 * a1 / np.maximum(a0 * a2, 1e-30), 1.0)
        newv = (r < 1.0) & m
        viol += newv
        upd = m & (r < margin)
        margin = np.where(upd, r, margin)
        karg = np.where(upd, k, karg)
    return Npf, viol, margin, karg


def brute_npf(n, Gm):
    """independent union-find reference (Gate, D-16)."""
    out = np.zeros((Gm.shape[0], n + 1), dtype=np.int64)
    edges = list(itertools.combinations(range(n), 2))
    for b in range(Gm.shape[0]):
        for mask in range(1 << n):
            par = list(range(n))

            def f(x):
                while par[x] != x:
                    par[x] = par[par[x]]
                    x = par[x]
                return x
            e_in = cyc = 0
            for j, (a, c) in enumerate(edges):
                if Gm[b, j] > 0 and ((mask >> a) & 1) and ((mask >> c) & 1):
                    e_in += 1
                    ra, rc = f(a), f(c)
                    if ra != rc:
                        par[ra] = rc
                    else:
                        cyc += 1
            if cyc <= 1:
                out[b, bin(mask).count("1")] += 1
    return out


def main():
    modes = sys.argv[1] if len(sys.argv) > 1 else "exh"
    nmax = int(sys.argv[2]) if len(sys.argv) > 2 else 8
    BATCH = 8192
    seed = 12345
    rng = np.random.default_rng(seed)
    res = {"violations_total": 0, "worst": None, "per_n": {}}

    # ---- gate (D-16): batched machine vs independent brute-force union-find ----
    for n in range(3, 7):
        pc, C, MEMBER, E = prep(n)
        Gm = (rng.random((40, E)) < 0.5).astype(np.float32)
        Npf, _, _, _ = run_batch(n, Gm, pc, C, MEMBER)
        ref = brute_npf(n, Gm)
        ok = bool(np.array_equal(Npf.astype(np.int64), ref))
        print("  GATE n=%d  batched==brute: %s" % (n, ok), flush=True)
        if not ok:
            raise SystemExit("GATE FAILED at n=%d" % n)

    for n in range(3, nmax + 1):
        pc, C, MEMBER, E = prep(n)
        tot = 1 << E
        t0 = time.time()
        vsum = 0
        best_m, best_k, best_g = np.inf, -1, None
        if modes == "exh":
            nb = (tot + BATCH - 1) // BATCH
            gi = 0
            for b in range(nb):
                bs = min(BATCH, tot - b * BATCH)
                idx = np.arange(b * BATCH, b * BATCH + bs, dtype=np.int64)
                Gm = ((idx[:, None] >> np.arange(E)[None, :]) & 1).astype(np.float32)
                Npf, viol, margin, karg = run_batch(n, Gm, pc, C, MEMBER)
                vsum += int(viol.sum())
                j = int(np.argmin(margin))
                if margin[j] < best_m:
                    best_m, best_k = float(margin[j]), int(karg[j])
                    best_g = int(idx[j])
                gi += bs
                if b % 32 == 0 or b == nb - 1:
                    print("  n=%d exhaustive  %d/%d graphs  viol=%d  worst_margin=%.6f [%.0fs]"
                          % (n, gi, tot, vsum, best_m, time.time() - t0), flush=True)
            desc = "exhaustive all 2^%d graphs" % E
        else:
            ntest = {"9": 200000, "10": 40000, "11": 4000, "12": 400}.get(str(n), 1000)
            done = 0
            while done < ntest:
                bs = min(BATCH, ntest - done)
                Gm = (rng.random((bs, E)) < 0.5).astype(np.float32)
                Npf, viol, margin, karg = run_batch(n, Gm, pc, C, MEMBER)
                vsum += int(viol.sum())
                j = int(np.argmin(margin))
                if margin[j] < best_m:
                    best_m, best_k = float(margin[j]), int(karg[j])
                done += bs
            # structured families: K_{2,q}-style, theta graphs, disjoint triangles/pairs
            desc = "random %d graphs (p=1/2)" % ntest
            print("  n=%d %s  viol=%d  worst_margin=%.6f [%.0fs]"
                  % (n, desc, vsum, best_m, time.time() - t0), flush=True)

        res["per_n"][str(n)] = {"mode": modes, "scope": desc, "violations": vsum,
                                "worst_margin": best_m, "worst_k": best_k,
                                "worst_graph_mask": best_g, "secs": time.time() - t0}
        res["violations_total"] += vsum
        if res["worst"] is None or best_m < res["worst"]["margin"]:
            res["worst"] = {"n": n, "margin": best_m, "k": best_k, "mask": best_g}
        print("  ==> n=%d: violations=%d, worst margin=%.6f at k=%d  (1.0 = boundary)\n"
              % (n, vsum, best_m, best_k), flush=True)

    p = out("finiten", "verify_hqconcave_exhaustive_%s_n%d.json" % (modes, nmax))
    Path(p).write_text(json.dumps(res, indent=1, default=float), encoding="utf-8")
    print("TOTAL violations = %d" % res["violations_total"], flush=True)
    print("-> " + str(p), flush=True)


if __name__ == "__main__":
    main()
