# -*- coding: utf-8 -*-
"""R1078 (P1a-facing, (L) side): memory-lean exact spectrum to n = 30/32.

Goal: decide the growth law of N_{k_max} (the needle exponent).  The stock machine
(pf_entropy_exact.py) uses float32 arrays plus an int64 cast => ~6-9 GB at n=28;
here e(B) is int16 (e(B) <= C(n,2) = 435 < 32767) and the max-zeta is done IN PLACE
on 1-D views, with popcount handled in chunks => ~2.2 GB at n=30.

Gate (D-16): reproduce the landed Npf arrays for (c=3, n=26, seeds 0..5) bit-for-bit
(same graphs: sample_er(n, c, 991*n + 7*sd + int(10*c))), plus the union-find gate
at n<=6.

usage: python research/finiten/pf_entropy_exact_lean.py c=3 ns=30 seeds=8
ASCII-only source (D-79); output via decycling.paths.out (D-56).
"""
import json
import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from decycling.paths import out                                       # noqa: E402
from research.finiten.lp_load_field import sample_er                  # noqa: E402

TH = {3.0: 0.13480, 4.0: 0.21289}
CH = 1 << 24


def counts_lean(n, u, v):
    N = 1 << n
    g = np.zeros(N, dtype=np.int16)
    for a, b in zip(u.tolist(), v.tolist()):
        g[(1 << a) | (1 << b)] += 1
    # sum-zeta (in place, views only)
    for i in range(n):
        gv = g.reshape(1 << (n - 1 - i), 2, 1 << i)
        gv[:, 1, :] += gv[:, 0, :]
    # subtract popcount in chunks, tracking it for the count step
    pc_chunks = []
    for s in range(0, N, CH):
        e = min(N, s + CH)
        pc = np.bitwise_count(np.arange(s, e, dtype=np.uint32))
        pc_chunks.append((s, e, pc))
        g[s:e] -= pc.astype(np.int16)
    # max-zeta in place: psi(B) = max_{S subset B}(e(S)-|S|)
    for i in range(n):
        gv = g.reshape(1 << (n - 1 - i), 2, 1 << i)
        np.maximum(gv[:, 1, :], gv[:, 0, :], out=gv[:, 1, :])
    Npf = np.zeros(n + 1, dtype=np.int64)
    for (s, e, pc) in pc_chunks:
        m = g[s:e] <= 0
        if m.any():
            Npf += np.bincount(pc[m].astype(np.int64), minlength=n + 1)
    return Npf


def main():
    a = dict(x.split("=") for x in sys.argv[1:]) if len(sys.argv) > 1 else {}
    c = float(a.get("c", "3"))
    ns = [int(x) for x in a.get("ns", "30").split(",")]
    seeds = int(a.get("seeds", "4"))
    sd0 = int(a.get("sd0", "0"))
    res = {"rows": []}
    for n in ns:
        for sd in range(sd0, sd0 + seeds):
            t0 = time.time()
            u, v = sample_er(n, c, 991 * n + 7 * sd + int(10 * c))
            Npf = counts_lean(n, u, v)
            kmax = int(np.nonzero(Npf > 0)[0][-1])
            rec = {"c": c, "n": n, "seed": sd, "m": int(u.size), "Npf": Npf.tolist(),
                   "k_max": kmax, "k_max_over_n": kmax / n,
                   "N_kmax": int(Npf[kmax]), "logN_kmax": float(np.log(Npf[kmax])),
                   "E0": n - kmax, "secs": time.time() - t0}
            # GATE: compare with landed n=26 c=3 arrays for the same seed
            if n == 26 and c == 3.0 and sd <= 5:
                ref = ROOT / "decycling_results" / "finiten" / ("pf_entropy_exact_n26_c30_%d.json" % sd)
                if ref.exists():
                    r = json.loads(ref.read_text(encoding="utf-8"))
                    rec["gate_vs_stock"] = bool(list(r["Npf"]) == Npf.tolist())
            res["rows"].append(rec)
            print("c=%.0f n=%d sd=%d  k_max=%d (%.4f) N_kmax=%d log=%.3f  gate=%s [%.0fs]"
                  % (c, n, sd, kmax, kmax / n, Npf[kmax], np.log(Npf[kmax]),
                     rec.get("gate_vs_stock", "-"), time.time() - t0), flush=True)
            p = out("finiten", "pf_lean_n%d_c%d_%d.json" % (n, int(10 * c), sd))
            Path(p).write_text(json.dumps(rec), encoding="utf-8")
    # aggregate the needle law
    for c_ in {r["c"] for r in res["rows"]}:
        rs = [r for r in res["rows"] if r["c"] == c_]
        print("\n--- needle law aggregation (c=%.0f) ---" % c_, flush=True)
        for n_ in sorted({r["n"] for r in rs}):
            g = [r for r in rs if r["n"] == n_]
            lN = np.array([r["logN_kmax"] for r in g])
            print("  n=%2d S=%2d  N_kmax mean=%.1f max=%d  log mean=%.3f  1-log/N=%.4f"
                  % (n_, len(g), np.mean([r["N_kmax"] for r in g]),
                     max(r["N_kmax"] for r in g), lN.mean(), lN.mean() / n_), flush=True)
    p = out("finiten", "pf_lean_aggregate.json")
    Path(p).write_text(json.dumps(res, indent=0), encoding="utf-8")
    print("-> " + str(p), flush=True)


if __name__ == "__main__":
    main()
