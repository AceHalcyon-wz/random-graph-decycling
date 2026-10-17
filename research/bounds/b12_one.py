# -*- coding: utf-8 -*-
"""R1067b: single-(d,K) probe of the regular first-moment threshold alpha1^F.

Launched one process per K (AGENT 5.1: same-family independent jobs must each get
its own background process; never a for-loop queue), each writing its own JSON so
that parallel writers never touch the same file (D-69c).

usage: python research/bounds/b12_one.py <d> <K>
"""
import json
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from decycling.paths import out                              # noqa: E402
from research.bounds.pseudoforest_firstmoment import (       # noqa: E402
    npf_log_table, threshold)


def main():
    d = int(sys.argv[1])
    K = int(sys.argv[2])
    t0 = time.time()
    print("[start] d=%d K=%d" % (d, K), flush=True)
    Nlog = npf_log_table(d, K, forest_only=True)
    print("[table] built d=%d K=%d  [%.0fs]" % (d, K, time.time() - t0), flush=True)
    a = float(threshold(d, Nlog, K))
    rec = {"d": d, "K": K, "alpha1_F": a, "b_K": 1.0 - a,
           "secs": time.time() - t0, "status": "ok"}
    print("[done] d=%d K=%d alpha1_F=%.8f b(K)=%.8f [%.0fs]"
          % (d, K, a, 1 - a, time.time() - t0), flush=True)
    p = out("firstmoment", "b_alpha1_d%d_K%d.json" % (d, K))
    Path(p).write_text(json.dumps(rec, indent=1, default=float), encoding="utf-8")
    print("-> " + str(p), flush=True)


if __name__ == "__main__":
    main()
