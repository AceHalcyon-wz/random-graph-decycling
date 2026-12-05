"""R2200c: t_max / Delta sweep at n = 24, 26, 28 (exact, exhaustive)."""
import json
import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..")))
from research.finiten.r2200_teprofile import analyse  # noqa: E402

OUT = os.path.join("decycling_results", "finiten")
os.makedirs(OUT, exist_ok=True)

PLAN = []
for c in (3, 4):
    for n, ns in ((26, 6), (28, 3)):
        for s in range(ns):
            PLAN.append((n, c, 770000 + 1000 * s + 10 * c + n))


def main():
    rows = []
    for (n, c, seed) in PLAN:
        t0 = time.time()
        r = analyse(n, c, seed, ["0.25", "0.5", "1"])
        r["secs"] = round(time.time() - t0, 1)
        rows.append(r)
        print(json.dumps({k: v for k, v in r.items() if k != "lam"},
                         ensure_ascii=False), flush=True)
        with open(os.path.join(OUT, "r2200c_sweep.json"), "w",
                  encoding="utf-8") as f:
            json.dump(rows, f, ensure_ascii=False, indent=1)


if __name__ == "__main__":
    main()
