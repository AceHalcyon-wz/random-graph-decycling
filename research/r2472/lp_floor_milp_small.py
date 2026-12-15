# -*- coding: utf-8 -*-
import json
import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from research.finiten.r1289c_entropy_lp import ownership_x
from research.r2472.lp_floor_extend import sample_er
from research.r2472.lp_floor_milp import floor_milp


def main():
    rng = np.random.default_rng(24727)
    out = []
    for n in (400, 800):
        for sd in range(5):
            edges = sample_er(n, 3.0, rng); u, v = edges[:, 0], edges[:, 1]
            lp, x = ownership_x(n, u, v)
            t0 = time.time(); res = floor_milp(n, u, v, x, time_limit=30)
            row = {"n": n, "sd": sd, "lp": lp, "success": bool(res.success),
                   "status": int(res.status), "sec": time.time() - t0}
            if res.x is not None:
                K = int(round(res.x[:n].sum()))
                row.update({"K": K, "ip_gap": lp - K, "gap_n": (lp - K) / n})
            out.append(row); print(json.dumps(row), flush=True)
    p = ROOT / "decycling_results/finiten/r2472_lp_floor_milp_small.json"
    p.write_text(json.dumps(out, indent=2), encoding="utf-8")


if __name__ == "__main__":
    main()
