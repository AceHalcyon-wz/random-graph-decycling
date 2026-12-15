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
from research.r2472.check_floor_milp_validity import independent_pf


def main():
    rng = np.random.default_rng(24725)
    sample_er(800, 3.0, rng)
    n = 1600
    edges = sample_er(n, 3.0, rng); u, v = edges[:, 0], edges[:, 1]
    lp, x = ownership_x(n, u, v)
    t0 = time.time(); res = floor_milp(n, u, v, x, time_limit=120)
    mask = 0
    for i in range(n):
        if res.x[i] > .5: mask |= 1 << i
    ok, bad = independent_pf(n, edges, mask)
    out = {"n": n, "success": bool(res.success), "status": int(res.status),
           "K": mask.bit_count(), "K_n": mask.bit_count() / n, "lp": lp,
           "independent_pf": ok, "bad_components": bad[:10], "sec": time.time() - t0}
    p = ROOT / "decycling_results/finiten/r2472_floor_milp_1600_validity.json"
    p.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(json.dumps(out), flush=True)


if __name__ == "__main__":
    main()
