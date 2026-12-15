# -*- coding: utf-8 -*-
import json
import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from research.finiten.r1289c_entropy_lp import ownership_x
from research.r2472.lp_floor_extend import sample_er, extend


def main():
    rng = np.random.default_rng(24722)
    out = []
    for n in (6400, 12800):
        edges = sample_er(n, 3.0, rng); u, v = edges[:, 0], edges[:, 1]
        t0 = time.time(); lp, x = ownership_x(n, u, v)
        k, nf, rej = extend(n, edges, x, "desc")
        row = {"n": n, "m": int(len(edges)), "lp": lp, "lp_n": lp / n,
              "K": k, "K_n": k / n, "E0_n": 1 - k / n,
              "frac": nf, "rejected": rej, "round_loss": lp - k,
              "gap_to_kappa": 0.865201 - k / n, "sec": time.time() - t0}
        out.append(row); print(json.dumps(row), flush=True)
    p = ROOT / "decycling_results/finiten/r2472_lp_floor_extend_large.json"
    p.write_text(json.dumps(out, indent=2), encoding="utf-8")


if __name__ == "__main__":
    main()
