# -*- coding: utf-8 -*-
"""R1070: the pseudoforest-free LDP rate psi(lambda) as a standalone identity.

Claim (equivalent to theorem B, but c-free):
    -lim (1/k) log P(G(k,lambda/k) is a pseudoforest) = psi(lambda)
       = lambda/2 - log lambda - 1/(2 lambda),
valid for lambda >= 1, with an exact CUBIC critical zero:
    psi(1) = psi'(1) = psi''(1) = 0,  psi'''(1) = 1  =>  psi = (lambda-1)^3/6 + O((lambda-1)^4).
(The cubic vanishing is the classical excess = Theta(eps^3 n) scaling.)

Machine: the K=400 full-xi grid of g(xi) = (1/k) log N0_pf(k, xi k):
    (1/k) log P(G(k,lambda/k) pf) = M(lambda) - lambda/2,
    M(lambda) = max_xi [ ghat(xi) + xi log lambda ],  ghat = g - xi log k.

ASCII-only source (D-79); output via decycling.paths.out (D-56).
"""
import json
import math
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from decycling.paths import out                                   # noqa: E402

SRC = ROOT / "decycling_results" / "finiten" / "pf_n0_rate_large.json"


def psi(lam):
    return lam / 2 - math.log(lam) - 1.0 / (2 * lam)


def main():
    rows = {int(r["k"]): (np.asarray(r["xi"]), np.asarray(r["g"]))
            for r in json.loads(SRC.read_text(encoding="utf-8"))["rows"]}
    lam_list = [1.05, 1.1, 1.2, 1.3, 1.5, 1.75, 2.0, 2.5, 3.0]
    outj = {"rows": []}
    print(" lam    cubic-law (lam-1)^3/6   psi(lam)   |  k=400 measured M-lam/2  diff")
    for k in (400, 200, 100):
        xi, g = rows[k]
        ghat = g - xi * math.log(k)
        for lam in lam_list:
            h = ghat + xi * math.log(lam)
            m = float(h.max())
            meas = m - lam / 2
            print("  %4.2f   %+.6f            %+.6f    | k=%3d  %+.6f            %+.2e"
                  % (lam, (lam - 1) ** 3 / 6, psi(lam), k, meas, meas - (-psi(lam))),
                  flush=True)
            outj["rows"].append({"k": k, "lambda": lam, "cubic": (lam - 1) ** 3 / 6,
                                 "psi": psi(lam), "measured_minus": meas,
                                 "diff": meas - (-psi(lam)),
                                 "xi_argmax": float(xi[int(np.argmax(h))]),
                                 "xi_pred": 1 - 1 / (2 * lam)})
    # Taylor check of the cubic zero
    import sympy as sp
    L = sp.symbols("L", positive=True)
    ps = L / 2 - sp.log(L) - 1 / (2 * L)
    ser = sp.series(ps, L, 1, 5).removeO().expand()
    print("\n[sympy] psi Taylor at lambda=1:", sp.simplify(ser), flush=True)
    outj["taylor"] = str(sp.simplify(ser))
    p = out("finiten", "pf_rate_psi.json")
    Path(p).write_text(json.dumps(outj, indent=0, default=float), encoding="utf-8")
    print("-> " + str(p), flush=True)


if __name__ == "__main__":
    main()
