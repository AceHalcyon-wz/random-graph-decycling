# -*- coding: utf-8 -*-
"""Exact gate for fixed-pattern sparsity in G(n,c/n)."""
import json
import sys
from fractions import Fraction
from pathlib import Path

import sympy as sp

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))


def main():
    n = sp.symbols("n", integer=True, positive=True)
    c = sp.symbols("c", positive=True)
    rows = []
    for v in range(3, 11):
        for e in range(v - 1, v + 3):
            falling = sp.prod(n - i for i in range(v))
            expr = falling * (c / n) ** e * (1 - c / n) ** (sp.binomial(v, 2) - e)
            ratio = sp.cancel(expr / (c ** e * n ** (v - e)))
            limit = sp.limit(ratio, n, sp.oo)
            rows.append({"v":v,"e":e,"exponent":v-e,"limit_ratio":str(limit)})
            assert sp.simplify(limit - 1) == 0
    controls = []
    for name,v,e,expected in (("tree",5,4,1),("unicyclic",5,5,0),("bicyclic",5,6,-1)):
        falling = sp.prod(n-i for i in range(v))
        expr = falling*(c/n)**e*(1-c/n)**(sp.binomial(v,2)-e)
        ratio = sp.cancel(expr/(c**e*n**(v-e)))
        lim = sp.limit(ratio,n,sp.oo)
        controls.append({"name":name,"v":v,"e":e,"exponent":v-e,"limit_ratio":str(lim)})
        assert sp.simplify(lim-1)==0
        assert v-e==expected
    out={"rows":rows,"controls":controls}
    p=ROOT/"decycling_results/finiten/r2472_pattern_sparsity_gate.json"
    p.write_text(json.dumps(out,indent=2),encoding="utf-8")
    print(json.dumps(out),flush=True)


if __name__ == "__main__":
    main()
