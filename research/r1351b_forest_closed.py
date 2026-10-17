# -*- coding: utf-8 -*-
"""
R1351-B -- forest-family closed forms of C11 and the K22 dvision guess.

Canonical factory: build H + markers, return sympy-factorised C11.

Questions:
  (Q1) On FORESTS H (paths, stars, general trees) does C11 factor into
       w_ab * prod(1+w) * (all-positive-coefficient factor)?
  (Q2) Divisibility guess (R1351-a revised): w_ab | C11 iff H contains
       the COMPLETE K_{2,2} on {a,b,y1,y2} ({ay1,ay2,by1,by2} all in E).
       (K4 = counterexample carrier; C4-with-ab-edge = not.)

Usage: C:/.../python.exe research/r1351b_forest_closed.py
"""
import sys
sys.path.insert(0, ".")
import sympy as sp
from r1341l_second_coeff import Dg_poly


def c11(n, H, g, a, b, y1, y2):
    Dg, mH = Dg_poly(n, H, g, a, b, [y1, y2])
    ws = sp.symbols("w0:%d" % len(H))
    expr = 0
    for e, c in Dg.items():
        if e[mH] == 1 and e[mH + 1] == 1:
            t = c
            for i, ex in enumerate(e[:mH]):
                if ex:
                    t *= ws[i] ** ex
            expr += t
    return sp.expand(expr), ws


def report(name, n, H, g, a, b, y1, y2, ab_edge_idx=None):
    expr, ws = c11(n, H, g, a, b, y1, y2)
    print("=====", name)
    print("  C11 =", expr if len(str(expr)) < 400 else "<big>")
    fac = sp.factor(expr)
    print("  factor:", fac if len(str(fac)) < 700 else "<big factor>")
    if ab_edge_idx is not None and expr != 0:
        q, r = sp.div(expr, ws[ab_edge_idx])
        print("  w_ab | C11:", sp.simplify(r) == 0)
    return expr


def main():
    # P5 path 0-1-2-3-4, g=5, markers a..y2 = 0,1,2,4 (ab=(0,1) edge)
    report("P5 (0-1-2-3-4)", 6, [(0, 1), (1, 2), (2, 3), (3, 4)], 5,
           0, 1, 2, 4, ab_edge_idx=0)
    # P5 with markers 0,1,3,4:  ab=(0,1), y1=3, y2=4
    report("P5 (markers 0,1,3,4)", 6, [(0, 1), (1, 2), (2, 3), (3, 4)], 5,
           0, 1, 3, 4, ab_edge_idx=0)
    # star K1,4 centre 0, markers leaves: a=1,b=2,y1=3,y2=4; ab edge (1,2)
    # does NOT exist (star) -> use ab=(0,1)? test with a=0? Choose a=1,b=0
    report("star K1,4 (a=1,b=0,y1=3,y2=4)", 6,
           [(0, 1), (0, 2), (0, 3), (0, 4)], 5, 1, 0, 3, 4, ab_edge_idx=0)
    # double star: path a(0)-b(1)-c(2), b has leaf y1(3), c leaf? make:
    # tree: 0-1, 1-2, 1-3, 2-4 ; a=0,b=1,y1=3,y2=4
    report("tree T(012;13;24)", 6,
           [(0, 1), (1, 2), (1, 3), (2, 4)], 5, 0, 1, 3, 4,
           ab_edge_idx=0)
    # K22 complete on {a,b,y1,y2} PLUS ab edge: H = K22 ∪ {ab}
    # = edges (0,1)=ab,(0,2)=ay1,(0,3)=ay2,(1,2)=by1,(1,3)=by2
    report("K22-complete+ab (5 edges)", 5,
           [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3)], 4, 0, 1, 2, 3,
           ab_edge_idx=0)
    # control: K22 complete WITHOUT ab (4 edges)
    report("K22-complete only (4 edges)", 5,
           [(0, 2), (0, 3), (1, 2), (1, 3)], 4, 0, 1, 2, 3,
           ab_edge_idx=None)
    # C4 with ab edge (0-1-2-3-0, a=0,b=1,y1=2,y2=3) [known div True]
    report("C4 with ab", 5, [(0, 1), (1, 2), (2, 3), (0, 3)], 4,
           0, 1, 2, 3, ab_edge_idx=0)


if __name__ == "__main__":
    main()
