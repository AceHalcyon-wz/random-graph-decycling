# -*- coding: utf-8 -*-
"""
R1351-A -- full polynomials of C11 / A / B on canonical configurations.

Print the complete coefficient dictionaries (H-edge polynomial basis) for
a few small canonical graphs so the generating pattern of C11 can be
inspected by hand:
  K4 (all four markers), C4, path P4, star K1,3.

Usage: python research/r1351a_c11_closed.py
"""
import sys
import itertools

sys.path.insert(0, ".")
sys.path.insert(0, "..")
from r1349f_budget2 import build_parts  # noqa: E402
from r1341l_second_coeff import Dg_poly    # noqa: E402


def c11_full(n, H, g, a, b, y1, y2):
    Dg, mH = Dg_poly(n, H, g, a, b, [y1, y2])
    key = {}
    for e, c in Dg.items():
        if e[mH] == 1 and e[mH + 1] == 1:
            if c != 0:
                key[e[:mH]] = key.get(e[:mH], 0) + c
    return {k: v for k, v in key.items() if v != 0}


def show(name, n, H, g, a, b, y1, y2):
    C = c11_full(n, H, g, a, b, y1, y2)
    PC, PS, PB, NA, NB = build_parts(n, H, g, a, b, y1, y2)
    print(f"===== {name}: H={H} g={g} a,b=({a},{b}) y1,y2=({y1},{y2})")
    print("  C11 nonzero terms (count={}):".format(len(C)))
    for k in sorted(C):
        print("   ", k, "->", C[k])
    from r1349f_budget2 import norm
    A = norm({k: PC.get(k, 0) + PS.get(k, 0) - NA.get(k, 0)
              for k in set(PC) | set(PS) | set(NA)})
    B = norm({k: PB.get(k, 0) - NB.get(k, 0)
              for k in set(PB) | set(NB)})
    print("  A count:", len(A), " min:", min(A.values()))
    print("  B count:", len(B), " min:", min(B.values()))
    print("  A+B == C11 (as dicts):", 
          {k: A.get(k, 0) + B.get(k, 0) for k in sorted(set(A) | set(B))}
          == C)
    return C


def main():
    # K4 on vertices 0..3, g = 4
    H = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]
    show("K4 markers=0123", 5, H, 4, 0, 1, 2, 3)
    # C4 = (0-1,1-2,2-3,3-0), g=4
    H = [(0, 1), (1, 2), (2, 3), (0, 3)]
    show("C4=0123 cycle", 5, H, 4, 0, 1, 2, 3)
    # path 0-1-2-3
    H = [(0, 1), (1, 2), (2, 3)]
    show("P4 path", 5, H, 4, 0, 1, 2, 3)
    # star centre 0 with leaves 1,2,3
    H = [(0, 1), (0, 2), (0, 3)]
    show("K1,3 star", 5, H, 4, 1, 2, 3, 0)


if __name__ == "__main__":
    main()
