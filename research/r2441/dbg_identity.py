# -*- coding: utf-8 -*-
"""debug: 逐步核对 z(G) = z(G-e) + t z(G/e) 的机制."""
import sys
import os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from dc_probe import zvec, Qof, bilin, contract, addp, shifts, trim


def show(tag, z):
    print(tag, z)


for (n, edges, terms, e) in [
    (4, [(0, 1), (1, 2), (0, 3)], (0, 1, 2), (0, 3)),
    (6, [(0, 1), (1, 2), (2, 0)], (0, 1, 2), (0, 1)),
]:
    zG = zvec(n, edges, terms)
    ed1 = [f for f in edges if tuple(sorted(f)) != tuple(sorted(e))]
    ed2, t2, n2 = contract([tuple(sorted(f)) for f in edges], terms, tuple(sorted(e)))
    u = zvec(n, ed1, terms)
    v = zvec(n2, ed2, t2) if len(set(t2)) == 3 else None
    show("G  ", zG)
    show("G-e", u)
    show("G/e", v)
    B = bilin(u, v) if v is not None else None
    print("B", B)
    recon = addp(addp(u, shifts(B, 1) if B is not None else []),
                 shifts(Qof(v), 2) if v is not None else [])
    show("recon", trim(recon))
    print("Q(G)", trim(Qof(zG)))
    print("---")
