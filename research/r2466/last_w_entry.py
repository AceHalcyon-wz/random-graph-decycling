#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""Last entry into C_w: a canonical one-edge pure move for (n,b/e) sources."""
import os
import sys
from collections import defaultdict

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
sys.path.insert(0, ROOT)
from research.r2464 import r2464_core as C  # noqa: E402


def last_w_entry(al, ks):
    d = al.info(ks)
    if d is None or d["cF"] != "n" or not d["vw"]:
        return None, "not_source"
    P = al.path(d["G"], al.v, al.w)
    if P is None:
        return None, "no_path"
    verts, eids = P
    labs = [C.find(d["pF"], x) for x in verts]
    lw = C.find(d["pF"], al.w)
    js = [j for j in range(1, len(verts)) if labs[j] == lw and labs[j - 1] != lw]
    if not js:
        return None, "no_entry"
    j = max(js)
    # last entry implies suffix labels all equal lw
    if any(x != lw for x in labs[j:]):
        return None, "not_last_entry"
    img = C.apply_move(al, ks, d["G"], [eids[j - 1]])
    d2 = al.info(img) if img is not None else None
    if d2 is None:
        return None, "invalid"
    if C.find(d2["pF"], al.u) == C.find(d2["pF"], al.v):
        return None, "uv_connected"
    if C.find(d2["pG"], al.v) == C.find(d2["pG"], al.w):
        return None, "vw_still"
    if d2["cF"] == "n" and d2["cG"] == "n":
        # still in A cap B, not in A\B; allowed only if source not in A cap B?
        pass
    return img, "ok"


def audit(al, S):
    sources = [ks for ks, d in S.items() if d["cF"] == "n" and d["vw"]]
    imgs = defaultdict(list)
    counts = defaultdict(int)
    for ks in sources:
        img, why = last_w_entry(al, ks)
        counts[why] += 1
        if img is not None:
            imgs[img].append(ks)
    coll = {img: srcs for img, srcs in imgs.items() if len(srcs) > 1}
    return len(sources), len(imgs), coll, counts


def witness():
    items = (((0, 1), 1), ((0, 2), 1), ((0, 3), 1), ((0, 4), 1),
             ((1, 2), 1), ((2, 4), 1))
    al = C.Alpha(5, items, 3, 1, 4)
    S, A, B = al.sets()
    print("witness S,A,B", len(S), len(A), len(B), "B*",
          sum(1 for ks in B if S[ks]["vw"]))
    ns, ni, coll, counts = audit(al, S)
    print("sources", ns, "images", ni, "collisions", len(coll), counts)
    for img, srcs in list(coll.items())[:5]:
        print("COLL", srcs, "->", img)
        for ks in srcs:
            print(" src", ks, S[ks]["cF"], S[ks]["cG"], S[ks]["F"])


def main():
    witness()
    for n in (3, 4):
        tot = defaultdict(int)
        first_coll = None
        for items in C.multigraphs(n, 2 * n - 2, 2):
            for u in range(n):
                for v in range(n):
                    for w in range(n):
                        if len({u, v, w}) != 3 or u >= w:
                            continue
                        al = C.Alpha(n, items, u, v, w)
                        if al.cl != "e":
                            continue
                        S, A, B = al.sets()
                        ns, ni, coll, counts = audit(al, S)
                        tot["rec"] += 1
                        tot["src"] += ns
                        tot["img"] += ni
                        tot["coll_buckets"] += len(coll)
                        tot["coll_pairs"] += sum(len(x) - 1 for x in coll.values())
                        for k, val in counts.items():
                            tot[k] += val
                        if coll and first_coll is None:
                            first_coll = (n, items, (u, v, w), coll)
        print("n", n, dict(tot))
        if first_coll:
            print("first coll", first_coll[:3], list(first_coll[3].items())[:1])


if __name__ == "__main__":
    main()
