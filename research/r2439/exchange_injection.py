# -*- coding: utf-8 -*-
"""R2439：坏侧 (2,1)-换边注入的覆盖与碰撞（规范规则=最小合法移动；t=1）"""
import itertools
import json
import os
import random

OUT = os.path.join("decycling_results", "finiten", "r2439_exchange_injection.json")


def enumerate_forests(n, edges):
    """返回 [(mask, cls, labels, elist)]，cls 依赖三元组故先存 labels"""
    m = len(edges)
    out = []
    for mask in range(1 << m):
        parent = list(range(n))

        def find(x):
            while parent[x] != x:
                parent[x] = parent[parent[x]]
                x = parent[x]
            return x

        ok = True
        elist = []
        mm = mask
        i = 0
        while mm:
            if mm & 1:
                a, b = edges[i]
                ra, rb = find(a), find(b)
                if ra == rb:
                    ok = False
                    break
                parent[ra] = rb
                elist.append(i)
            mm >>= 1
            i += 1
        if not ok:
            continue
        lab = tuple(find(v) for v in range(n))
        out.append((mask, lab, tuple(elist)))
    return out


def cls(lab, u, v, w):
    cu, cv, cw = lab[u], lab[v], lab[w]
    if cu == cv == cw:
        return 4
    if cu == cv:
        return 1
    if cv == cw:
        return 2
    if cu == cw:
        return 3
    return 0


def labels_of(n, edges, mask):
    parent = list(range(n))

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    mm = mask
    i = 0
    while mm:
        if mm & 1:
            a, b = edges[i]
            ra, rb = find(a), find(b)
            if ra != rb:
                parent[ra] = rb
        mm >>= 1
        i += 1
    return tuple(find(v) for v in range(n))


def forest_ok(n, edges, mask):
    parent = list(range(n))

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    mm = mask
    i = 0
    while mm:
        if mm & 1:
            a, b = edges[i]
            ra, rb = find(a), find(b)
            if ra == rb:
                return False
            parent[ra] = rb
        mm >>= 1
        i += 1
    return True


def path_edges(n, edges, elist, s, t):
    adj = [[] for _ in range(n)]
    for i in elist:
        a, b = edges[i]
        adj[a].append((b, i))
        adj[b].append((a, i))
    par = {s: (None, None)}
    st = [s]
    while st:
        x = st.pop()
        for (y, i) in adj[x]:
            if y not in par:
                par[y] = (x, i)
                st.append(y)
    if t not in par:
        return None
    out = []
    cur = t
    while cur != s:
        p, i = par[cur]
        out.append(i)
        cur = p
    return out


def run(n, edges, u, v, w, cap=4000):
    m = len(edges)
    fl = enumerate_forests(n, edges)
    Fs = [(mask, lab, el) for (mask, lab, el) in fl if cls(lab, u, v, w) == 4]
    Gs = [(mask, lab, el) for (mask, lab, el) in fl if cls(lab, u, v, w) == 0]
    if not Fs or not Gs:
        return None
    bad = len(Fs) * len(Gs)
    pairs = [(F, G) for F in Fs for G in Gs]
    if len(pairs) > cap:
        rng = random.Random(7)
        pairs = rng.sample(pairs, cap)
    covered = 0
    images = {}
    for (Fm, Flab, Fel), (Gm, Glab, Gel) in pairs:
        Puv = path_edges(n, edges, Fel, u, v)
        Pvw = path_edges(n, edges, Fel, v, w)
        best = None
        # 移动 (a)：整条 P_vw 从 F 搬到 G，落在 A x B
        F2a = Fm
        for e in Pvw:
            F2a &= ~(1 << e)
        G2a = Gm
        for e in Pvw:
            G2a |= (1 << e)
        if forest_ok(n, edges, G2a):
            l2 = labels_of(n, edges, F2a)
            lg2 = labels_of(n, edges, G2a)
            if cls(l2, u, v, w) == 1 and cls(lg2, u, v, w) == 2:
                best = ((min(Pvw), -1, -1), F2a, G2a)
        for e1 in Puv:
            for e2 in Pvw:
                base = Fm & ~(1 << e1) & ~(1 << e2)
                blab = labels_of(n, edges, base)
                cu, cw = blab[u], blab[w]
                for f in Gel:
                    a, b = edges[f]
                    if not ((blab[a] == cu and blab[b] == cw) or (blab[b] == cu and blab[a] == cw)):
                        continue
                    F2 = base | (1 << f)
                    if not forest_ok(n, edges, F2):
                        continue
                    G2 = (Gm & ~(1 << f)) | (1 << e1) | (1 << e2)
                    if not forest_ok(n, edges, G2):
                        continue
                    l2 = labels_of(n, edges, F2)
                    if cls(l2, u, v, w) != 3:
                        continue
                    lg2 = labels_of(n, edges, G2)
                    if cls(lg2, u, v, w) == 4:
                        continue
                    cand = (e1, e2, f)
                    if best is None or cand < best[0]:
                        best = (cand, F2, G2)
        if best is not None:
            covered += 1
            images.setdefault((best[1], best[2]), []).append((Fm, Gm))
    coll = sum(len(x) - 1 for x in images.values())
    return {"n": n, "m": m, "u": u, "v": v, "w": w, "bad": bad, "sampled": len(pairs),
            "covered": covered, "coverage": covered / len(pairs),
            "images": len(images), "collisions": coll,
            "max_fiber": max([len(x) for x in images.values()], default=0)}


def main():
    rng = random.Random(20261201)
    rows = []
    named = []
    # 具名图
    named.append((4, [(i, j) for i in range(4) for j in range(i + 1, 4)], "K4"))
    named.append((5, [(i, j) for i in range(5) for j in range(i + 1, 5)], "K5"))
    named.append((5, [(i, j) for i in range(5) for j in range(i + 1, 5) if (i, j) != (0, 4)], "K5-e"))
    named.append((5, [(i, (i + 1) % 5) for i in range(5)], "C5"))
    named.append((6, [(i, 3 + j) for i in range(3) for j in range(3)], "K33"))
    named.append((5, [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 4), (3, 4)], "R1827"))
    for (n, edges, nm) in named:
        for (u, v, w) in list(itertools.permutations(range(n), 3))[:12]:
            r = run(n, edges, u, v, w)
            if r:
                r["graph"] = nm
                rows.append(r)
    # n=5 稀疏随机
    pairs5 = list(itertools.combinations(range(5), 2))
    for _ in range(26):
        mm = rng.randint(6, 8)
        es = rng.sample(pairs5, mm)
        for (u, v, w) in list(itertools.permutations(range(5), 3))[:8]:
            r = run(5, es, u, v, w)
            if r:
                r["graph"] = "rnd5"
                rows.append(r)
    # n=6 极稀疏随机
    pairs6 = list(itertools.combinations(range(6), 2))
    for _ in range(12):
        mm = rng.randint(7, 9)
        es = rng.sample(pairs6, mm)
        for (u, v, w) in list(itertools.permutations(range(6), 3))[:8]:
            r = run(6, es, u, v, w)
            if r:
                r["graph"] = "rnd6"
                rows.append(r)
    if not rows:
        print("no instances")
        return
    tb = sum(r["bad"] for r in rows)
    tc = sum(r["covered"] for r in rows)
    res = {"instances": len(rows), "tot_bad": tb, "tot_covered": tc,
           "coverage": tc / tb if tb else None,
           "full_instances": sum(1 for r in rows if r["coverage"] == 1.0),
           "min_coverage": min(r["coverage"] for r in rows),
           "max_fiber": max(r["max_fiber"] for r in rows),
           "total_collisions": sum(r["collisions"] for r in rows),
           "worst": sorted(rows, key=lambda r: r["coverage"])[:5]}
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    with open(OUT, "w", encoding="utf-8") as f:
        json.dump(res, f, ensure_ascii=False, indent=1)
    print(json.dumps({k: v for k, v in res.items() if k != "worst"}, ensure_ascii=False))


if __name__ == "__main__":
    main()
