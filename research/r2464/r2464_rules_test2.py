# R2464: test simple-path (walk-graph) rules for B* pairs: landing + injectivity (exhaustive n<=nmax).
# For (F,G) in B* (F separates u,v,w; G has a genuine v-w path P) with walk x_0..x_k from j*,
# walk-graph W has vertices = F-component labels and one edge per walk step between distinct labels.
# A simple path in W from lambda_0 to C_w gives R (walk edges); F u R forest, G - R forest,
# u !~_F v, v !~_G w, cl(F u R) in {b,c}.  Unblocked <=> W itself is a simple path (R = full suffix).
import sys, json, os
from collections import defaultdict, Counter, deque
import r2464_core as C
find = C.find


def walk_edges(sd):
    seg = sd["seg"]
    verts = sd["verts"][sd["jstar"]:]
    out = []
    for i in range(1, len(seg)):
        if seg[i - 1] != seg[i]:
            out.append((i, seg[i - 1], seg[i], verts[i - 1], verts[i]))
    return out


def canon_path(WE, s, t, mode):
    """canonical simple path in walk graph from s to t.
    mode 'dfslex': lexicographically smallest edge-index sequence (DFS, smallest index first);
    mode 'bfslex' / 'bl': shortest, with lexicographically smallest / largest edge-index sequence."""
    adj = defaultdict(list)
    for (i, a, b, va, vb) in WE:
        adj[a].append((b, i))
        adj[b].append((a, i))
    if mode == "dfslex":
        seen = set([s])
        chosen = []

        def dfs(x):
            if x == t:
                return True
            for (y, i) in sorted(adj[x], key=lambda z: z[1]):
                if y in seen:
                    continue
                seen.add(y)
                chosen.append(i)
                if dfs(y):
                    return True
                chosen.pop()
            return False

        ok = dfs(s)
        return chosen if ok else None
    cmp = min if mode == "bfslex" else max
    # layer-by-layer BFS: best[x] = best edge sequence of minimal length reaching x
    best = {s: ()}
    frontier = [s]
    while frontier and t not in best:
        cand = {}
        for x in frontier:
            for (y, i) in adj[x]:
                if y in best and y != s:
                    continue
                seq = best[x] + (i,)
                if y not in cand or len(seq) < len(cand[y]) or (len(seq) == len(cand[y]) and
                                                                 ((mode == "bfslex" and seq < cand[y]) or (mode == "bl" and seq > cand[y]))):
                    cand[y] = seq
        for y, seq in cand.items():
            best[y] = seq
        frontier = list(cand.keys())
    return list(best[t]) if t in best else None


def sp_move(al, ks, mode):
    d = al.info(ks)
    sd = C.suffix_data(al, ks)
    if sd["unblocked"]:
        return C.apply_move(al, ks, d["G"], [sd["eids"][i] for i in range(sd["jstar"], len(sd["eids"]))])
    WE = walk_edges(sd)
    ids = canon_path(WE, sd["seg"][0], sd["lw"], mode)
    if ids is None:
        return None
    eidx = [sd["eids"][sd["jstar"] + i - 1] for i in ids]
    return C.apply_move(al, ks, d["G"], eidx)


def run(nmax, modes, out):
    tot = Counter()
    coll_ex = defaultdict(list)
    for n in range(3, nmax + 1):
        cnt_g = 0
        for items in C.multigraphs(n, 2 * n - 2, 2):
            cnt_g += 1
            for (u, v, w) in [(u, v, w) for u in range(n) for v in range(n) for w in range(n)
                              if len({u, v, w}) == 3 and u < w]:
                al = C.Alpha(n, items, u, v, w)
                if al.cl != "e":
                    continue
                S, A, B = al.sets()
                Aset = set(ks for ks in S if (find(S[ks]["pF"], u) != find(S[ks]["pF"], v)) and not S[ks]["vw"])
                tot["rec"] += 1
                tot["A"] += len(Aset); tot["B"] += len(B)
                if len(Aset) < len(B):
                    tot["neg"] += 1
                Bstar = [ks for ks in B if S[ks]["vw"]]
                tot["Bstar"] += len(Bstar)
                tot["blocked"] += sum(1 for ks in Bstar if not C.suffix_data(al, ks)["unblocked"])
                for mode in modes:
                    imgs = {}
                    nmap = 0; nnone = 0; nbad = 0
                    for ks in B:
                        if not S[ks]["vw"]:
                            img = ks
                        else:
                            img = sp_move(al, ks, mode)
                        if img is None:
                            nnone += 1; continue
                        d2 = al.info(img)
                        ok = d2 is not None and (not d2["vw"]) and find(d2["pF"], u) != find(d2["pF"], v)
                        if not ok:
                            nbad += 1
                            if len(coll_ex[mode + "_bad"]) < 3:
                                coll_ex[mode + "_bad"].append((n, u, v, w, items, ks, img))
                            continue
                        nmap += 1
                        if img in imgs:
                            tot["coll_" + mode] += 1
                            if len(coll_ex[mode]) < 4:
                                coll_ex[mode].append((n, u, v, w, items, imgs[img], ks, img))
                        imgs[img] = ks
                    tot["mapped_" + mode] += nmap; tot["none_" + mode] += nnone; tot["bad_" + mode] += nbad
        print("n", n, "graphs", cnt_g, dict(tot), flush=True)
    for k, v in coll_ex.items():
        for x in v:
            print(k, x)
    with open(out, "w", encoding="utf-8") as f:
        json.dump(dict(tot=dict(tot), examples={k: [list(map(str, x)) for x in v] for k, v in coll_ex.items()}), f, indent=1)


if __name__ == "__main__":
    nmax = int(sys.argv[1]) if len(sys.argv) > 1 else 5
    modes = sys.argv[2].split(",") if len(sys.argv) > 2 else ["bfslex", "dfslex", "bl"]
    out = sys.argv[3] if len(sys.argv) > 3 else "_rules_test2.json"
    run(nmax, modes, out)
