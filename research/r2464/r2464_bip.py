# R2464: bipartite structure B* <-> A\B for one bucket, with link-inverse beta.
# Candidate targets of x in B*: all simple paths in the FULL walk graph (labels = F-components along the
# genuine v-w G-path P, steps between distinct labels) from a terminal label (C_v or C_u) to C_w that do not
# pass through the other terminal label.  Each such path R (walk edges) gives T=(F u R, G - R) in A\B.
# beta(T): Q' = F'-path from t' to w (t'=v if cl(F')=b else u); c = G'-component; x0* = last vertex of Q'
# in c(v); on the tail, links = edges with different G'-components; canonical simple path in the link
# multigraph from c(v) to c(w); move it back.  Report for each x the candidates T with beta(T)=x.
import sys, itertools
from collections import defaultdict, deque
import r2464_core as C
find = C.find


def full_walk(al, ks):
    d = al.info(ks)
    pF = d["pF"]
    verts, eids = al.path(d["G"], al.v, al.w)
    labs = [find(pF, x) for x in verts]
    return d, verts, eids, labs


def all_simple_paths(edges, s, t, forbid):
    """edges: list of (id, a, b). simple paths (by label sequence) from s to t avoiding labels in forbid."""
    adj = defaultdict(list)
    for (i, a, b) in edges:
        adj[a].append((b, i)); adj[b].append((a, i))
    res = []
    def dfs(x, seen, ids):
        if x == t:
            res.append(list(ids)); return
        for (y, i) in adj[x]:
            if y in seen or y in forbid:
                continue
            seen.add(y); ids.append(i)
            dfs(y, seen, ids)
            ids.pop(); seen.discard(y)
    dfs(s, {s}, [])
    return res


def candidates(al, ks):
    d, verts, eids, labs = full_walk(al, ks)
    pF = d["pF"]
    lu, lv, lw = find(pF, al.u), find(pF, al.v), find(pF, al.w)
    labset = sorted(set(labs))
    rep = {}
    for x, l in zip(verts, labs):
        rep.setdefault(l, x)
    term = {lv: lu, lu: lv}
    out = []
    for i in range(1, len(labs)):
        if labs[i] != labs[i - 1]:
            pass
    edges = [(i, labs[i - 1], labs[i]) for i in range(1, len(labs)) if labs[i - 1] != labs[i]]
    for start in (lv, lu):
        for ids in all_simple_paths(edges, start, lw, {term[start]}):
            R = [eids[i - 1] for i in ids]
            ks2 = C.apply_move(al, ks, d["G"], R)
            if ks2 is None:
                continue
            out.append((ks2, tuple(sorted(d["G"][i] for i in R))))
    return out


def link_beta(al, T, mode):
    d = al.info(T)
    pF, pG = d["pF"], d["pG"]
    u, v, w = al.u, al.v, al.w
    lu, lv, lw = find(pF, u), find(pF, v), find(pF, w)
    if lv == lw or lu == lv:
        return None
    tp = v if lv == lw else u
    verts, eids = al.path(d["F"], tp, w)
    if verts is None:
        return None
    c = lambda x: find(pG, x)
    cv = c(v)
    idx = [i for i, x in enumerate(verts) if c(x) == cv]
    if not idx:
        return None
    s0 = idx[-1]
    tail = verts[s0:]
    # component sequence along the tail
    seq = [c(x) for x in tail]
    edges = [(i, seq[i - 1], seq[i]) for i in range(1, len(seq)) if seq[i - 1] != seq[i]]
    if mode == "all":
        # take all links if they form a simple chain
        comp = [seq[0]]
        ok = True
        ids = []
        for i in range(1, len(seq)):
            if seq[i] != seq[i - 1]:
                ids.append(i)
                if seq[i] in comp:
                    ok = False
                comp.append(seq[i])
        if not ok:
            return "multi"
        R = [d["F"][eids[i]] for i in ids]
    elif mode == "last":
        # greedy backwards: from w, repeatedly jump to the last position whose component equals current,
        # take the link entering it
        ids = []
        cur = len(seq) - 1
        while cur > 0:
            # find first index j <= cur such that seq[j] == seq[cur] and the edge j-1->j is a link
            j = cur
            while j > 0 and seq[j - 1] == seq[j]:
                j -= 1
            if j == 0:
                break
            ids.append(j)
            # move to the last position < j whose component equals seq[j-1]
            k = j - 1
            # jump back to the first occurrence of that component block? use last index with same comp before j
            cand = [i for i in range(j - 1, -1, -1) if seq[i] == seq[j - 1]]
            cur = cand[0] if cand else 0
        ids = sorted(set(ids))
        R = [d["F"][eids[i]] for i in ids]
    Rk = C.split_from_F(al, [e for i, e in enumerate(d["F"]) if e not in R or R.count(e) == 0] )
    # careful multiset removal
    Fl = list(d["F"])
    for e in R:
        Fl.remove(e)
    ks2 = C.split_from_F(al, Fl)
    if ks2 is None:
        return None
    d2 = al.info(ks2)
    if d2 is None or d2["cF"] != "n" or not d2["vw"]:
        return ("invalid", ks2)
    return ks2


def main():
    items = (((0, 1), 1), ((0, 2), 1), ((0, 3), 1), ((0, 4), 1), ((1, 2), 1), ((1, 3), 1))
    al = C.Alpha(5, items, 2, 4, 3)
    S, A, B = al.sets()
    names = ["a", "b", "c", "d", "e", "f"]
    fm = lambda ks: "".join(names[i] for i, k in enumerate(ks) if k)
    gm = lambda ks: "".join(names[i] for i, k in enumerate(ks) if not k)
    Bstar = [ks for ks in B if S[ks]["vw"]]
    for ks in sorted(Bstar):
        d, verts, eids, labs = full_walk(al, ks)
        print("x=%-6s G=%-8s walk(labels)=%s  cands: %s" % (fm(ks), gm(ks), labs, [(fm(t), len(R)) for (t, R) in candidates(al, ks)]))
    print("targets A\\B:")
    for ks in sorted(S):
        d = S[ks]
        if not d["vw"] and find(d["pF"], al.u) != find(d["pF"], al.v) and d["cF"] != "n":
            b = link_beta(al, ks, "last")
            print("T=%-6s G=%-8s clF=%s beta_last -> %s" % (fm(ks), gm(ks), d["cF"], (fm(b) if isinstance(b, tuple) and all(isinstance(x,int) for x in b) else b)))


if __name__ == "__main__":
    main()
