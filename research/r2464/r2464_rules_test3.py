# R2464: suffix map is injective on its domain; EX (full-walk with cycle ejection) rule test.
# Exhaustive over connected loopless multigraphs (mult<=2, m<=2n-2), terminal triples with cl(alpha)=e.
import sys, json, os
from collections import defaultdict, Counter, deque
import r2464_core as C
find, union = C.find, C.union


def suffix_move(al, ks, mode):
    """mode 'suffix': blocked -> None. mode 'EX': move all suffix walk edges into F in walk order;
    an edge closing a cycle ejects all ORIGINAL F-edges of the cycle path; if the cycle path has no
    original F-edge the edge is skipped.  Returns ks2."""
    d = al.info(ks)
    sd = C.suffix_data(al, ks)
    G = d["G"]
    F = list(d["F"])
    j, eids = sd["jstar"], sd["eids"]
    seq = [G[eids[i]] for i in range(j, len(eids))]
    if mode == "suffix":
        if not sd["unblocked"]:
            return None
        return C.apply_move(al, ks, G, [eids[i] for i in range(j, len(eids))])
    # EX
    Fset = list(F)
    isF = [True] * len(Fset)      # original F-edges currently kept
    Gcur = list(G)
    for e in seq:
        par = C.forest(al.n, Fset)          # current F-side is a forest by construction
        a, b = find(par, e[0]), find(par, e[1])
        if a != b:
            Fset.append(e)
            isF.append(False)
            Gcur.remove(e)
            continue
        # cycle path in current forest Fset from e[0] to e[1]
        parent = {e[0]: None}
        adjv = defaultdict(list)
        for idx, (x, y) in enumerate(Fset):
            adjv[x].append((y, idx)); adjv[y].append((x, idx))
        dq = deque([e[0]])
        while dq and e[1] not in parent:
            x = dq.popleft()
            for (y, idx) in adjv[x]:
                if y not in parent:
                    parent[y] = (x, idx)
                    dq.append(y)
        if e[1] not in parent:
            return None
        path = []
        x = e[1]
        while parent[x] is not None:
            px, idx = parent[x]
            path.append(idx)
            x = px
        orig = [idx for idx in path if isF[idx]]
        ej = [Fset[idx] for idx in orig]
        if not orig or C.forest(al.n, Gcur + ej) is None:
            continue                      # skip
        drop = set(orig)
        Fset = [ed for i, ed in enumerate(Fset) if i not in drop]
        isF = [v for i, v in enumerate(isF) if i not in drop]
        Fset.append(e)
        isF.append(False)
        Gcur = Gcur + ej
        Gcur.remove(e)
    return C.split_from_F(al, Fset)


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
                            img = suffix_move(al, ks, mode)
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
    modes = sys.argv[2].split(",") if len(sys.argv) > 2 else ["suffix", "EX"]
    run(nmax, modes, "_rules_test3.json")
