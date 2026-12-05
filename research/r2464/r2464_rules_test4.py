# R2464: LERW (chronological loop-erased) simple-path rule for B* pairs: landing + injectivity.
import sys, json
from collections import defaultdict, Counter
import r2464_core as C
find = C.find


def lerw_move(al, ks):
    d = al.info(ks)
    sd = C.suffix_data(al, ks)
    seg, eids, j = sd["seg"], sd["eids"], sd["jstar"]
    if sd["unblocked"]:
        return C.apply_move(al, ks, d["G"], [eids[i] for i in range(j, len(eids))])
    path_lab = [seg[0]]
    path_edge = []            # edge index (into G list) of the step entering path_lab[i]
    for i in range(1, len(seg)):
        lab = seg[i]
        if lab == path_lab[-1]:
            continue
        if lab in path_lab:
            p = path_lab.index(lab)
            del path_lab[p + 1:]
            del path_edge[p:]
            continue
        path_lab.append(lab)
        path_edge.append(eids[j + i - 1])
    return C.apply_move(al, ks, d["G"], path_edge)


def run(nmax, out):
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
                imgs = {}
                nmap = 0; nnone = 0; nbad = 0
                for ks in B:
                    if not S[ks]["vw"]:
                        img = ks
                    else:
                        img = lerw_move(al, ks)
                    if img is None:
                        nnone += 1; continue
                    d2 = al.info(img)
                    ok = d2 is not None and (not d2["vw"]) and find(d2["pF"], u) != find(d2["pF"], v)
                    if not ok:
                        nbad += 1
                        if len(coll_ex["bad"]) < 3:
                            coll_ex["bad"].append((n, u, v, w, items, ks, img))
                        continue
                    nmap += 1
                    if img in imgs:
                        tot["coll"] += 1
                        if len(coll_ex["coll"]) < 6:
                            coll_ex["coll"].append((n, u, v, w, items, imgs[img], ks, img))
                    imgs[img] = ks
                tot["mapped"] += nmap; tot["none"] += nnone; tot["bad"] += nbad
        print("n", n, "graphs", cnt_g, dict(tot), flush=True)
    for k, v in coll_ex.items():
        for x in v:
            print(k, x)
    with open(out, "w", encoding="utf-8") as f:
        json.dump(dict(tot=dict(tot), examples={k: [list(map(str, x)) for x in v] for k, v in coll_ex.items()}), f, indent=1)


if __name__ == "__main__":
    run(int(sys.argv[1]) if len(sys.argv) > 1 else 5, "_rules_test4.json")
