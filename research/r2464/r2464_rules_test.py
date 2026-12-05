# Test candidate second rules for blocked (n,e) pairs: landing + injectivity (n<=nmax exhaustive).
import sys, json
from collections import defaultdict, Counter
import r2464_core as C
find = C.find

def greedy(al, ks, mode):
    """mode in {'FG','BG','FGtau','firstW','suffix'}; returns ks2 or None."""
    d = al.info(ks)
    sd = C.suffix_data(al, ks)
    labs, eids, j = sd["labs"], sd["eids"], sd["jstar"]
    seg = labs[j:]
    k = len(seg) - 1
    lw = sd["lw"]
    if mode == "suffix":
        if not sd["unblocked"]: return None
        return C.apply_move(al, ks, d["G"], [eids[i] for i in range(j, len(eids))])
    if mode == "firstW":
        tau = next((i for i in range(1, k + 1) if seg[i] == lw), None)
        if tau is None or sd["t"] < tau: return None
        return C.apply_move(al, ks, d["G"], [eids[i] for i in range(j, j + tau)])
    # greedy variants
    tau = next((i for i in range(1, k + 1) if seg[i] == lw), k)
    order = list(range(1, k + 1))
    if mode == "BG":
        order = order[::-1]
    if mode == "FGtau":
        order = [i for i in order if i <= tau]
    par = {}
    def lab(i):
        return seg[i]
    for x in set(seg):
        par[x] = x
    R = []
    for i in order:
        a, b = find(par, seg[i - 1]), find(par, seg[i])
        if a != b:
            par[b] = a
            R.append(i)
    R.sort()
    return C.apply_move(al, ks, d["G"], [eids[j + i - 1] for i in R])

def run(nmax, modes):
    tot = Counter(); coll_ex = defaultdict(list)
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
                Bset = set(B); Aset = set(ks for ks in S if not S[ks]["vw"])
                tot["rec"] += 1
                tot["A"] += len(Aset); tot["B"] += len(Bset)
                if len(Aset) < len(Bset): tot["neg"] += 1
                Bstar = [ks for ks in B if S[ks]["vw"]]
                tot["Bstar"] += len(Bstar)
                for mode in modes:
                    imgs = {}
                    nmap = 0; nnone = 0; nbad = 0
                    for ks in B:
                        if not S[ks]["vw"]:
                            img = ks            # identity on A & B
                        else:
                            img = greedy(al, ks, mode)
                        if img is None:
                            nnone += 1; continue
                        d2 = al.info(img)
                        ok = d2 is not None and (not d2["vw"])
                        if not ok:
                            nbad += 1
                            if len(coll_ex[mode + "_bad"]) < 3: coll_ex[mode + "_bad"].append((n, u, v, w, items, ks, img))
                            continue
                        nmap += 1
                        if img in imgs:
                            tot["coll_" + mode] += 1
                            if len(coll_ex[mode]) < 3: coll_ex[mode].append((n, u, v, w, items, imgs[img], ks, img))
                        imgs[img] = ks
                    tot["mapped_" + mode] += nmap; tot["none_" + mode] += nnone; tot["bad_" + mode] += nbad
                    tot["B_unhandled_" + mode] += len(B) - nmap
        print("n", n, "graphs", cnt_g, flush=True)
    print(dict(tot))
    for k, v in coll_ex.items():
        for x in v:
            print(k, x)

if __name__ == "__main__":
    nmax = int(sys.argv[1]) if len(sys.argv) > 1 else 5
    modes = sys.argv[2].split(",") if len(sys.argv) > 2 else ["suffix", "FG", "BG", "FGtau", "firstW"]
    run(nmax, modes)
