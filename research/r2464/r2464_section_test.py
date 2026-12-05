# R2464: section test for the link-inverse principle.
# Sources X = B* (F separates u,v,w; G has a genuine v-w path).  Candidates of x: all simple paths in the
# full walk graph (labels = F-components along the genuine v-w G-path) from C_v or C_u to C_w avoiding the
# other terminal label; each gives a target T = (F u R, G - R) in A\B.
# Valid move-back of a target T: a subset R of the edges of Q' (Q' = F'-path from t' to w, t'=v or u) with
# (F' - R, G' + R) in B* and R a candidate of that pair.  beta_max(T): maximum-size valid move-back.
# Questions: (i) totality: is every source the beta_max of at least one of its candidate targets?
#            (ii) for unblocked x with suffix image T = sigma(x): is x the unique maximum?
import sys, json, itertools, os
from collections import defaultdict, Counter
import r2464_core as C
import r2464_bip as _bip
find = C.find


def max_movebacks(al, T):
    """all maximum-size valid move-backs of T; returns list of (source ks, R) and the size (or ([],0))."""
    d = al.info(T)
    if d is None:
        return [], 0
    pF, pG = d["pF"], d["pG"]
    u, v, w = al.u, al.v, al.w
    lu, lv, lw = find(pF, u), find(pF, v), find(pF, w)
    if d["vw"] or lu == lv or (lv != lw and lu != lw):
        return [], 0
    tp = v if lv == lw else u
    verts, eids = al.path(d["F"], tp, w)
    if verts is None:
        return [], 0
    Q = [d["F"][i] for i in eids]
    for r in range(len(Q), 0, -1):
        out = []
        for idx in itertools.combinations(range(len(Q)), r):
            R = [Q[i] for i in idx]
            ks2 = C.split_from_F(al, [e for e in d["F"] if e not in R])
            if ks2 is None:
                continue
            d2 = al.info(ks2)
            if d2 is None or d2["cF"] != "n" or not d2["vw"]:
                continue
            cands = _bip.candidates(al, ks2)
            hit = [c for c in cands if c[0] == T and tuple(sorted(c[1])) == tuple(sorted(R))]
            if hit:
                out.append((ks2, R))
        if out:
            return out, r
    return [], 0


def run(nmax, sample_every, out):
    tot = Counter()
    wit = defaultdict(list)
    for n in range(3, nmax + 1):
        cnt_g = 0
        for gi, items in enumerate(C.multigraphs(n, 2 * n - 2, 2)):
            if gi % sample_every[n]:
                continue
            cnt_g += 1
            for (u, v, w) in [(u, v, w) for u in range(n) for v in range(n) for w in range(n)
                              if len({u, v, w}) == 3 and u < w]:
                al = C.Alpha(n, items, u, v, w)
                if al.cl != "e":
                    continue
                S, A, B = al.sets()
                Bstar = [ks for ks in B if S[ks]["vw"]]
                tot["rec"] += 1
                tot["Bstar"] += len(Bstar)
                cand = {ks: _bip.candidates(al, ks) for ks in Bstar}
                covered = set()
                covered_tie = set()
                sig_checked = 0
                for ks in Bstar:
                    sd = C.suffix_data(al, ks)
                    sigT = None
                    if sd["unblocked"]:
                        sigT = C.apply_move(al, ks, S[ks]["G"],
                                            [sd["eids"][i] for i in range(sd["jstar"], len(sd["eids"]))])
                    for (T, R) in cand[ks]:
                        mb, r = max_movebacks(al, T)
                        srcs = set(x[0] for x in mb)
                        if ks in srcs:
                            if len(srcs) == 1:
                                covered.add(ks)
                            else:
                                covered_tie.add(ks)
                        if T == sigT and sigT is not None:
                            sig_checked += 1
                            if srcs != {ks}:
                                tot["sigma_not_unique_max"] += 1
                                if len(wit["sigma"]) < 3:
                                    wit["sigma"].append((n, u, v, w, items, ks, [list(map(str, x)) for x in mb]))
                    if not cand[ks]:
                        tot["no_candidates"] += 1
                unc = [ks for ks in Bstar if ks not in covered and ks not in covered_tie]
                only_tie = [ks for ks in Bstar if ks not in covered and ks in covered_tie]
                tot["uncovered"] += len(unc)
                tot["only_tie"] += len(only_tie)
                tot["sig_checked"] += sig_checked
                if unc:
                    tot["rec_uncovered"] += 1
                    if len(wit["uncovered"]) < 6:
                        wit["uncovered"].append((n, u, v, w, items, [list(map(str, ks)) for ks in unc],
                                                 [[list(map(str, c[0])) for c in cand[ks]] for ks in unc]))
                if only_tie and len(wit["tie"]) < 4:
                    wit["tie"].append((n, u, v, w, items, [list(map(str, ks)) for ks in only_tie]))
        print("n", n, "graphs", cnt_g, dict(tot), flush=True)
    for k, v in wit.items():
        for x in v:
            print(k, x)
    with open(out, "w", encoding="utf-8") as f:
        json.dump(dict(tot=dict(tot), wit={k: [list(map(str, x)) for x in v] for k, v in wit.items()}), f, indent=1)


if __name__ == "__main__":
    nmax = int(sys.argv[1]) if len(sys.argv) > 1 else 5
    ev = {3: 1, 4: 1, 5: int(sys.argv[2]) if len(sys.argv) > 2 else 20, 6: 200}
    run(nmax, ev, os.path.join("..", "..", "decycling_results", "finiten", "r2464_section_test.json"))
