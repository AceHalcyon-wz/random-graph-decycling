# -*- coding: utf-8 -*-
"""R2464 gate: suffix-map injectivity (Theorem A), blocked structure, rule no-gos, and the
pure-move no-go (Theorem B) for the bucket-level injection B* -> A\\B behind tau_alpha = 2(|A|-|B|).

Objects (per bucket = loopless connected multigraph alpha, mult<=2, m<=2n-2; ordered terminal triple
(u,v,w), u<w, with cl(alpha)=e):
  S = ordered splits (F,G), F uplus G = alpha, both forests.
  B = {F separates u,v,w};  B* = {B-elements whose G has a genuine v-w path}.
  A = {(F,G) in S: u !~_F v and v !~_G w};   identity  tau_alpha = 2(|A|-|B|).
  suffix map sigma on B*: walk v..w in G labelled by F-components, j* = last {C_u,C_v} visit,
     move the suffix from j* into F (defined iff suffix labels are pairwise distinct).
Sections
  [E1] two-engine check: main engine (r2464_core) vs independent bitmask / BFS engine, n<=4 and witness.
  [E2] suffix map at n<=5 (exhaustive): identity, landing, collisions; blocked types.
  [E3] rule no-gos at n<=5: FG, BG, firstW, LERW, EX, SP-bfslex, SP-dfslex.
  [E4] controls: naive full-suffix move must give landing violations; wrong A definition must be detected.
  [E5] pure-move matching: walk-simple-path adjacency at n<=5; general (all R <= G) adjacency at n<=4.
  [E6] witness bucket: general candidate sets, Hall deficiency, exchange bijection.
Usage: python r2464_bucket_gate.py [nmax]   (default 5)
"""
import sys, os, json, time, itertools
from collections import Counter, defaultdict
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import r2464_core as C
import r2464_bip as BIP
import r2464_rules_test as RT
import r2464_rules_test2 as R2
import r2464_rules_test3 as R3
import r2464_rules_test4 as R4
import r2464_matching_test as MT
find = C.find

AS = {"n", "b", "c"}
BS = {"n", "a", "c"}
WITNESS = (((0, 1), 1), ((0, 2), 1), ((0, 3), 1), ((0, 4), 1), ((1, 2), 1), ((2, 4), 1))
WUVW = (3, 1, 4)
OUT = os.path.join(HERE, "..", "..", "decycling_results", "finiten", "r2464_bucket_pure_move_nogo.json")


# ---------------------------------------------------------------- independent engine
def _acyclic(n, edges):
    adj = [[] for _ in range(n)]
    for eid, (i, j) in enumerate(edges):
        adj[i].append((j, eid))
        adj[j].append((i, eid))
    seen = [0] * n
    for s in range(n):
        if seen[s]:
            continue
        seen[s] = 1
        stack = [(s, -1)]
        while stack:
            x, pe = stack.pop()
            for (y, eid) in adj[x]:
                if eid == pe:
                    continue
                if seen[y]:
                    return False
                seen[y] = 1
                stack.append((y, eid))
    return True


def _comp(n, edges):
    adj = [[] for _ in range(n)]
    for (i, j) in edges:
        adj[i].append(j)
        adj[j].append(i)
    lab = [-1] * n
    c = 0
    for s in range(n):
        if lab[s] >= 0:
            continue
        lab[s] = c
        dq = [s]
        for x in dq:
            for y in adj[x]:
                if lab[y] < 0:
                    lab[y] = c
                    dq.append(y)
        c += 1
    return lab


def _cls(l, u, v, w):
    a, b, c = l[u] == l[v], l[v] == l[w], l[u] == l[w]
    if not a and not b and not c:
        return "n"
    if a and not b:
        return "a"
    if b and not a:
        return "b"
    if c and not a:
        return "c"
    return "e"


def indep_sets(n, items, u, v, w):
    copies = [p for (p, m) in items for _ in range(m)]
    M = len(copies)
    out = {}
    for mask in range(1 << M):
        F = [copies[i] for i in range(M) if mask >> i & 1]
        G = [copies[i] for i in range(M) if not (mask >> i & 1)]
        if not _acyclic(n, F) or not _acyclic(n, G):
            continue
        lF, lG = _comp(n, F), _comp(n, G)
        out[tuple(sorted(F))] = (_cls(lF, u, v, w), _cls(lG, u, v, w), lG[v] == lG[w])
    return out


def main_sets(al):
    S, A, B = al.sets()
    out = {}
    for ks in S:
        d = S[ks]
        out[tuple(sorted(d["F"]))] = (d["cF"], d["cG"], d["vw"])
    return S, out


# ---------------------------------------------------------------- helpers
def in_AB(al, d):
    return d is not None and (not d["vw"]) and find(d["pF"], al.u) != find(d["pF"], al.v)


def rule_test(al, B, S, fn):
    """identity on A&B, rule on B*. returns dict(mapped, none, bad, coll, first_coll)"""
    imgs = {}
    r = dict(mapped=0, none=0, bad=0, coll=0, first_coll=None, first_bad=None)
    for ks in B:
        img = ks if not S[ks]["vw"] else fn(al, ks)
        if img is None:
            r["none"] += 1
            continue
        d2 = al.info(img)
        if not in_AB(al, d2):
            r["bad"] += 1
            if r["first_bad"] is None:
                r["first_bad"] = [ks, img]
            continue
        r["mapped"] += 1
        if img in imgs:
            r["coll"] += 1
            if r["first_coll"] is None:
                r["first_coll"] = [imgs[img], ks, img]
        imgs[img] = ks
    return r


def general_candidates(al, ks):
    """all pure-move targets: R <= G nonempty with (F u R, G - R) in A\\B (as sorted F'-edge tuples)."""
    d = al.info(ks)
    G = list(d["F"])
    Gc = list(d["G"])
    u, v, w = al.u, al.v, al.w
    out = set()
    for r in range(1, len(Gc) + 1):
        for idx in itertools.combinations(range(len(Gc)), r):
            R = [Gc[i] for i in idx]
            F2 = G + R
            pF2 = C.forest(al.n, F2)
            if pF2 is None:
                continue
            drop = set(idx)
            G2 = [Gc[i] for i in range(len(Gc)) if i not in drop]
            pG2 = C.forest(al.n, G2)
            if pG2 is None:
                continue
            if find(pF2, u) == find(pF2, v) or find(pG2, v) == find(pG2, w):
                continue
            if C.cl_of(pF2, u, v, w) == "n":
                continue
            out.add(tuple(sorted(F2)))
    return out


# ---------------------------------------------------------------- main pass
def run(nmax):
    t0 = time.time()
    tot = Counter()
    wit = defaultdict(list)
    rules = {"FG": lambda a, k: RT.greedy(a, k, "FG"),
             "BG": lambda a, k: RT.greedy(a, k, "BG"),
             "firstW": lambda a, k: RT.greedy(a, k, "firstW"),
             "LERW": R4.lerw_move,
             "EX": lambda a, k: R3.suffix_move(a, k, "EX"),
             "SPbfs": lambda a, k: R2.sp_move(a, k, "bfslex"),
             "SPdfs": lambda a, k: R2.sp_move(a, k, "dfslex")}
    for name in rules:
        tot["coll_" + name] = 0
    for n in range(3, nmax + 1):
        for gi, items in enumerate(C.multigraphs(n, 2 * n - 2, 2)):
            for (u, v, w) in [(u, v, w) for u in range(n) for v in range(n) for w in range(n)
                              if len({u, v, w}) == 3 and u < w]:
                al = C.Alpha(n, items, u, v, w)
                if al.cl != "e":
                    continue
                S, msets = main_sets(al)
                Aset = {ks for ks in S if find(S[ks]["pF"], u) != find(S[ks]["pF"], v) and not S[ks]["vw"]}
                Awrong = {ks for ks in S if not S[ks]["vw"]}
                B = [ks for ks in S if S[ks]["cF"] == "n"]
                Bset = set(B)
                AB = set(Aset - Bset)
                Bstar = [ks for ks in B if S[ks]["vw"]]
                tot["rec"] += 1
                tot["A"] += len(Aset); tot["B"] += len(B)
                tot["Bstar"] += len(Bstar); tot["AB"] += len(AB)
                if len(Aset) < len(B):
                    tot["neg"] += 1
                if Aset != Awrong:
                    tot["ctrl_wrongA_detected"] += 1
                # identity tau = 2(A-B)
                tau = 0
                for ks in S:
                    P, Q = S[ks]["cF"], S[ks]["cG"]
                    tau += ((P in AS and Q in BS) + (Q in AS and P in BS) - (P == "n") - (Q == "n"))
                if tau != 2 * (len(Aset) - len(B)):
                    tot["identity_mismatch"] += 1
                # [E1] two-engine check (n<=4) and witness
                if n <= 4:
                    ind = indep_sets(n, items, u, v, w)
                    tot["e2_checked"] += 1
                    if ind != msets:
                        tot["e2_mismatch"] += 1
                # [E2] suffix map
                im = set()
                imgs = {}
                for ks in Bstar:
                    sd = C.suffix_data(al, ks)
                    if not sd["unblocked"]:
                        tot["blocked"] += 1
                        seg, t = sd["seg"], sd["t"]
                        if t == 0:
                            tot["blk_rep0"] += 1
                        else:
                            tot["blk_repW" if seg[t + 1] == sd["lw"] else "blk_repN"] += 1
                        continue
                    tot["unblocked"] += 1
                    img = C.apply_move(al, ks, S[ks]["G"], [sd["eids"][i] for i in range(sd["jstar"], len(sd["eids"]))])
                    d2 = al.info(img)
                    if not in_AB(al, d2):
                        tot["sigma_bad_landing"] += 1
                        continue
                    tot["sigma_valid"] += 1
                    im.add(img)
                    if img in imgs:
                        tot["sigma_collisions"] += 1
                    imgs[img] = ks
                # [E4] control: naive full-suffix move on blocked pairs must give landing violations
                for ks in Bstar:
                    sd = C.suffix_data(al, ks)
                    if sd["unblocked"]:
                        continue
                    img = C.apply_move(al, ks, S[ks]["G"], [sd["eids"][i] for i in range(sd["jstar"], len(sd["eids"]))])
                    if img is None or not in_AB(al, al.info(img)):
                        tot["ctrl_naive_rejected"] += 1
                # [E3] rule no-gos
                for name, fn in rules.items():
                    r = rule_test(al, B, S, fn)
                    tot["coll_" + name] += r["coll"]
                    tot["none_" + name] += r["none"]
                    tot["bad_" + name] += r["bad"]
                    if r["coll"] and len(wit["coll_" + name]) < 2:
                        wit["coll_" + name].append((n, u, v, w, items, r["first_coll"]))
                # [E5] pure-move matching on walk simple-path adjacency
                cand = {ks: BIP.candidates(al, ks) for ks in Bstar}
                adj = {ks: sorted(set(c[0] for c in cand[ks])) for ks in Bstar}
                nb = set()
                for ks in Bstar:
                    nb.update(adj[ks])
                tot["NB"] += len(nb)
                if not nb <= AB:
                    tot["nb_not_subset"] += 1
                mm, _ = MT.max_matching(adj, Bstar)
                tot["matched"] += mm
                if mm < len(Bstar):
                    tot["no_sat_matching"] += 1
                    if len(wit["no_sat"]) < 3:
                        wit["no_sat"].append((n, u, v, w, items, len(Bstar), len(AB), len(nb), mm,
                                              [[list(map(str, ks)) for ks in Bstar],
                                               [[list(map(str, t)) for t in adj[ks]] for ks in Bstar]]))
                for ks in Bstar:
                    if C.suffix_data(al, ks)["unblocked"]:
                        continue
                    if adj[ks] and set(adj[ks]) <= im:
                        tot["blocked_all_in_ImSigma"] += 1
                    if not adj[ks]:
                        tot["blocked_nocand"] += 1
                # general adjacency at n<=4
                if n <= 4:
                    gadj = {ks: sorted(general_candidates(al, ks)) for ks in Bstar}
                    for ks in Bstar:
                        sp = {tuple(sorted(al.info(t)["F"])) for t in adj[ks]}
                        if not sp <= set(gadj[ks]):
                            tot["sp_not_subset_general"] += 1
                        if sp != set(gadj[ks]):
                            tot["general_strictly_larger"] += 1
                    mmg, _ = MT.max_matching(gadj, Bstar)
                    tot["matched_general"] += mmg
                    if mmg < len(Bstar):
                        tot["no_sat_general_n4"] += 1
        print("n", n, "elapsed %.0fs" % (time.time() - t0), dict(tot), flush=True)
    # [E6] witness
    al = C.Alpha(5, WITNESS, *WUVW)
    S, msets = main_sets(al)
    ind = indep_sets(5, WITNESS, *WUVW)
    Aset = {ks for ks in S if find(S[ks]["pF"], al.u) != find(S[ks]["pF"], al.v) and not S[ks]["vw"]}
    B = [ks for ks in S if S[ks]["cF"] == "n"]
    Bstar = [ks for ks in B if S[ks]["vw"]]
    ABs = sorted(Aset - set(B))
    gadj = {}
    for ks in Bstar:
        gadj[ks] = sorted(general_candidates(al, ks))
    mmg, _ = MT.max_matching(gadj, Bstar)
    full = {ks: sorted(ABs) for ks in Bstar}
    mmf, matchT = MT.max_matching(full, Bstar)
    pairs = []
    for T, src in matchT.items():
        pairs.append([sorted(S[src]["F"]), sorted(S[T]["F"])])
    witd = dict(items=[list(map(str, x)) for x in WITNESS], uvw=list(WUVW),
                indep_equals_main=(ind == msets), len_S=len(S), len_B=len(B), len_Bstar=len(Bstar),
                len_AB=len(ABs), tau=2 * (len(Aset) - len(B)),
                sources=[[sorted(S[ks]["F"]), sorted(S[ks]["G"]),
                         [list(x) for x in gadj[ks]],
                         "unblocked" if C.suffix_data(al, ks)["unblocked"] else "blocked"] for ks in sorted(Bstar)],
                AB=[sorted(S[ks]["F"]) for ks in sorted(ABs)],
                max_matching_general=mmg, exchange_bijection=pairs, len_exchange_bijection=mmf)
    return tot, wit, witd


def main():
    nmax = int(sys.argv[1]) if len(sys.argv) > 1 else 5
    tot, wit, witd = run(nmax)
    res = dict(nmax=nmax, totals=dict(tot),
               witnesses={k: [json.loads(json.dumps(x, default=str)) for x in v] for k, v in wit.items()},
               witness=witd)
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    with open(OUT, "w", encoding="utf-8") as f:
        json.dump(res, f, indent=1)
    print(json.dumps(res["totals"], indent=0))
    print("WITNESS", json.dumps(witd))
    print("written", os.path.abspath(OUT))


if __name__ == "__main__":
    main()
