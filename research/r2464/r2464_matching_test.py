# R2464: does the pure-move bipartite graph admit a matching saturating B*?
# Sources B*; adjacency: T = (F u R, G - R) for a simple path R in the (undirected) walk multigraph of the
# genuine v-w G-path (labels = F-components) from C_v or C_u to C_w avoiding the other terminal label.
# A matching saturating B* exists iff Hall's condition holds; this is exactly the injection B* -> A\B.
import sys, json
from collections import defaultdict, Counter
import r2464_core as C
import r2464_bip as _bip
find = C.find


def max_matching(adj, left):
    matchR = {}
    def try_kuhn(u, seen):
        for v_ in adj[u]:
            if v_ in seen:
                continue
            seen.add(v_)
            if v_ not in matchR or try_kuhn(matchR[v_], seen):
                matchR[v_] = u
                return True
        return False
    cnt = 0
    for u in left:
        if try_kuhn(u, set()):
            cnt += 1
    return cnt, matchR


def run(nmax, out):
    tot = Counter()
    wit = []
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
                AB = Aset - set(B)
                Bstar = [ks for ks in B if S[ks]["vw"]]
                adj = {}
                nb = set()
                for ks in Bstar:
                    adj[ks] = sorted(set(c[0] for c in _bip.candidates(al, ks)))
                    nb.update(adj[ks])
                mm, matchR = max_matching(adj, Bstar)
                tot["rec"] += 1
                tot["Bstar"] += len(Bstar)
                tot["AB"] += len(AB)
                tot["NB"] += len(nb)
                tot["matched"] += mm
                tot["unused_targets"] += len(AB) - mm
                if mm < len(Bstar):
                    tot["no_saturating_matching"] += 1
                    if len(wit) < 6:
                        wit.append((n, u, v, w, items, len(Bstar), len(AB), len(nb), mm, [list(map(str, ks)) for ks in Bstar],
                                    [[list(map(str, t)) for t in adj[ks]] for ks in Bstar]))
                # blocked sources: how many are matched to a target outside Im(sigma)?
                # count sources whose all candidates lie in Im(sigma)
                im = set()
                for ks in Bstar:
                    sd = C.suffix_data(al, ks)
                    if sd["unblocked"]:
                        im.add(C.apply_move(al, ks, S[ks]["G"], [sd["eids"][i] for i in range(sd["jstar"], len(sd["eids"]))]))
                for ks in Bstar:
                    if not C.suffix_data(al, ks)["unblocked"]:
                        tot["blocked"] += 1
                        if set(adj[ks]) <= im:
                            tot["blocked_all_in_ImSigma"] += 1
                            if len(adj[ks]) == 0:
                                tot["blocked_no_candidate"] += 1
        print("n", n, "graphs", cnt_g, dict(tot), flush=True)
    for x in wit:
        print("WIT", x)
    with open(out, "w", encoding="utf-8") as f:
        json.dump(dict(tot=dict(tot), wit=[list(map(str, x)) for x in wit]), f, indent=1)


if __name__ == "__main__":
    run(int(sys.argv[1]) if len(sys.argv) > 1 else 5, "_matching_test.json")
