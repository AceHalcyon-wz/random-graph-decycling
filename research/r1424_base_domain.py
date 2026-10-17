# -*- coding: utf-8 -*-
"""
R1424 -- base-domain extension: the R1420-B base check SKIPPED all supports S
with S+star NOT a forest ("full not in fs: continue").  Here: for EVERY bucket
nu2 in {0,2}^k we

  (F1) expose the census bucket via the FOUR star patterns and compare
       c(nu2) == explained(nu2)  (valid patterns: both masks forest),
  (F2) check c(nu2) >= 0  (base nonnegativity) in the FULL domain AND the
       NON-FULL domain (where explained = v3+v4 only),
  (F3) verify the (L1) fingerprints in the non-full domain:
       v3 < 0 ==> typ3 == ('gab','sep') and typ4 in the ok-set (TAB=+1);
       v4 < 0 ==> typ4 == ('gab','sep') and typ3 in the ok-set.

Reason this matters: for a forest support S with S+{s1} and S+{s2} forests
but S+{s1,s2} non-forest, the filled bucket equals v3+v4 (two patterns only),
and the R1420-B machinery never checked this sum's sign.

Modes: run [n] [maxH]
Exit prints counters; any FAIL line printed with the witness.
"""
import sys
import itertools
from collections import Counter

sys.path.insert(0, ".")
sys.path.insert(0, "..")
import importlib.util


def load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


OK_T = {("ab", "ga"), ("ab", "gb"), ("gb", "ga"), ("ga", "gb")}


def main(n=6, maxH=3):
    m10 = load("r1410", "research/r1410_verify_reduction.py")
    m20 = load("r1420", "research/r1420_bucket_fill_reduction.py")
    g, a, b, y1, y2 = n - 1, 0, 1, 2, 3
    npairs = list(itertools.combinations(range(n - 1), 2))
    star = [(g, y1), (g, y2)]
    stat = Counter()
    for maskH in range(1 << len(npairs)):
        if bin(maskH).count("1") > maxH:
            continue
        H = [npairs[i] for i in range(len(npairs)) if maskH >> i & 1]
        Nedges = set(H) | set(star)
        cands = [p for p in itertools.combinations(range(n), 2)
                 if p not in Nedges]
        for e in cands:
            bynu = m20.compute(m10, n, H, e, g, a, b, star)
            k = len(H)
            for nu2 in itertools.product([0, 2], repeat=k):
                supp = [H[i] for i in range(k) if nu2[i] == 2]
                L = len(supp)
                Esup = list(supp) + star
                fs = set(m10.forest_masks(n, Esup))
                full = (1 << (L + 2)) - 1
                full_ok = full in fs
                patterns = [(0b11, 0b00), (0b00, 0b11),
                            (0b01, 0b10), (0b10, 0b01)]
                vals = []
                valid = []
                typs = []
                for Fs, Gs in patterns:
                    mf = ((1 << L) - 1) | (Fs << L)
                    mg = ((1 << L) - 1) | (Gs << L)
                    if mf not in fs or mg not in fs:
                        vals.append(None)
                        valid.append(False)
                        typs.append(None)
                        continue
                    valid.append(True)
                    ft = m10.type_f(Esup, mf, n, e[0], e[1], g, a, b)
                    gt = m10.type_g(Esup, mg, n, g, a, b)
                    vals.append(0 if ft == "ux" else m10.TAB[(ft, gt)])
                    typs.append((ft, gt))
                explained = sum(v for v in vals if v is not None)
                c2 = bynu.get(nu2, 0)
                tag = "full" if full_ok else "nonfull"
                stat[tag + "_buckets"] += 1
                # (F1) exposure completeness
                stat[tag + "_match_ok" if c2 == explained
                     else tag + "_match_FAIL"] += 1
                if c2 != explained:
                    print("MISMATCH", tag, n, H, e, nu2, c2, explained)
                # (F2) sign
                stat[tag + "_nonneg_ok" if c2 >= 0 else tag + "_nonneg_FAIL"] += 1
                if c2 < 0:
                    print("NEGBASE", tag, n, H, e, nu2, c2, typs, vals)
                # also track how many nonfull buckets have nonzero value
                if not full_ok:
                    stat[tag + "_nonzero"] += 1 if explained != 0 else 0
                    stat[tag + "_zero"] += 1 if explained == 0 else 0
                    # (F3) L1 fingerprints for v3/v4
                    v3 = vals[2] if valid[2] else None
                    v4 = vals[3] if valid[3] else None
                    if v3 is not None and v3 < 0:
                        stat["nonfull_L1_v3_seen"] += 1
                        if typs[2] == ("gab", "sep") and v4 is not None \
                                and typs[3] in OK_T:
                            stat["nonfull_L1_v3_ok"] += 1
                        else:
                            stat["nonfull_L1_v3_ANOMALY"] += 1
                            print("L1ANOM_v3", n, H, e, nu2, typs[2],
                                  typs[3], v3, v4)
                    if v4 is not None and v4 < 0:
                        stat["nonfull_L1_v4_seen"] += 1
                        if typs[3] == ("gab", "sep") and v3 is not None \
                                and typs[2] in OK_T:
                            stat["nonfull_L1_v4_ok"] += 1
                        else:
                            stat["nonfull_L1_v4_ANOMALY"] += 1
                            print("L1ANOM_v4", n, H, e, nu2, typs[2],
                                  typs[3], v3, v4)
                if full_ok:
                    v3 = vals[2]
                    v4 = vals[3]
                    if v3 < 0:
                        stat["full_L1_v3_seen"] += 1
                        if typs[2] == ("gab", "sep") and typs[3] in OK_T:
                            stat["full_L1_v3_ok"] += 1
                        else:
                            stat["full_L1_v3_ANOMALY"] += 1
                            print("FULL_L1ANOM_v3", n, H, e, nu2, typs[2],
                                  typs[3], v3, v4)
                    if v4 < 0:
                        stat["full_L1_v4_seen"] += 1
                        if typs[3] == ("gab", "sep") and typs[2] in OK_T:
                            stat["full_L1_v4_ok"] += 1
                        else:
                            stat["full_L1_v4_ANOMALY"] += 1
                            print("FULL_L1ANOM_v4", n, H, e, nu2, typs[2],
                                  typs[3], v3, v4)
    print("== R1424 base-domain audit (n=%d, maxH=%d) ==" % (n, maxH))
    for kk in sorted(stat):
        print("   ", kk, stat[kk])


if __name__ == "__main__":
    nn = int(sys.argv[1]) if len(sys.argv) > 1 else 6
    mh = int(sys.argv[2]) if len(sys.argv) > 2 else 3
    main(nn, mh)
