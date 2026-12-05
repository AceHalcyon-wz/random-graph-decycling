# -*- coding: utf-8 -*-
"""R1517h: component-wise S<=0 and (Delta <= c_PS + c_PP) census.

S = c_SI - c_T1T2 - c_PT1 - c_PT2 - c_PS - c_PP = Delta - c_PS - c_PP.
Global (CS): S<=0.  Question: does S<=0 already hold component-wise in the
single-edge reconfiguration graph?  If yes, (CS) reduces to a local statement.
Also test component-wise Delta >= 0 (observed) and Delta <= c_PS+c_PP.
"""
import json, random, importlib.util

spec = importlib.util.spec_from_file_location("med", "research/r1517a_median.py")
med = importlib.util.module_from_spec(spec)
spec.loader.exec_module(med)

CATS = [("S", "I"), ("T1", "T2"), ("P", "T1"), ("P", "T2"), ("P", "S"), ("P", "P"),
        ("S", "S"), ("S", "T1"), ("S", "T2"), ("S", "P"),
        ("T1", "T1"), ("T1", "P"), ("T1", "I"), ("T2", "T2"), ("T2", "P"), ("T2", "I"),
        ("P", "I"), ("I", "I")]


def valid_masks(n, E):
    m = len(E)
    out = []
    for mask in range(1 << m):
        dA = med.DSU(n)
        ok = True
        for i, (u, v) in enumerate(E):
            if mask >> i & 1 and not dA.union(u, v):
                ok = False
                break
        if not ok:
            continue
        dB = med.DSU(n)
        for i, (u, v) in enumerate(E):
            if not (mask >> i & 1) and not dB.union(u, v):
                ok = False
                break
        if ok:
            out.append(mask)
    return out


def components(valid, m):
    vset = set(valid)
    seen = set()
    comps = []
    for s in valid:
        if s in seen:
            continue
        stack = [s]; seen.add(s); comp = []
        while stack:
            x = stack.pop(); comp.append(x)
            for i in range(m):
                y = x ^ (1 << i)
                if y in vset and y not in seen:
                    seen.add(y); stack.append(y)
        comps.append(comp)
    return comps


def comp_stats(n, E, comp, g=0, a=1, b=2):
    cnt = {}
    for mask in comp:
        tA, cA, tB, cB = med.kind(mask, n, E, g, a, b)
        cnt[(tA, tB)] = cnt.get((tA, tB), 0) + 1
    SI = cnt.get(("S", "I"), 0)
    T12 = cnt.get(("T1", "T2"), 0)
    PT1 = cnt.get(("P", "T1"), 0)
    PT2 = cnt.get(("P", "T2"), 0)
    PS = cnt.get(("P", "S"), 0)
    PP = cnt.get(("P", "P"), 0)
    delta = SI - T12 - PT1 - PT2
    S = delta - PS - PP
    return dict(size=len(comp), SI=SI, T12=T12, PT1=PT1, PT2=PT2, PS=PS, PP=PP,
                delta=delta, S=S, ntypes=len(cnt))


def rand_simple(n, m, rng):
    allE = [(u, v) for u in range(n) for v in range(u + 1, n)]
    return rng.sample(allE, m)


def main():
    rng = random.Random(2024)
    rows = []
    for n in (7, 8, 9, 10):
        for m in range(n, 2 * n - 1):
            for _ in range(4):
                E = rand_simple(n, m, rng)
                valid = valid_masks(n, E)
                if not valid:
                    continue
                comps = components(valid, m)
                for c in comps:
                    st = comp_stats(n, E, c)
                    rows.append(dict(n=n, m=m, **st))
                glob = {k: sum(comp_stats(n, E, c)[k] for c in comps)
                        for k in ("SI", "T12", "PT1", "PT2", "PS", "PP", "delta", "S")}
                glob.update(n=n, m=m, ncomp=len(comps), kind="global")
                rows.append(glob)
    # verdicts over nontrivial components (size>=2)
    nont = [r for r in rows if r.get("kind") != "global" and r["size"] >= 2]
    glob = [r for r in rows if r.get("kind") == "global"]
    v = dict(
        n_nontrivial=len(nont),
        n_global=len(glob),
        S_pos_comp=sum(1 for r in nont if r["S"] > 0),
        S_zero_comp=sum(1 for r in nont if r["S"] == 0),
        S_neg_comp=sum(1 for r in nont if r["S"] < 0),
        delta_neg_comp=sum(1 for r in nont if r["delta"] < 0),
        delta_zero_comp=sum(1 for r in nont if r["delta"] == 0),
        delta_pos_comp=sum(1 for r in nont if r["delta"] > 0),
        S_pos_global=sum(1 for r in glob if r["S"] > 0),
        delta_neg_global=sum(1 for r in glob if r["delta"] < 0),
        max_S_comp=max([r["S"] for r in nont], default=None),
        max_delta_comp=max([r["delta"] for r in nont], default=None),
        max_S_global=max([r["S"] for r in glob], default=None),
        m2n4=[r for r in rows if r["m"] == 2 * r["n"] - 4],
    )
    v["m2n4_comp_nonzero_S"] = sum(1 for r in v["m2n4"] if r.get("kind") != "global" and r["S"] != 0)
    v["m2n4_comp_nonzero_delta"] = sum(1 for r in v["m2n4"] if r.get("kind") != "global" and r["delta"] != 0)
    v["m2n4_global_nonzero_delta"] = sum(1 for r in v["m2n4"] if r.get("kind") == "global" and r["delta"] != 0)
    v["m2n4_global_nonzero_S"] = sum(1 for r in v["m2n4"] if r.get("kind") == "global" and r["S"] != 0)
    del v["m2n4"]
    print(json.dumps(v, indent=1, ensure_ascii=False))
    bad = [r for r in nont if r["S"] > 0]
    print("EXAMPLE S>0 comps:", bad[:5])
    json.dump(dict(verdict=v, rows=rows), open("research/r1517h_comp_S.json", "w"), indent=1)


if __name__ == "__main__":
    main()