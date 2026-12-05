# -*- coding: utf-8 -*-
"""R1518b: core-class census (min non-terminal degree >= 3) + component laws.

Motivation (R1518-A): (CS) reduces to multigraphs where every non-terminal
vertex has degree >= 3 (degree-2 elimination + leaf trim + terminal-edge vanish).
Here: (1) generate random core multigraphs; (2) check S<=0 for all distinct
terminal triples; (3) flip-graph component census: ncomp, Delta_comp, S_comp.
"""
import random, importlib.util, json, collections

spec = importlib.util.spec_from_file_location("med", "research/r1517a_median.py")
med = importlib.util.module_from_spec(spec)
spec.loader.exec_module(med)


def valid_masks(n, E):
    m = len(E); out = []
    for mask in range(1 << m):
        dA = med.DSU(n); ok = True
        for i, (u, v) in enumerate(E):
            if mask >> i & 1 and not dA.union(u, v):
                ok = False; break
        if not ok:
            continue
        dB = med.DSU(n)
        for i, (u, v) in enumerate(E):
            if not (mask >> i & 1) and not dB.union(u, v):
                ok = False; break
        if ok:
            out.append(mask)
    return out


def components(valid, m):
    vset = set(valid); seen = set(); comps = []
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


def stats(n, E, comp, g, a, b):
    c = collections.Counter()
    for mask in comp:
        tA, cA, tB, cB = med.kind(mask, n, E, g, a, b)
        c[(tA, tB)] += 1
    SI = c[("S", "I")]; T12 = c[("T1", "T2")]; PT1 = c[("P", "T1")]; PT2 = c[("P", "T2")]
    PS = c[("P", "S")]; PP = c[("P", "P")]
    d = SI - T12 - PT1 - PT2
    S = d - PS - PP
    return d, S, SI, T12, PT1, PT2, PS, PP


def deg_of(n, E):
    d = [0] * n
    for (u, v) in E:
        d[u] += 1; d[v] += 1
    return d


def rand_core_multigraph(n, m, rng, maxtries=200):
    """random multigraph, no loops, min degree of vertices >=3 high; terminals 0,1,2 allowed deg>=2"""
    for _ in range(maxtries):
        E = []
        for _ in range(m):
            u = rng.randrange(n); v = rng.randrange(n)
            if u != v:
                E.append((u, v) if u < v else (v, u))
        d = deg_of(n, E)
        if all(d[v] >= 3 for v in range(3, n)) and min(d[0], d[1], d[2]) >= 2:
            return E
    return None


def main():
    rng = random.Random(555)
    out = dict(cases=0, S_pos=0, d_neg=0, comps=0, comp_S_pos=0, comp_d_neg=0,
               ncomp_hist={}, tight=0, examples_pos=[])
    for n in (8, 9, 10, 11):
        for m in range(3 * n // 2, 2 * n - 2):
            for _ in range(2):
                E = rand_core_multigraph(n, m, rng)
                if E is None:
                    continue
                valid = valid_masks(n, E)
                if not valid:
                    continue
                out["cases"] += 1
                comps = components(valid, len(E))
                out["ncomp_hist"][len(comps)] = out["ncomp_hist"].get(len(comps), 0) + 1
                for (g, a, b) in [(0, 1, 2), (0, 2, 1), (1, 0, 2), (2, 0, 1)]:
                    gt = dict(d=0, S=0, SI=0, T12=0, PT1=0, PT2=0, PS=0, PP=0)
                    for comp in comps:
                        d, S, SI, T12, PT1, PT2, PS, PP = stats(n, E, comp, g, a, b)
                        out["comps"] += 1
                        if S > 0:
                            out["comp_S_pos"] += 1
                            out["examples_pos"].append(dict(n=n, m=m, E=E, g=g, a=a, b=b,
                                                            size=len(comp), S=S, d=d))
                        if d < 0:
                            out["comp_d_neg"] += 1
                        for k, v in zip(("d", "S", "SI", "T12", "PT1", "PT2", "PS", "PP"),
                                        (d, S, SI, T12, PT1, PT2, PS, PP)):
                            gt[k] += v
                    if gt["S"] > 0:
                        out["S_pos"] += 1
                    if gt["d"] < 0:
                        out["d_neg"] += 1
                    if gt["S"] == 0:
                        out["tight"] += 1
                print("n", n, "m", m, "ncomp", len(comps), "no S>0 yet", out["S_pos"],
                      "compS>0", out["comp_S_pos"], "compd<0", out["comp_d_neg"], flush=True)
    json.dump(out, open("research/r1518b_core.json", "w"), indent=1)
    print({k: v for k, v in out.items() if k != "examples_pos"})
    print("EXAMPLES POS", out["examples_pos"][:2])


if __name__ == "__main__":
    main()