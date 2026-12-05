# -*- coding: utf-8 -*-
"""R1517f: reconfiguration-graph components of the set of valid 2-colorings at m = 2n-4.

Vertices: valid colorings (A,B) (both forests).  Edges: single-edge recolorings.
Question: does each connected component satisfy c_SI = c_{T1T2} + c_{PT1} + c_{PT2}
(component-wise form of GAP-60)?  If yes, the identity may have a local/Euler-characteristic
proof inside the reconfiguration graph.
"""
import json, importlib.util

spec = importlib.util.spec_from_file_location("mt", "research/r1517b_matching.py")
mt = importlib.util.module_from_spec(spec)
spec.loader.exec_module(mt)

spec2 = importlib.util.spec_from_file_location("med", "research/r1517a_median.py")
med = importlib.util.module_from_spec(spec2)
spec2.loader.exec_module(med)


def valid_mask(n, E, mask):
    dA = med.DSU(n)
    for i, (u, v) in enumerate(E):
        if mask >> i & 1:
            if not dA.union(u, v):
                return False
    dB = med.DSU(n)
    for i, (u, v) in enumerate(E):
        if not (mask >> i & 1):
            if not dB.union(u, v):
                return False
    return True


def components(n, E):
    m = len(E)
    allmask = (1 << m) - 1
    valid = [mask for mask in range(1 << m) if valid_mask(n, E, mask)]
    vset = set(valid)
    seen = set()
    comps = []
    for s in valid:
        if s in seen:
            continue
        stack = [s]
        seen.add(s)
        comp = []
        while stack:
            x = stack.pop()
            comp.append(x)
            for i in range(m):
                y = x ^ (1 << i)
                if y in vset and y not in seen:
                    seen.add(y)
                    stack.append(y)
        comps.append(comp)
    return comps


def class_counts(n, E, comp, g=0, a=1, b=2):
    cnt = {
        "SI": 0, "T1T2": 0, "PT1": 0, "PT2": 0, "PS": 0, "PP": 0,
        "other": 0,
    }
    for mask in comp:
        tA, cA, tB, cB = med.kind(mask, n, E, g, a, b)
        if tA == "S" and tB == "I":
            cnt["SI"] += 1
        elif tA == "T1" and tB == "T2":
            cnt["T1T2"] += 1
        elif tA == "P" and tB == "T1":
            cnt["PT1"] += 1
        elif tA == "P" and tB == "T2":
            cnt["PT2"] += 1
        elif tA == "P" and tB == "S":
            cnt["PS"] += 1
        elif tA == "P" and tB == "P":
            cnt["PP"] += 1
        else:
            cnt["other"] += 1
    return cnt


def main():
    rows = json.load(open("research/r1517d_simple.json"))
    report = []
    balanced = 0
    tot = 0
    for r in rows[:40]:
        n = r["n"]
        E = [tuple(e) for e in r["E"]]
        comps = components(n, E)
        sizes = [len(c) for c in comps]
        bal = True
        details = []
        for c in comps:
            cc = class_counts(n, E, c)
            details.append(cc)
            if cc["SI"] != cc["T1T2"] + cc["PT1"] + cc["PT2"]:
                bal = False
        tot += 1
        balanced += 1 if bal else 0
        print("n", n, "m", len(E), "valid", sum(sizes), "ncomp", len(comps), "sizes", sizes[:6],
              "balanced", bal, flush=True)
        if not bal:
            for cc in details:
                print("   ", cc, flush=True)
        report.append(dict(n=n, m=len(E), ncomp=len(comps), sizes=sizes, balanced=bal, details=details))
    print("instances", tot, "component-wise balanced", balanced)
    json.dump(report, open("research/r1517f_components.json", "w"), indent=1)


if __name__ == "__main__":
    main()