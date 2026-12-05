# -*- coding: utf-8 -*-
"""R1512-A: S 的三个有序口径 S(g;a,b), S(a;g,b), S(b;g,a) 的结构与关系。

已知（R1511 本轮）：
  恒等式：若图含边 {x,y}（终端），则 S(V;x,y,z) = 0（对任意第三终端 z）。
  故：含 ga 边 ⇒ S(g;a,b)=S(a;g,b)=0；含 ab 边 ⇒ S(a;g,b)=S(b;g,a)=0；
      含 gb 边 ⇒ S(g;a,b)=S(b;g,a)=0。
本脚本：
  (1) 数值核验三条 vanish 与三个桶计数公式：
      Vg = C_SI - C_T1T2 - C_PS - C_PT1 - C_PT2 - C_PP
      Va = C_SI - C_T1P - C_T2S - C_T1T2 - C_T2P - C_T2T2
      Vb = C_SI - C_T2P - C_T1S - C_T1T2 - C_T1P - C_T1T1
  (2) 无终端边图的 (Vg,Va,Vb) 分布：符号、和、极值，找恒等式。
"""
from __future__ import annotations

import itertools
import random
import sys
from collections import Counter
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from r1510c_engine import pi_dp, eval_all_triples  # noqa: E402

T = ("S", "T1", "T2", "P", "I")
IDX = {(t, s): i * 5 + j for i, t in enumerate(T) for j, s in enumerate(T)}


def formulas(C):
    g = lambda t, s: C[IDX[(t, s)]]
    Vg = g("S", "I") - g("T1", "T2") - g("P", "S") - g("P", "T1") - g("P", "T2") - g("P", "P")
    Va = g("S", "I") - g("T1", "P") - g("T2", "S") - g("T1", "T2") - g("T2", "P") - g("T2", "T2")
    Vb = g("S", "I") - g("T2", "P") - g("T1", "S") - g("T1", "T2") - g("T1", "P") - g("T1", "T1")
    return Vg, Va, Vb


def main():
    mode = sys.argv[1] if len(sys.argv) > 1 else "check"
    rng = random.Random(int(sys.argv[2]) if len(sys.argv) > 2 else 5)
    if mode == "check":
        bad = Counter()
        tot = 0
        for trial in range(80):
            n = rng.choice([5, 6, 7, 8])
            m = rng.randint(n - 1, 2 * n - 3)
            E = [tuple(rng.sample(range(n), 2)) for _ in range(m)]
            Es = set((min(u, v), max(u, v)) for u, v in E)
            pl, tb, _ = pi_dp(n, E)
            g, a, b = rng.sample(range(n), 3)
            r = eval_all_triples(n, pl, tb, [(g, a, b)])[0]
            C = r["C"]
            Vg, Va, Vb = formulas(C)
            # 直接读数
            vals = {}
            for perm in itertools.permutations((g, a, b)):
                rr = eval_all_triples(n, pl, tb, [perm])[0]
                vals[perm] = rr["S"]
            # 同最后两参对称
            if vals[(g, a, b)] != vals[(g, b, a)]:
                bad["sym_last2"] += 1
            if vals[(a, g, b)] != vals[(a, b, g)]:
                bad["sym_last2_a"] += 1
            if Vg != vals[(g, a, b)]:
                bad["Vg_formula"] += 1
            if Va != vals[(a, g, b)]:
                bad["Va_formula"] += 1
            if Vb != vals[(b, g, a)]:
                bad["Vb_formula"] += 1
            # vanish
            e = lambda x, y: (min(x, y), max(x, y)) in Es
            if e(g, a) and vals[(g, a, b)] != 0:
                bad["vanish_ga_S1"] += 1
            if e(g, a) and vals[(a, g, b)] != 0:
                bad["vanish_ga_S2"] += 1
            if e(a, b) and vals[(a, g, b)] != 0:
                bad["vanish_ab_S2"] += 1
            if e(a, b) and vals[(b, g, a)] != 0:
                bad["vanish_ab_S3"] += 1
            if e(g, b) and vals[(g, a, b)] != 0:
                bad["vanish_gb_S1"] += 1
            if e(g, b) and vals[(b, g, a)] != 0:
                bad["vanish_gb_S3"] += 1
            tot += 1
        print("check:", tot, "triples; failures:", dict(bad))
    elif mode == "noedge":
        # 无终端边的图：统计 (Vg,Va,Vb)
        stat = Counter()
        sums = Counter()
        examples = []
        for trial in range(120):
            n = rng.choice([6, 7, 8])
            m = rng.randint(n + 1, 2 * n - 4)
            E = [tuple(rng.sample(range(n), 2)) for _ in range(m)]
            Es = set((min(u, v), max(u, v)) for u, v in E)
            uniq = sorted(Es)
            pl, tb, _ = pi_dp(n, uniq)
            for g, a, b in [rng.sample(range(n), 3) for _ in range(4)]:
                if any((min(x, y), max(x, y)) in Es for x, y in ((g, a), (g, b), (a, b))):
                    continue
                r = eval_all_triples(n, pl, tb, [(g, a, b)])[0]
                C = r["C"]
                Vg, Va, Vb = formulas(C)
                stat[(Vg <= 0, Va <= 0, Vb <= 0)] += 1
                sums[(Vg + Va + Vb <= 0)] += 1
                examples.append((n, uniq, (g, a, b), Vg, Va, Vb))
                if len(examples) <= 8:
                    print("ex", n, (g, a, b), "Vg,Va,Vb=", Vg, Va, Vb)
        print("no-terminal-edge sign patterns:", dict(stat))
        print("sum<=0:", dict(sums))
        neg = [e for e in examples if min(e[3:]) < 0]
        print("examples with some negative:", len(neg), "of", len(examples))
        if neg:
            print("sample:", neg[:3])


if __name__ == "__main__":
    main()