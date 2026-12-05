# -*- coding: utf-8 -*-
"""
R2431-A(iii) 过散常数的定标：固定圈 + 固定端点对的 N 的 E[N^2]/E[N]^2 极限
理论: 共享前/后缀长 j 的对给比 1/c^j，故 E[N^2]/E[N]^2 -> 1 + 2/(c-1)（+ o(1)）
同时给出 P[N>=1] 与 1/C_c 的关系，验证"per-cycle 完成概率只到常数，whp 靠 E[Z]->infty"。
输出 decycling_results/finiten/r2431_path_lemma.json
"""
import json
import math
import os
import random

OUT = os.path.join("decycling_results", "finiten", "r2431_path_lemma.json")


def falling(n, k):
    r = 1
    for i in range(k):
        r *= (n - i)
    return r


def run(n, c, g, m, samples, rng):
    p = c / n
    U = set(range(g))
    x, y = 0, 1
    vals = []
    mc = n * (n - 1) // 2
    log1mp = math.log1p(-p)
    skip = {(0, 1), (1, 0)}
    for _ in range(samples):
        adj = [set() for _ in range(n)]
        for i in range(g):
            adj[i].add((i + 1) % g)
            adj[(i + 1) % g].add(i)
        idx = -1
        while True:
            idx += 1 + int(math.log(1.0 - rng.random()) / log1mp)
            if idx >= mc:
                break
            u = int((1 + math.sqrt(1 + 8 * idx)) / 2)
            while u * (u - 1) // 2 > idx:
                u -= 1
            while (u + 1) * u // 2 <= idx:
                u += 1
            v = idx - u * (u - 1) // 2
            if (u, v) in skip:
                continue
            adj[u].add(v)
            adj[v].add(u)
        cnt = 0
        visited = {x}

        def dfs(v, k):
            nonlocal cnt
            if k == m - 1:
                if y in adj[v] and y not in visited:
                    cnt += 1
                return
            for w in adj[v]:
                if w in visited or w in U:
                    continue
                visited.add(w)
                dfs(w, k + 1)
                visited.remove(w)

        dfs(x, 0)
        vals.append(cnt)
    EN = sum(vals) / len(vals)
    EN2 = sum(v * v for v in vals) / len(vals)
    theory = falling(n - g, m - 1) * p ** m
    return {
        "n": n, "c": c, "g": g, "m": m, "samples": samples,
        "E_N_theory": theory, "E_N_emp": EN, "ratio_mean": EN / theory,
        "E_N2_over_EN2": EN2 / EN ** 2,
        "pred_1_plus_inv": 1 + 1 / EN,
        "pred_overdisp_1_plus_2_over_cm1": 1 + 2 / (c - 1),
        "frac_nonzero": sum(1 for v in vals if v > 0) / len(vals),
        "max_N": max(vals),
    }


def main():
    rng = random.Random(20261124)
    out = {"rows": []}
    cfgs = [
        # (n, c, g, m, samples) : 目标 E[N] 逐档升高
        (1500, 3.0, 4, 9, 300), (1500, 3.0, 4, 11, 200), (3000, 3.0, 4, 13, 120),
        (1500, 4.0, 3, 8, 300), (3000, 4.0, 3, 10, 150),
        (3000, 2.0, 4, 14, 300), (3000, 2.0, 4, 16, 200),
    ]
    for (n, c, g, m, s) in cfgs:
        r = run(n, c, g, m, s, rng)
        out["rows"].append(r)
        print(json.dumps({k: (round(v, 4) if isinstance(v, float) else v) for k, v in r.items()},
                         ensure_ascii=False), flush=True)
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    with open(OUT, "w", encoding="utf-8") as f:
        json.dump(out, f, ensure_ascii=False, indent=1)
    print("saved", OUT)


if __name__ == "__main__":
    main()
