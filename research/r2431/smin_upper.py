# -*- coding: utf-8 -*-
"""
R2431-A : s_min 上界的两矩机器（圈计数集中 + 条件化路装配两矩）

检验对象（定理的数值内容）:
  固定 c>1, eps>0; L=log_c n, g=ceil(2 log_c log n), ell=ceil((1+eps/2)L), m=ell-g+1.
  (i)   #(g-圈) 的均值 = (n)_g p^g/(2g)
  (ii)  固定 g-圈 alpha, 完成路径总数 E[X_alpha] = g(g-1)(n-g)_{m-1} p^m    [m 条边]
  (iii) E[Z^2]/E[Z]^2 -> 1 ; E[X^2]/E[X]^2 -> 1
  (iv)  P[N_xy >= 1] -> 1 当 E[N_xy] >> 1
  (v)  一条完成路径 => 存在 size <= g+m-1 的见证（确定性引理; 并集精确 s_min 复核）

输出 decycling_results/finiten/r2431_smin_upper.json
"""
import json
import math
import os
import random
import time

OUT = os.path.join("decycling_results", "finiten", "r2431_smin_upper.json")


def sample_er(n, c, rng):
    p = c / n
    adj = [set() for _ in range(n)]
    mc = n * (n - 1) // 2
    log1mp = math.log1p(-p)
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
        adj[u].add(v)
        adj[v].add(u)
    return adj


def enumerate_cycles(adj, g):
    """每个 g-圈被列出 2 次（两方向）；唯一圈数 = len//2"""
    n = len(adj)
    cycles = []
    for s in range(n):
        path = [s]
        used = {s}

        def dfs(v, depth):
            if depth == g:
                if s in adj[v] and v > s:
                    cycles.append(tuple(path))
                return
            for w in adj[v]:
                if w > s and w not in used:
                    used.add(w)
                    path.append(w)
                    dfs(w, depth + 1)
                    path.pop()
                    used.remove(w)

        dfs(s, 1)
    return cycles


def count_paths_outside(adj, Uset, x, y, m):
    """m 条边简单路径 x=v0,v1,...,v_{m-1},v_m=y ; v1..v_{m-1} 全在 U 外"""
    cnt = 0
    visited = {x}

    def dfs(v, k):
        nonlocal cnt
        if k == m - 1:
            if y in adj[v] and y not in visited:
                cnt += 1
            return
        for w in adj[v]:
            if w in visited or w in Uset:
                continue
            visited.add(w)
            dfs(w, k + 1)
            visited.remove(w)

    dfs(x, 0)
    return cnt


def find_one_path(adj, Uset, x, y, m):
    """返回一条 m 边路径的顶点序列 (x..y) 或 None"""
    visited = {x}
    path = [x]

    def dfs(v, k):
        if k == m - 1:
            if y in adj[v] and y not in visited:
                path.append(y)
                return True
            return False
        for w in adj[v]:
            if w in visited or w in Uset:
                continue
            visited.add(w)
            path.append(w)
            if dfs(w, k + 1):
                return True
            path.pop()
            visited.remove(w)
        return False

    return list(path) if dfs(x, 0) else None


def falling(n, k):
    r = 1
    for i in range(k):
        r *= (n - i)
    return r


def smin_exact_subset(adj, vertices):
    idx = {v: i for i, v in enumerate(vertices)}
    k = len(vertices)
    local = [0] * k
    for v in vertices:
        mv = 0
        for w in adj[v]:
            if w in idx:
                mv |= (1 << idx[w])
        local[idx[v]] = mv
    for b in range(1, k + 1):
        msk = (1 << b) - 1
        limit = 1 << k
        while msk < limit:
            e = 0
            mm = msk
            while mm:
                v = (mm & -mm).bit_length() - 1
                mm ^= (1 << v)
                e += bin(local[v] & msk).count("1")
            if e // 2 > b:
                return b
            c = msk & -msk
            r = msk + c
            msk = (((r ^ msk) >> 2) // c) | r
    return None


def run_config(n, c, g, m, seeds, rng):
    p = c / n
    Zs, Xs, Ys, succ, sizes = [], [], [], [], []
    for sd in range(seeds):
        adj = sample_er(n, c, rng)
        cyc = enumerate_cycles(adj, g)
        Zs.append(len(cyc) // 2)
        y = 0
        for U in cyc:
            Uset = set(U)
            tot = 0
            for x in U:
                for yy in U:
                    if x != yy:
                        tot += count_paths_outside(adj, Uset, x, yy, m)
            Xs.append(tot)
            if tot > 0:
                y += 1
                # 抽一条路径, 精确核验并集尺寸与 s_min
                got = None
                for x in U:
                    for yy in U:
                        if x == yy:
                            continue
                        pp = find_one_path(adj, Uset, x, yy, m)
                        if pp is not None:
                            got = pp
                            break
                    if got:
                        break
                verts = list(dict.fromkeys(list(U) + got))
                if len(verts) <= 20:
                    sizes.append(smin_exact_subset(adj, verts))
        Ys.append(y)
        succ.append(1 if y > 0 else 0)

    Ez = falling(n, g) * p ** g / (2 * g)
    Ex = g * (g - 1) * falling(n - g, m - 1) * p ** m
    mZ = sum(Zs) / len(Zs)
    mX = sum(Xs) / len(Xs)
    return {
        "n": n, "c": c, "g": g, "m": m, "seeds": seeds,
        "E_Z_theory": Ez, "mean_Z": mZ, "ratio_Z": mZ / Ez,
        "E_Z2_over_EZ2": sum(z * z for z in Zs) / len(Zs) / mZ ** 2,
        "E_X_theory": Ex, "mean_X_per_cycle": mX, "ratio_X": mX / Ex,
        "E_X2_over_EX2": sum(x * x for x in Xs) / len(Xs) / mX ** 2,
        "frac_cycles_completed": sum(Ys) / max(1, sum(Zs)),
        "frac_graphs_with_completion": sum(succ) / len(succ),
        "witness_sizes_seen": sorted(set(x for x in sizes if x is not None)),
        "max_witness_size_seen": max([x for x in sizes if x is not None], default=None),
        "bound_ell": g + m - 1,
    }


def main():
    t0 = time.time()
    rng = random.Random(20261121)
    out = {"configs": []}
    cfgs = []
    for n in (400, 900, 2000, 4000):
        for c in (2.0, 3.0, 4.0):
            L = math.log(n) / math.log(c)
            g = max(3, int(math.ceil(2 * math.log(math.log(n)) / math.log(c))))
            ell = int(math.ceil(1.25 * L))
            m = max(2, ell - g + 1)
            m = min(m, 10)
            cfgs.append((n, c, g, m))
    for (n, c, g, m) in cfgs:
        seeds = 30 if n <= 900 else 12
        r = run_config(n, c, g, m, seeds, rng)
        out["configs"].append(r)
        print(json.dumps({k: r[k] for k in ("n", "c", "g", "m", "ratio_Z", "ratio_X",
                                            "E_X_theory", "frac_cycles_completed",
                                            "frac_graphs_with_completion", "max_witness_size_seen",
                                            "bound_ell")}, ensure_ascii=False), flush=True)
    out["elapsed_s"] = time.time() - t0
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    with open(OUT, "w", encoding="utf-8") as f:
        json.dump(out, f, ensure_ascii=False, indent=1)
    print("saved", OUT, "elapsed", round(out["elapsed_s"], 1), flush=True)


if __name__ == "__main__":
    main()
