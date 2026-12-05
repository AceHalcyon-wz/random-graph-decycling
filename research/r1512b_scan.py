#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""R1512-B: (CS) 大域判决 / GAP-60 零失配 / Def 分层统计 / m=2n-4 翻转像补充。

任务（team task-2）
------------------
(1) (CS) 大域判决：n=9..14 多重图（20-40% 平行边），m 覆盖 n..2n-2，
    每图评估全部终端三元组（g 区分，a/b 对称等价 → 每个无序终端集 3 个角色类，
    即 role_triples = 3*C(n,3)；g,a,b 两两不同）。另：n=12 随机 3-正则图 10 图、
    n=12 随机 4-正则图 10 图；补充核区 n=14 3-正则、n=13 近-3-正则（deg 4+3^12）、
    n=14 立方图加边（m=22,23）。统计 max S、S>0 正例数（期望 0）、最差实例。
(2) GAP-60 判决：n=8..12，m=2n-4 多重图每 n >= 40 图（构造 30 + 抽样可行 15，
    另 8 简单图对照）x 全部终端角色三元组；检验
    Def = c_SI - c_P_T1 - c_P_T2 - c_T1T2 == 0；记录 c_PS、c_PP、max S。
(3) Def 统计：按 (n,m) / tier / kernel(min deg>=3) / r=m-n+1 分层，给出
    Def 最大值、Def>0 比例、S+c_PP 符号分布、margin := -S = (c_PS+c_PP)-Def 的
    最小存活量与零边距比例，用于定位 (CS) 紧性来源。
(4) （补充）m=2n-4 且存在 S<0 的图上，逐 (S,I) 染色记录 B 侧跨 A 块边数分布与
    单边翻转像类型分布（双计数 F1/F2 的独立复核）。

依赖与口径
----------
引擎 = research/r1510c_engine.py（只 import，不改动；复跑前先
`python research/r1510c_engine.py selftest`，本脚本第 0 道门会自动跑一次）。
S、类型、eta 的定义与 research/r1511a_split_lab.py 顶部 docstring 一致：
  S = 全分离, T1 = {g,a}, T2 = {g,b}, P = {a,b}, I = 全连通；
  eta(tA,tB) = 1[tA=S]1[tB=I] - 1[tA=T1]1[tB=T2] - 1[tA=P](1-1[tB=I]);
  S(U;g,a,b) = sum_{合法二染 A=E\\B, A,B 均森林} eta(type_A, type_B)。
引擎 eval_all_triples 的 C 是 25 桶：index = 5*上标 + 下标，顺序 S,T1,T2,P,I。
精确整数运算（numpy int64 计数，无浮点）。

复跑命令（Windows，系统 Python）
-------------------------------
  python research/r1512b_scan.py --reset          # 全量重跑（断点续跑由 JSON 承担）
  python research/r1512b_scan.py                  # 断点续跑 / 补跑缺失部分
  python research/r1512b_scan.py --summary-only   # 只重算汇总与判决（不扫描）
  python research/r1512b_scan.py --parts 1        # 只跑第 1 部分
  python research/r1512b_scan.py --parts check    # 只跑对撞门
  python research/r1512b_scan.py --max-seconds 60 # 冒烟测试（到点保存退出）
本脚本只写 research/r1512b_cs_scan.json（扫描中用它当断点；临时 .tmp 原子替换）。
"""
from __future__ import annotations

import argparse
import hashlib
import itertools
import json
import os
import platform
import random
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
JSON_PATH = os.path.join(HERE, "r1512b_cs_scan.json")
sys.path.insert(0, HERE)

from r1510c_engine import (  # noqa: E402
    ETA,
    RDSU,
    TIDX,
    TYPES,
    S_direct,
    eval_all_triples,
    pi_dfs,
    pi_dp,
    type_of_partition_tuple,
)

# ------------------------------------------------------------------ 全局
FRACS = (0.20, 0.25, 0.30, 0.35, 0.40)
P1_N = list(range(9, 15))
P1_CONSTRUCTED = 3
P1_SAMPLED_TARGET = 3
P1_SAMPLED_CAP_A = 120          # m <= 2n-4（可行性不太罕见）
P1_SAMPLED_CAP_B = 40           # m >= 2n-3（抽样几乎不可行，构造口径覆盖）
P2_N = list(range(8, 13))
P2_CONSTRUCTED = 30
P2_SAMPLED_TARGET = 15
P2_SAMPLED_CAP = 300
P2_SIMPLE_TARGET = 8
P2_SIMPLE_CAP = 80
R12_CUBIC = 10
R12_REG4 = 10
SUPP_N14_CUBIC = 5
SUPP_N13_KERNEL = 6
SUPP_N14_PLUS = 2               # 每条 t=1,2 各 1 图

T0 = time.time()
LAST_SAVE = [0.0]

CONFIG = {
    "fractions_parallel": list(FRACS),
    "p1": {
        "n": P1_N, "m_range": "n..2n-2", "constructed_per_cell": P1_CONSTRUCTED,
        "sampled_target_per_cell": P1_SAMPLED_TARGET,
        "sampled_cap_low_m": P1_SAMPLED_CAP_A, "sampled_cap_high_m": P1_SAMPLED_CAP_B,
        "triples": "role_triples = 3*C(n,3)（g 区分；a,b 由 eta 对称性严格等价）",
        "special": {
            "n12_3regular": R12_CUBIC, "n12_4regular": R12_REG4,
            "supp_n14_3regular": SUPP_N14_CUBIC,
            "supp_n13_degseq_[4,3^12]": SUPP_N13_KERNEL,
            "supp_n14_cubic_plus_edges": SUPP_N14_PLUS,
        },
    },
    "p2": {
        "n": P2_N, "m": "2n-4", "constructed_per_n": P2_CONSTRUCTED,
        "sampled_target_per_n": P2_SAMPLED_TARGET, "sampled_cap_per_n": P2_SAMPLED_CAP,
        "simple_controls_per_n": P2_SIMPLE_TARGET, "simple_cap_per_n": P2_SIMPLE_CAP,
        "triples": "role_triples = 3*C(n,3)",
    },
    "p4": {"max_graphs_per_n": 2, "max_triples_per_graph": 3, "node_cap": 4_000_000},
    "checks": {"r1511a_max_m": 16, "engine_selftest": True},
}


# ------------------------------------------------------------------ 小工具
def log(msg):
    print(msg, flush=True)


def elapsed():
    return round(time.time() - T0, 1)


def hseed(*parts):
    s = "|".join(str(p) for p in parts)
    return int(hashlib.sha256(s.encode("utf-8")).hexdigest()[:16], 16)


def flat_edges(edges):
    out = []
    for u, v in edges:
        out.extend((u, v))
    return out


def unflat_edges(flat):
    return [(flat[i], flat[i + 1]) for i in range(0, len(flat), 2)]


class DSU:
    __slots__ = ("p", "sz")

    def __init__(self, n):
        self.p = list(range(n))
        self.sz = [1] * n

    def find(self, x):
        p = self.p
        while p[x] != x:
            x = p[x]
        return x

    def union(self, a, b):
        ra, rb = self.find(a), self.find(b)
        if ra == rb:
            return False
        if self.sz[ra] > self.sz[rb]:
            ra, rb = rb, ra
        self.p[ra] = rb
        self.sz[rb] += self.sz[ra]
        return True


# ------------------------------------------------------------------ 图生成器
def random_tree(n, rng):
    """Prüfer 序列均匀随机标号树。"""
    if n <= 1:
        return []
    if n == 2:
        return [(0, 1)]
    import heapq

    seq = [rng.randrange(n) for _ in range(n - 2)]
    deg = [1] * n
    for x in seq:
        deg[x] += 1
    leaves = [i for i in range(n) if deg[i] == 1]
    heapq.heapify(leaves)
    edges = []
    for x in seq:
        leaf = heapq.heappop(leaves)
        edges.append((min(leaf, x), max(leaf, x)))
        deg[leaf] -= 1
        deg[x] -= 1
        if deg[x] == 1:
            heapq.heappush(leaves, x)
    u = heapq.heappop(leaves)
    v = heapq.heappop(leaves)
    edges.append((min(u, v), max(u, v)))
    return edges


def random_regular(n, d, rng, trials=600):
    """配对模型 + 拒绝（简单 d-正则图）。失败返回 None。"""
    if (n * d) % 2:
        return None
    for _ in range(trials):
        stubs = [v for v in range(n) for _ in range(d)]
        rng.shuffle(stubs)
        seen = set()
        edges = []
        ok = True
        for i in range(0, len(stubs), 2):
            u, v = stubs[i], stubs[i + 1]
            if u == v:
                ok = False
                break
            e = (u, v) if u < v else (v, u)
            if e in seen:
                ok = False
                break
            seen.add(e)
            edges.append(e)
        if ok:
            return edges
    return None


def random_degree_sequence(deg, rng, trials=800):
    """给定度序列的简单随机图（配对模型 + 拒绝）。失败返回 None。"""
    n = len(deg)
    if sum(deg) % 2:
        return None
    for _ in range(trials):
        stubs = [v for v in range(n) for _ in range(deg[v])]
        rng.shuffle(stubs)
        seen = set()
        edges = []
        ok = True
        for i in range(0, len(stubs), 2):
            u, v = stubs[i], stubs[i + 1]
            if u == v:
                ok = False
                break
            e = (u, v) if u < v else (v, u)
            if e in seen:
                ok = False
                break
            seen.add(e)
            edges.append(e)
        if ok:
            return edges
    return None


def gen_sampled(n, m, frac, rng):
    """抽样多重图：m 条边 = ms 条不同简单边 + mpar 条复制边（重数<=2）。

    允许不连通（低 m 时 20-40% 平行边必然不连通，属 (CS) 定义域）。
    返回 {"edges":[...]} 或 None（结构不可实现）。
    """
    allp = list(itertools.combinations(range(n), 2))
    if m > 2 * n - 2 and m > len(allp):
        return None
    mpar = int(round(frac * m))
    mpar = max(0, min(mpar, m))
    ms = m - mpar
    if ms < 0 or ms > len(allp):
        return None
    mpar = min(mpar, ms)
    base = rng.sample(allp, ms)
    dup = rng.sample(base, mpar) if mpar > 0 else []
    edges = list(base) + list(dup)
    rng.shuffle(edges)
    return {"edges": edges, "frac_eff": (mpar / m) if m else 0.0, "mpar": mpar, "ms": ms}


def gen_constructed(n, m, frac, rng):
    """构造可行多重图 U = T1 ⊎ F2：T1 随机生成树（n-1 边），F2 随机森林（k=m-n+1 边），
    其中约 frac*m 条 F2 边强制复制 T1 的边（平行边），兼顾连通性与 2-森林分解存在性。

    返回 {"edges":[...]} 或 None。重数 <= 2（T1 与 F2 各至多一条同端点边）。
    """
    k = m - (n - 1)
    if k < 0 or k > n - 1:
        return None
    T1 = random_tree(n, rng)
    T1set = set(T1)
    d = min(int(round(frac * m)), k)
    F2 = []
    fset = set()
    ds = DSU(n)
    tries = 0
    while len(F2) < k and tries < 8000:
        tries += 1
        rem = k - len(F2)
        want_dup = (len(F2) < d) and (rng.random() < (d - len(F2)) / max(1, rem))
        if want_dup:
            e = rng.choice(T1)
        else:
            u, v = rng.sample(range(n), 2)
            e = (u, v) if u < v else (v, u)
        if e in fset:
            continue
        if ds.find(e[0]) == ds.find(e[1]):
            continue
        F2.append(e)
        fset.add(e)
        ds.union(e[0], e[1])
    if len(F2) < k:
        return None
    edges = list(T1) + list(F2)
    rng.shuffle(edges)
    ndup = len(edges) - len({(min(u, v), max(u, v)) for u, v in edges})
    return {"edges": edges, "frac_eff": ndup / m if m else 0.0, "mpar": ndup, "ms": m - ndup}


def cubic_plus_edges(n, d=3, t=1, rng=None):
    base = random_regular(n, d, rng)
    if base is None:
        return None
    eset = set(base)
    allp = [e for e in itertools.combinations(range(n), 2) if e not in eset]
    if len(allp) < t:
        return None
    extra = rng.sample(allp, t)
    edges = list(base) + list(extra)
    rng.shuffle(edges)
    return edges


def graph_info(n, edges):
    deg = [0] * n
    cnt = {}
    for u, v in edges:
        deg[u] += 1
        deg[v] += 1
        e = (u, v) if u < v else (v, u)
        cnt[e] = cnt.get(e, 0) + 1
    ds = DSU(n)
    for (u, v) in cnt:
        ds.union(u, v)
    comps = len({ds.find(i) for i in range(n)})
    mult = sum(c - 1 for c in cnt.values())
    return {
        "m": len(edges),
        "m_distinct": len(cnt),
        "max_mult": max(cnt.values()) if cnt else 0,
        "frac_parallel": round(mult / len(edges), 4) if edges else 0.0,
        "min_deg": min(deg) if n else 0,
        "max_deg": max(deg) if n else 0,
        "connected": comps == 1,
        "n_comps": comps,
    }


def classify(n, m, info):
    r = m - n + 1
    if r <= 1:
        tier = "I: r<=1"
    elif r <= n - 4:
        tier = "II: 2<=r<=n-4"
    elif r == n - 3:
        tier = "III: r=n-3 (m=2n-4)"
    else:
        tier = "IV: r>=n-2 (m>=2n-3)"
    kernel = info["min_deg"] >= 3 and r >= 2
    return {
        "r": r,
        "tier": tier,
        "kernel": bool(kernel),
        "in_gap59_residual": bool(kernel and 2 <= r <= n - 4),
        "max_mult": info["max_mult"],
    }


# ------------------------------------------------------------------ 三元组
def role_triples(n):
    """每个无序终端集 {x,y,z} 的 3 个角色类：g=x / g=y / g=z（a,b 顺序由 eta 严格对称）。"""
    out = []
    for x, y, z in itertools.combinations(range(n), 3):
        out.append((x, y, z))
        out.append((y, x, z))
        out.append((z, x, y))
    return out


def set_triples(n):
    return list(itertools.combinations(range(n), 3))


def perm_triples(n, sets):
    """给定无序终端集列表，展成全部 6 个有序排列（用于对称性审计）。"""
    out = []
    for tri in sets:
        out.extend(itertools.permutations(tri))
    return out


# ------------------------------------------------------------------ 单图评估
def _row_compact(r):
    return {
        "g": r["g"], "a": r["a"], "b": r["b"],
        "S": int(r["S"]), "delta": int(r["delta"]),
        "cPS": int(r["cPS"]), "cPP": int(r["cPP"]),
        "cSI": int(r["cSI"]), "cT1T2": int(r["cT1T2"]),
        "C": [int(x) for x in r["C"]],
    }


def _vacuous_aggs(n_tri):
    return {
        "n_tri": n_tri, "maxS": 0, "minS": 0, "n_S_pos": 0, "n_S_zero": n_tri, "n_S_neg": 0,
        "maxAbsS": 0, "maxDef": 0, "minDef": 0, "n_def_pos": 0, "n_def_zero": n_tri,
        "n_def_neg": 0, "sumS": 0, "sumDef": 0, "maxNegsum": 0, "sumNegsum": 0,
        "minMargin": 0, "maxMargin": 0, "n_margin_zero": n_tri, "def_pos_S0_count": 0,
        "def_pos_slack_min": None, "max_def_negsum_ratio": None,
        "scPP_pos": 0, "scPP_zero": n_tri, "scPP_neg": 0,
        "sum_cSI": 0, "sum_cT1T2": 0, "sum_cPS": 0, "sum_cPP": 0,
        "worst_S": None, "worst_Def": None, "tight_row": None,
    }


def _aggregate(res):
    """汇总一个图所有 (g,a,b) 判决的精确整数统计。"""
    n_tri = len(res)
    aggs = {
        "n_tri": n_tri,
        "maxS": None, "minS": None, "n_S_pos": 0, "n_S_zero": 0, "n_S_neg": 0,
        "maxAbsS": 0, "maxDef": None, "minDef": None, "n_def_pos": 0, "n_def_zero": 0,
        "n_def_neg": 0, "sumS": 0, "sumDef": 0, "maxNegsum": 0, "sumNegsum": 0,
        "minMargin": None, "maxMargin": None, "n_margin_zero": 0,
        "def_pos_S0_count": 0, "def_pos_slack_min": None, "max_def_negsum_ratio": None,
        "scPP_pos": 0, "scPP_zero": 0, "scPP_neg": 0,
        "sum_cSI": 0, "sum_cT1T2": 0, "sum_cPS": 0, "sum_cPP": 0,
    }
    worst_S = None
    worst_Def = None
    tight = None
    for r in res:
        s = r["S"]
        d = r["delta"]
        nsum = r["cPS"] + r["cPP"]
        margin = -s
        aggs["sumS"] += s
        aggs["sumDef"] += d
        aggs["sum_cSI"] += r["cSI"]
        aggs["sum_cT1T2"] += r["cT1T2"]
        aggs["sum_cPS"] += r["cPS"]
        aggs["sum_cPP"] += r["cPP"]
        aggs["sumNegsum"] += nsum
        if aggs["maxS"] is None or s > aggs["maxS"]:
            aggs["maxS"] = s
        if aggs["minS"] is None or s < aggs["minS"]:
            aggs["minS"] = s
        if abs(s) > aggs["maxAbsS"]:
            aggs["maxAbsS"] = abs(s)
        if s > 0:
            aggs["n_S_pos"] += 1
        elif s == 0:
            aggs["n_S_zero"] += 1
        else:
            aggs["n_S_neg"] += 1
        if aggs["maxDef"] is None or d > aggs["maxDef"]:
            aggs["maxDef"] = d
        if aggs["minDef"] is None or d < aggs["minDef"]:
            aggs["minDef"] = d
        if d > 0:
            aggs["n_def_pos"] += 1
            if aggs["def_pos_slack_min"] is None or margin < aggs["def_pos_slack_min"]:
                aggs["def_pos_slack_min"] = margin
            if s == 0:
                aggs["def_pos_S0_count"] += 1
        elif d == 0:
            aggs["n_def_zero"] += 1
        else:
            aggs["n_def_neg"] += 1
        if aggs["minMargin"] is None or margin < aggs["minMargin"]:
            aggs["minMargin"] = margin
        if aggs["maxMargin"] is None or margin > aggs["maxMargin"]:
            aggs["maxMargin"] = margin
        if margin == 0:
            aggs["n_margin_zero"] += 1
        if nsum > aggs["maxNegsum"]:
            aggs["maxNegsum"] = nsum
        if nsum > 0:
            ratio = d / nsum
            if aggs["max_def_negsum_ratio"] is None or ratio > aggs["max_def_negsum_ratio"]:
                aggs["max_def_negsum_ratio"] = ratio
        scpp = s + r["cPP"]
        if scpp > 0:
            aggs["scPP_pos"] += 1
        elif scpp == 0:
            aggs["scPP_zero"] += 1
        else:
            aggs["scPP_neg"] += 1
        # 选代表（并列取字典序最小 (g,a,b)）
        # worst_S = 逐三元组 S 最小（最负）实例；worst_Def = delta 最大实例
        keys = (s, r["g"], r["a"], r["b"])
        if worst_S is None or keys < (worst_S["S"], worst_S["g"], worst_S["a"], worst_S["b"]):
            worst_S = r
        key_D = (d, -r["g"], -r["a"], -r["b"])
        if worst_Def is None or key_D > (worst_Def["delta"], -worst_Def["g"], -worst_Def["a"], -worst_Def["b"]):
            worst_Def = r
        if s == 0 and (tight is None or (r["g"], r["a"], r["b"]) < (tight["g"], tight["a"], tight["b"])):
            tight = r
    if aggs["max_def_negsum_ratio"] is not None:
        aggs["max_def_negsum_ratio"] = round(aggs["max_def_negsum_ratio"], 6)
    aggs["worst_S"] = _row_compact(worst_S) if worst_S is not None else None
    aggs["worst_Def"] = _row_compact(worst_Def) if worst_Def is not None else None
    aggs["tight_row"] = _row_compact(tight) if tight is not None else None
    return aggs


def eval_graph(n, edges, triples, gap60=False):
    """pi_dp + eval_all_triples 单图评估；异常/空 pi 一律记录不抛出。"""
    t0 = time.time()
    try:
        pi_list, table, peak = pi_dp(n, edges)
    except RuntimeError as exc:  # 状态数上限
        return {"status": "error", "error": f"pi_dp: {exc}", "n_edges": len(edges),
                "pi_size": 0, "peak": None, "dp_sec": round(time.time() - t0, 4),
                "n_tri": len(triples), "eval_sec": 0.0}
    t1 = time.time()
    row = {"status": "ok", "n_edges": len(edges), "pi_size": len(pi_list), "peak": peak,
           "dp_sec": round(t1 - t0, 4), "n_role_triples": len(triples)}
    if not pi_list:
        row["status"] = "vacuous"
        row["eval_sec"] = 0.0
        row.update(_vacuous_aggs(len(triples)))
        return row
    try:
        res = eval_all_triples(n, pi_list, table, triples=triples)
    except Exception as exc:  # pragma: no cover - 防御
        row["status"] = "error"
        row["error"] = f"eval_all_triples: {type(exc).__name__}: {exc}"
        row["eval_sec"] = round(time.time() - t1, 4)
        return row
    row["eval_sec"] = round(time.time() - t1, 4)
    row.update(_aggregate(res))
    if gap60:
        bad = [r for r in res if r["delta"] != 0]
        row["gap60"] = {
            "n_rows": len(res),
            "n_delta_nonzero": len(bad),
            "max_abs_delta": max((abs(r["delta"]) for r in bad), default=0),
            "offenders": [_row_compact(r) for r in bad[:5]],
        }
    return row


def store_edges(state, key, part, tags, n, m, edges, triples, gap60=False, gen_meta=None):
    info = graph_info(n, edges)
    cls = classify(n, m, info)
    row = eval_graph(n, edges, triples, gap60=gap60)
    row["key"] = key
    row["part"] = part
    row["tags"] = list(tags)
    row["n"] = n
    row["m"] = m
    row["edges"] = flat_edges(edges)
    row["info"] = info
    row["classify"] = cls
    row["gen"] = gen_meta or {}
    row["ts"] = elapsed()
    state["runs"][key] = row
    _log_row(row)
    maybe_save(state)
    return row


def _log_row(row):
    if row.get("status") == "ok":
        log(f"  [{row['part']}] {row['key']}: n={row['n']} m={row['m']} "
            f"pi={row['pi_size']} peak={row['peak']} dp={row['dp_sec']}s ev={row['eval_sec']}s "
            f"J={row['n_tri']} maxS={row['maxS']} maxDef={row['maxDef']} "
            f"def+={row['n_def_pos']} S0={row['n_S_zero']} minMargin={row['minMargin']}")
    else:
        log(f"  [{row['part']}] {row['key']}: n={row['n']} m={row['m']} "
            f"status={row['status']} pi={row['pi_size']}")


# ------------------------------------------------------------------ 状态与续跑
def _new_state():
    return {
        "meta": {
            "task": "team task-2 (R1512-B)",
            "script": "research/r1512b_scan.py",
            "engine": "research/r1510c_engine.py (import-only)",
            "python": platform.python_version(),
            "platform": platform.platform(),
            "created": time.strftime("%Y-%m-%dT%H:%M:%S%z"),
        },
        "config": CONFIG,
        "gates": {},
        "runs": {},
        "cells": {},
        "part4": {},
        "checks": [],
        "summary": {},
    }


def load_state():
    if not os.path.exists(JSON_PATH):
        return _new_state()
    with open(JSON_PATH, "r", encoding="utf-8") as f:
        state = json.load(f)
    base = _new_state()
    for k in ("meta", "config", "gates", "runs", "cells", "part4", "checks", "summary"):
        if k not in state:
            state[k] = base[k]
    return state


def save_state(state, pretty=False):
    state["meta"]["generated_at"] = time.strftime("%Y-%m-%dT%H:%M:%S%z")
    state["meta"]["elapsed_sec"] = elapsed()
    state["meta"]["n_graphs"] = len(state.get("runs", {}))
    tmp = JSON_PATH + f".{os.getpid()}.tmp"
    with open(tmp, "w", encoding="utf-8") as f:
        if pretty:
            json.dump(state, f, ensure_ascii=False, indent=1, sort_keys=True)
        else:
            json.dump(state, f, ensure_ascii=False, sort_keys=True, separators=(",", ":"))
    # Windows: 目标文件可能被 Defender / 索引短暂占用 -> 重试 os.replace
    last_exc = None
    for attempt in range(40):
        try:
            os.replace(tmp, JSON_PATH)
            last_exc = None
            break
        except PermissionError as exc:  # WinError 5/32
            last_exc = exc
            time.sleep(0.05 + 0.01 * attempt)
    if last_exc is not None:
        # 兜底：直接覆盖写（原子性略降，但不丢 main 文件）
        try:
            os.remove(tmp)
        except OSError:
            pass
        with open(JSON_PATH, "w", encoding="utf-8") as f:
            if pretty:
                json.dump(state, f, ensure_ascii=False, indent=1, sort_keys=True)
            else:
                json.dump(state, f, ensure_ascii=False, sort_keys=True,
                          separators=(",", ":"))
    LAST_SAVE[0] = time.time()


def maybe_save(state, force=False):
    if force or (time.time() - LAST_SAVE[0] > 15):
        save_state(state)


# ------------------------------------------------------------------ 抽样单元（带续跑）
def scan_sampled_cell(state, cell_key, keyprefix, part, tags, n, m, target, cap,
                      gap60=False, frac_mode="cycle", store_vacuous=1, deadline=None):
    """在 (cell_key) 上抽样直到 target 个可行图或 cap 次尝试；进度写入 state["cells"]。"""
    triples = role_triples(n)
    prog = state["cells"].get(cell_key)
    if prog is None:
        prog = {"attempts": 0, "found_ok": [], "n_feasible": 0, "vacuous": []}
        state["cells"][cell_key] = prog
    prog.setdefault("vacuous", [])
    prog.setdefault("n_feasible", len(prog["found_ok"]))
    while len(prog["found_ok"]) < target and prog["attempts"] < cap:
        if deadline is not None and time.time() > deadline:
            return prog
        j = prog["attempts"]
        prog["attempts"] += 1
        rng = random.Random(hseed(keyprefix, cell_key, j))
        frac = 0.0 if frac_mode == "zero" else FRACS[j % len(FRACS)]
        gen = gen_sampled(n, m, frac, rng)
        if gen is None:
            continue
        key = f"{keyprefix}|{cell_key}|a{j}"
        if key in state["runs"]:
            row = state["runs"][key]
            if row.get("status") == "ok" and key not in prog["found_ok"]:
                prog["found_ok"].append(key)
            continue
        edges = gen["edges"]
        info = graph_info(n, edges)
        row = eval_graph(n, edges, triples, gap60=gap60)
        row["key"] = key
        row["part"] = part
        row["tags"] = list(tags) + (["simple_control"] if frac_mode == "zero" else [])
        row["n"] = n
        row["m"] = m
        row["edges"] = flat_edges(edges)
        row["info"] = info
        row["classify"] = classify(n, m, info)
        row["gen"] = {"flavor": "simple" if frac_mode == "zero" else "sampled",
                      "frac_req": frac, "frac_eff": gen["frac_eff"],
                      "mpar": gen["mpar"], "attempt": j}
        row["ts"] = elapsed()
        state["runs"][key] = row
        _log_row(row)
        if row.get("status") == "ok":
            prog["found_ok"].append(key)
            prog["n_feasible"] += 1
        else:
            if len(prog["vacuous"]) < store_vacuous:
                prog["vacuous"].append(key)
        maybe_save(state)
    return prog


# ------------------------------------------------------------------ 第 1 部分
def scan_part1(state, deadline=None):
    cells = [(n, m) for n in P1_N for m in range(n, 2 * n - 1)]
    log(f"[P1] start: {len(cells)} cells n=9..14 m=n..2n-2; "
        f"constructed={P1_CONSTRUCTED}/cell sampled_target={P1_SAMPLED_TARGET}/cell")
    for ci, (n, m) in enumerate(cells):
        if deadline is not None and time.time() > deadline:
            log("[P1] deadline reached, stop")
            return False
        ck = f"p1|{n}|{m}"
        triples = role_triples(n)
        # --- 构造口径（保证可行；20-40% 平行边受 k/m 上限约束）
        made = 0
        s = 0
        while made < P1_CONSTRUCTED and s < P1_CONSTRUCTED * 4:
            key = f"p1c|n{n}|m{m}|s{s}"
            if key in state["runs"]:
                made += 1
                s += 1
                continue
            edges = None
            frac = None
            for t in range(5):
                frac = FRACS[(s + t) % len(FRACS)]
                gen = gen_constructed(n, m, frac, random.Random(hseed("p1c", n, m, s, t)))
                if gen is not None:
                    edges = gen["edges"]
                    break
            if edges is None:
                log(f"[P1] WARN constructed gen failed n={n} m={m} s={s}")
                s += 1
                continue
            info = graph_info(n, edges)
            store_edges(state, key, "p1c", ["constructed", f"req_frac={frac:.2f}"], n, m, edges,
                        triples, gen_meta={"flavor": "constructed", "frac_req": round(frac, 3),
                                           "frac_eff": round(info["frac_parallel"], 4)})
            made += 1
            s += 1
        # --- 抽样口径（真实性覆盖：允许不连通/不可行）
        cap = P1_SAMPLED_CAP_A if m <= 2 * n - 4 else P1_SAMPLED_CAP_B
        prog = scan_sampled_cell(state, ck, "p1s", "p1s", ["sampled"], n, m,
                                 target=P1_SAMPLED_TARGET, cap=cap, gap60=False,
                                 frac_mode="cycle", store_vacuous=2, deadline=deadline)
        n_ok = sum(1 for r in state["runs"].values()
                   if r.get("part") in ("p1c", "p1s") and r.get("n") == n
                   and r.get("m") == m and r.get("status") == "ok")
        n_vac = sum(1 for r in state["runs"].values()
                    if r.get("part") in ("p1c", "p1s") and r.get("n") == n
                    and r.get("m") == m and r.get("status") == "vacuous")
        log(f"[P1 {ci + 1}/{len(cells)}] n={n} m={m}: ok={n_ok} vac={n_vac} "
            f"sampled_attempts={prog['attempts']} feasible={len(prog['found_ok'])} "
            f"elapsed={elapsed()}s")
        maybe_save(state, force=True)
    return True


def scan_specials(state, deadline=None):
    """n=12 3-正则/4-正则（任务硬要求）+ 核区补充探针。"""
    specs = []
    for s in range(R12_CUBIC):
        specs.append(("p1reg", "regular3", {"n": 12, "d": 3}, s,
                      ["regular3", "kernel", "n12"], f"n12_3regular_s{s}"))
    for s in range(R12_REG4):
        specs.append(("p1reg", "regular4", {"n": 12, "d": 4}, s,
                      ["regular4", "n12", "vacuous_expected"], f"n12_4regular_s{s}"))
    for s in range(SUPP_N14_CUBIC):
        specs.append(("p1reg", "regular3", {"n": 14, "d": 3}, s,
                      ["supp", "regular3", "kernel", "n14"], f"n14_3regular_s{s}"))
    for s in range(SUPP_N13_KERNEL):
        specs.append(("p1reg", "degseq", {"n": 13, "deg": [4] + [3] * 12}, s,
                      ["supp", "kernel", "near_cubic", "n13"], f"n13_deg4_3x12_s{s}"))
    for t in (1, 2):
        for s in range(SUPP_N14_PLUS):
            specs.append(("p1reg", "cubic_plus", {"n": 14, "d": 3, "t": t}, s,
                          ["supp", "kernel", "cubic_plus", f"n14_plus{t}"],
                          f"n14_cubic_plus{t}_s{s}"))
    n_total = len(specs)
    log(f"[P1spec] start: {n_total} special graphs (n=12 cubic x{R12_CUBIC}, "
        f"n=12 4-regular x{R12_REG4}, supp n=14 cubic x{SUPP_N14_CUBIC}, "
        f"n=13 near-cubic x{SUPP_N13_KERNEL}, n=14 cubic+edges)")
    for i, (part, kind, kmeta, s, tags, label) in enumerate(specs):
        if deadline is not None and time.time() > deadline:
            log("[P1spec] deadline reached, stop")
            return False
        key = f"{part}|{kind}|{label}"
        if key in state["runs"]:
            continue
        rng = random.Random(hseed("p1reg", label))
        edges = None
        if kind == "regular3" or kind == "regular4":
            d = kmeta["d"]
            for t in range(6):
                edges = random_regular(kmeta["n"], d, random.Random(hseed("p1reg", label, t)))
                if edges is not None:
                    break
        elif kind == "degseq":
            for t in range(6):
                edges = random_degree_sequence(kmeta["deg"],
                                               random.Random(hseed("p1reg", label, t)))
                if edges is not None:
                    break
        elif kind == "cubic_plus":
            for t in range(6):
                edges = cubic_plus_edges(kmeta["n"], kmeta["d"], kmeta["t"],
                                         random.Random(hseed("p1reg", label, t)))
                if edges is not None:
                    break
        if edges is None:
            log(f"[P1spec] WARN gen failed {label} ({kind})")
            continue
        n = kmeta["n"]
        m = len(edges)
        info = graph_info(n, edges)
        store_edges(state, key, part, tags, n, m, edges, role_triples(n),
                    gen_meta={"flavor": kind, "label": label,
                              "frac_eff": round(info["frac_parallel"], 4)})
        maybe_save(state, force=False)
    return True


# ------------------------------------------------------------------ 第 2 部分
def scan_part2(state, deadline=None):
    log(f"[P2] start: n=8..12, m=2n-4; 每 n: constructed={P2_CONSTRUCTED} + "
        f"sampled_target={P2_SAMPLED_TARGET} + simple_control={P2_SIMPLE_TARGET}")
    for n in P2_N:
        if deadline is not None and time.time() > deadline:
            log("[P2] deadline reached, stop")
            return False
        m = 2 * n - 4
        triples = role_triples(n)
        # --- 构造多重图（保证可行）
        made = 0
        s = 0
        while made < P2_CONSTRUCTED and s < 2 * P2_CONSTRUCTED + 10:
            key = f"p2c|n{n}|s{s}"
            if key in state["runs"]:
                made += 1
                s += 1
                continue
            edges = None
            frac = None
            for t in range(6):
                frac = FRACS[(s + t) % len(FRACS)]
                gen = gen_constructed(n, m, frac, random.Random(hseed("p2c", n, s, t)))
                if gen is not None:
                    edges = gen["edges"]
                    break
            if edges is None:
                log(f"[P2] WARN constructed gen failed n={n} s={s}")
                s += 1
                continue
            info = graph_info(n, edges)
            store_edges(state, key, "p2c", ["multigraph", "constructed",
                                           f"req_frac={frac:.2f}"],
                        n, m, edges, triples, gap60=True,
                        gen_meta={"flavor": "constructed", "frac_req": round(frac, 3),
                                  "frac_eff": round(info["frac_parallel"], 4)})
            made += 1
            s += 1
        # --- 抽样多重图（可行者）
        prog_s = scan_sampled_cell(state, f"p2s|n{n}", "p2s", "p2s", ["multigraph", "sampled"],
                                   n, m, target=P2_SAMPLED_TARGET, cap=P2_SAMPLED_CAP,
                                   gap60=True, frac_mode="cycle", store_vacuous=1,
                                   deadline=deadline)
        # --- 简单图对照
        prog_simple = scan_sampled_cell(state, f"p2simple|n{n}", "p2simple", "p2simple",
                                        ["simple_control"], n, m, target=P2_SIMPLE_TARGET,
                                        cap=P2_SIMPLE_CAP, gap60=True, frac_mode="zero",
                                        store_vacuous=1, deadline=deadline)
        rows = [r for r in state["runs"].values() if r.get("n") == n and r.get("m") == m
                and r.get("part") in ("p2c", "p2s")]
        n_ok = sum(1 for r in rows if r.get("status") == "ok")
        log(f"[P2] n={n} m={m}: multigraph_ok={n_ok} "
            f"(constructed={sum(1 for r in rows if r.get('part') == 'p2c' and r.get('status') == 'ok')}, "
            f"sampled={sum(1 for r in rows if r.get('part') == 'p2s' and r.get('status') == 'ok')}, "
            f"attempts={prog_s['attempts']}) simple_ok="
            f"{sum(1 for r in state['runs'].values() if r.get('part') == 'p2simple' and r.get('n') == n and r.get('m') == m and r.get('status') == 'ok')} "
            f"attempts={prog_simple['attempts']} elapsed={elapsed()}s")
        maybe_save(state, force=True)
    return True


# ------------------------------------------------------------------ 第 4 部分（翻转像解剖）
def _flip_anatomy(n, edges, triples_sel):
    """对给定图枚举全部合法二染；对选定的 (g,a,b) 统计 (S,I) 染色的跨 A 块 B 边数
    分布与单边翻转像类型分布。triples_sel = [(g,a,b), ...]（须 S<0）。"""
    m = len(edges)
    keys = [tuple(t) for t in triples_sel]
    stats = {}
    for t in keys:
        stats[t] = {"n_SI": 0, "cross_hist": {}, "flip_types": {}, "flip_count": 0,
                    "n_valid_colorings": 0, "C": [[0] * 5 for _ in range(5)],
                    "S_mask": 0, "cross_hist_all_types": {}}
    dA, dB = RDSU(n), RDSU(n)
    tnames = TYPES
    nodes = [0]
    failed = {"err": None}

    def leaf(mask):
        for t in keys:
            g, a, b = t
            ta = type_of_partition_tuple(dA, n, g, a, b)
            tb = type_of_partition_tuple(dB, n, g, a, b)
            st = stats[t]
            ia, ib = TIDX[ta], TIDX[tb]
            st["C"][ia][ib] += 1
            st["S_mask"] += ETA[ia][ib]
            if ta != "S" or tb != "I":
                continue
            st["n_SI"] += 1
            cross = []
            for j, (u, v) in enumerate(edges):
                if mask & (1 << j):
                    continue  # A 边
                if dA.find(u) != dA.find(v):
                    cross.append(j)
            k = len(cross)
            st["cross_hist"][k] = st["cross_hist"].get(k, 0) + 1
            for j in cross:
                u, v = edges[j]
                # A' = A + e（翻转 e 到 A 侧）
                s = dA.snap()
                dA.union(u, v)
                ta2 = type_of_partition_tuple(dA, n, g, a, b)
                dA.roll(s)
                # B' = B - e：重建 B 森林
                dB2 = RDSU(n)
                for j2, (u2, v2) in enumerate(edges):
                    if j2 == j:
                        continue
                    if mask & (1 << j2):
                        continue  # A 边
                    dB2.union(u2, v2)
                tb2 = type_of_partition_tuple(dB2, n, g, a, b)
                key2 = f"{ta2},{tb2}"
                st["flip_types"][key2] = st["flip_types"].get(key2, 0) + 1
                st["flip_count"] += 1

    def dfs(i, mask):
        nodes[0] += 1
        if nodes[0] > 4_000_000:
            raise RuntimeError("node cap")
        if i == m:
            leaf(mask)
            return
        u, v = edges[i]
        s = dA.snap()
        if dA.union(u, v):
            dfs(i + 1, mask | (1 << i))
        dA.roll(s)
        s = dB.snap()
        if dB.union(u, v):
            dfs(i + 1, mask)
        dB.roll(s)

    try:
        dfs(0, 0)
    except RuntimeError as exc:
        failed["err"] = str(exc)
    return {"nodes": nodes[0], "node_cap_hit": failed["err"] is not None,
            "stats": {f"{g},{a},{b}": v for (g, a, b), v in stats.items()}}


def scan_part4(state, deadline=None):
    log("[P4] start: m=2n-4 图上 (S,I) 染色跨 A 块边数 + 单边翻转像（F1/F2 独立复核）")
    for n in P2_N:
        if deadline is not None and time.time() > deadline:
            log("[P4] deadline reached, stop")
            return False
        m = 2 * n - 4
        rows = [r for r in state["runs"].values()
                if r.get("n") == n and r.get("m") == m
                and r.get("part") in ("p2c", "p2s") and r.get("status") == "ok"]
        rows.sort(key=lambda r: r["key"])
        neg = [r for r in rows if r.get("n_S_neg", 0) > 0]
        picks = (neg[:CONFIG["p4"]["max_graphs_per_n"]]
                 if len(neg) >= CONFIG["p4"]["max_graphs_per_n"]
                 else rows[:CONFIG["p4"]["max_graphs_per_n"]])
        for row in picks:
            key = f"p4|{row['key']}"
            if key in state["part4"]:
                continue
            if deadline is not None and time.time() > deadline:
                log("[P4] deadline reached, stop")
                return False
            edges = unflat_edges(row["edges"])
            triples = role_triples(n)
            try:
                pi_list, table, peak = pi_dp(n, edges)
                if not pi_list:
                    state["part4"][key] = {"status": "vacuous", "src": row["key"]}
                    save_state(state)
                    continue
                res = eval_all_triples(n, pi_list, table, triples=triples)
            except Exception as exc:  # pragma: no cover - 防御
                state["part4"][key] = {"status": "error", "src": row["key"],
                                       "error": f"{type(exc).__name__}: {exc}"}
                maybe_save(state)
                continue
            negs = [r for r in res if r["S"] < 0]
            if not negs:
                state["part4"][key] = {"status": "no_negative", "src": row["key"]}
                maybe_save(state)
                continue
            negs.sort(key=lambda r: (r["S"], r["g"], r["a"], r["b"]))
            sel = []
            seen = set()
            for r in (negs[0], negs[len(negs) // 2], negs[-1]):
                t = (r["g"], r["a"], r["b"])
                if t in seen:
                    continue
                seen.add(t)
                sel.append(t)
            sel = sel[:CONFIG["p4"]["max_triples_per_graph"]]
            rec = _flip_anatomy(n, edges, sel)
            rec["src"] = row["key"]
            rec["n"] = n
            rec["m"] = m
            rec["status"] = "ok"
            rec["engine_rows"] = {f"{r['g']},{r['a']},{r['b']}": {"S": int(r["S"]),
                                                                 "cSI": int(r["cSI"]),
                                                                 "cPS": int(r["cPS"]),
                                                                 "cPP": int(r["cPP"])}
                                  for r in res if (r["g"], r["a"], r["b"]) in set(sel)}
            # 引擎 S 与掩码枚举 S 对撞
            mism = 0
            for t in sel:
                k2 = f"{t[0]},{t[1]},{t[2]}"
                if rec["stats"][k2]["S_mask"] != rec["engine_rows"][k2]["S"]:
                    mism += 1
            rec["S_mask_vs_engine_mismatch"] = mism
            state["part4"][key] = rec
            log(f"  [P4] {row['key']}: n={n} triples={len(sel)} nodes={rec['nodes']} "
                f"SI={sum(v['n_SI'] for v in rec['stats'].values())} "
                f"mismatch={mism} elapsed={elapsed()}s")
            maybe_save(state, force=True)
    return True


# ------------------------------------------------------------------ 对撞门
def _pick_runs(state, pred, limit, sort_key=None):
    rows = [r for r in state["runs"].values() if pred(r)]
    rows.sort(key=sort_key or (lambda r: r["key"]))
    return rows[:limit]


def _engine_selftest():
    cmd = [sys.executable, os.path.join(HERE, "r1510c_engine.py"), "selftest"]
    try:
        env = dict(os.environ)
        env["PYTHONIOENCODING"] = "utf-8"
        proc = subprocess.run(cmd, capture_output=True, text=True,
                              encoding="utf-8", errors="replace", env=env,
                              cwd=os.path.dirname(HERE), timeout=1200)
        out = (proc.stdout or "") + (proc.stderr or "")
        ok = proc.returncode == 0 and "ALL SELFTESTS PASSED" in out
        return {"cmd": cmd, "returncode": proc.returncode, "passed": bool(ok),
                "tail": out.strip().splitlines()[-30:]}
    except Exception as exc:  # pragma: no cover - 防御
        return {"cmd": cmd, "returncode": None, "passed": False,
                "error": f"{type(exc).__name__}: {exc}"}


def run_checks(state, deadline=None):
    checks = []
    gates = state["gates"]

    # --- 0. 引擎 selftest（独立脚本，DP/DFS 对撞 + atlas 回归）
    if "engine_selftest" not in gates:
        log("[CHK] engine selftest ...")
        gates["engine_selftest"] = _engine_selftest()
        save_state(state)
    st = gates["engine_selftest"]
    checks.append({"kind": "engine_selftest", "passed": bool(st.get("passed")),
                   "returncode": st.get("returncode"), "tail": st.get("tail")})
    log(f"[CHK] engine_selftest passed={st.get('passed')} rc={st.get('returncode')}")

    # --- 1. pi_dfs vs pi_dp（同引擎内两独立实现，小 m）
    picks = _pick_runs(state, lambda r: r.get("status") == "ok" and r["m"] <= 11
                       and r["n"] <= 10, 3)
    res1 = []
    for r in picks:
        n = r["n"]
        edges = unflat_edges(r["edges"])
        pi_list, table, _ = pi_dp(n, edges)
        dp = {(table.parts[ia], table.parts[ib]): w for ia, ib, w in pi_list}
        dfs = pi_dfs(n, edges)
        res1.append({"key": r["key"], "m": r["m"], "n_pi_dp": len(dp),
                     "n_pi_dfs": len(dfs), "equal": dp == dfs})
    checks.append({"kind": "pi_dfs_vs_pi_dp", "passed": all(x["equal"] for x in res1),
                   "details": res1})
    log(f"[CHK] pi_dfs vs pi_dp: {sum(1 for x in res1 if x['equal'])}/{len(res1)} equal")

    # --- 2. S_direct vs pi 口径（引擎内独立逐叶累加）
    picks = _pick_runs(state, lambda r: r.get("status") == "ok" and r["m"] <= 12
                       and r["n"] <= 10, 3)
    res2 = []
    for r in picks:
        n = r["n"]
        edges = unflat_edges(r["edges"])
        pi_list, table, _ = pi_dp(n, edges)
        if not pi_list:
            continue
        t = role_triples(n)[0]
        row = eval_all_triples(n, pi_list, table, triples=[t])[0]
        sd = S_direct(n, edges, *t)
        res2.append({"key": r["key"], "triple": list(t), "S_pi": int(row["S"]),
                     "S_direct": int(sd), "equal": int(row["S"]) == int(sd)})
    checks.append({"kind": "S_direct_vs_pi", "passed": all(x["equal"] for x in res2),
                   "details": res2})
    log(f"[CHK] S_direct vs pi: {sum(1 for x in res2 if x['equal'])}/{len(res2)} equal")

    # --- 3. 第二独立实现（r1511a_split_lab.S_buckets）对撞：S 与 25 桶
    try:
        import r1511a_split_lab as lab  # noqa: N813
        have_lab = True
    except Exception as exc:  # pragma: no cover - 防御
        have_lab = False
        checks.append({"kind": "r1511a_buckets", "passed": None,
                       "error": f"import failed: {type(exc).__name__}: {exc}"})
        log(f"[CHK] r1511a import failed: {exc}")
    if have_lab:
        pool = [r for r in state["runs"].values()
                if r.get("status") == "ok" and r["m"] <= CONFIG["checks"]["r1511a_max_m"]]
        # 多样性选择：核区 / m=2n-4 / 中段 / 高 m
        pool.sort(key=lambda r: (r["m"], r["n"], r["key"]))
        chosen = []
        def _take(pred):
            for r in pool:
                if pred(r) and r["key"] not in {c["key"] for c in chosen}:
                    chosen.append(r)
                    return
        _take(lambda r: r["info"]["min_deg"] >= 3)
        _take(lambda r: r["m"] == 2 * r["n"] - 4)
        _take(lambda r: r["m"] == 2 * r["n"] - 5)
        _take(lambda r: r["m"] <= r["n"] + 1)
        remaining = [r for r in pool if r["key"] not in {c["key"] for c in chosen}]
        for step in range(4, min(8, len(remaining) + 4)):
            if len(chosen) >= 6:
                break
            idx = (step * len(remaining)) // max(1, 8) if remaining else 0
            chosen.append(remaining[idx])
        res3 = []
        n_calls = 0
        for r in chosen:
            if n_calls >= 10:
                break
            n = r["n"]
            edges = unflat_edges(r["edges"])
            pi_list, table, _ = pi_dp(n, edges)
            triples = role_triples(n)
            worst = r.get("worst_S")
            cand = [(worst["g"], worst["a"], worst["b"])] if worst else [triples[0]]
            if r["m"] <= 13:
                cand.append(triples[1])
            rows = eval_all_triples(n, pi_list, table, triples=cand)
            for row, t in zip(rows, cand):
                if n_calls >= 10:
                    break
                n_calls += 1
                t0 = time.time()
                S2, C2, cols = lab.S_buckets(n, edges, *t)
                dt = round(time.time() - t0, 3)
                engC = {t2: {s2: 0 for s2 in TYPES} for t2 in TYPES}
                for ia in range(5):
                    for ib in range(5):
                        v = int(row["C"][5 * ia + ib])
                        if v:
                            engC[TYPES[ia]][TYPES[ib]] = v
                bucket_ok = all(engC[ta][tb] == C2[ta][tb] for ta in TYPES for tb in TYPES)
                res3.append({"key": r["key"], "n": n, "m": r["m"], "triple": list(t),
                             "S_engine": int(row["S"]), "S_lab": int(S2),
                             "C_equal": bool(bucket_ok), "n_colorings": len(cols),
                             "sec": dt})
        checks.append({"kind": "r1511a_buckets", "passed": all(
            x["S_engine"] == x["S_lab"] and x["C_equal"] for x in res3),
            "n_calls": len(res3), "details": res3})
        log(f"[CHK] r1511a buckets: {sum(1 for x in res3 if x['S_engine'] == x['S_lab'] and x['C_equal'])}"
            f"/{len(res3)} equal")

    # --- 4. 终端置换对称性审计：S 非全对称、Def 全对称、a<->b 严格对称
    picks = _pick_runs(state, lambda r: r.get("status") == "ok" and r["m"] <= 2 * r["n"] - 4,
                       6, sort_key=lambda r: (r["m"], r["key"]))
    res4 = []
    bad_a = bad_b = 0
    badS_perm = 0
    tot_sets = 0
    for r in picks:
        n = r["n"]
        edges = unflat_edges(r["edges"])
        pi_list, table, _ = pi_dp(n, edges)
        if not pi_list:
            continue
        sets = set_triples(n)[:4]
        all_t = perm_triples(n, sets) + [(x, z, y) for (x, y, z) in perm_triples(n, sets)]
        rows = {(q["g"], q["a"], q["b"]): q
                for q in eval_all_triples(n, pi_list, table, triples=all_t)}
        for tri in sets:
            perms = list(itertools.permutations(tri))
            valsD = {int(rows[p]["delta"]) for p in perms}
            valsS = {int(rows[p]["S"]) for p in perms}
            tot_sets += 1
            bad_b += (len(valsD) > 1)
            badS_perm += (len(valsS) > 1)
        for tri in sets:
            x, y, z = tri
            bad_a += (int(rows[(x, y, z)]["S"]) != int(rows[(x, z, y)]["S"]))
        res4.append({"key": r["key"], "n": n, "m": r["m"],
                     "sets": [list(s) for s in sets]})
    checks.append({"kind": "permutation_symmetry_audit",
                   "passed": (bad_b == 0 and bad_a == 0),
                   "detail": {"terminal_sets_checked": tot_sets,
                              "Def_permutation_mismatch": bad_b,
                              "S_permutation_mismatch_mid_range": badS_perm,
                              "S_g_swap_or_ab_mismatch": bad_a,
                              "note": "S 在 a<->b 下严格不变（eta 点态对称）；"
                                      "S 在一般置换下不必不变 → 故每图用 3 个角色类；"
                                      "Def 在全部 6 置换下实测不变。"}})
    log(f"[CHK] symmetry audit: sets={tot_sets} badDef={bad_b} badSperm={badS_perm} bad_a={bad_a}")

    # --- 5. Def 与 C 定义自洽（由 C 重算 delta）
    picks = _pick_runs(state, lambda r: r.get("status") == "ok", 2)
    res5 = []
    for r in picks:
        n = r["n"]
        edges = unflat_edges(r["edges"])
        pi_list, table, _ = pi_dp(n, edges)
        t = role_triples(n)[0]
        row = eval_all_triples(n, pi_list, table, triples=[t])[0]
        C = [int(x) for x in row["C"]]
        d = C[TIDX["S"] * 5 + TIDX["I"]] - C[TIDX["P"] * 5 + TIDX["T1"]] \
            - C[TIDX["P"] * 5 + TIDX["T2"]] - C[TIDX["T1"] * 5 + TIDX["T2"]]
        res5.append({"key": r["key"], "delta_row": int(row["delta"]),
                     "delta_from_C": int(d), "equal": int(row["delta"]) == int(d)})
    checks.append({"kind": "delta_from_C", "passed": all(x["equal"] for x in res5),
                   "details": res5})
    log(f"[CHK] delta from C: {sum(1 for x in res5 if x['equal'])}/{len(res5)} equal")

    state["checks"] = checks
    save_state(state)
    n_pass = sum(1 for c in checks if c.get("passed"))
    log(f"[CHK] checks done: {n_pass}/{len(checks)} passed, elapsed={elapsed()}s")
    return all(c.get("passed") for c in checks)


# ------------------------------------------------------------------ 汇总
def _stat_bucket(rows):
    """对若干图行做判决级汇总（仅 status=ok 的行）。"""
    rows = [r for r in rows if r.get("status") == "ok"]
    out = {"graphs": len(rows)}
    if not rows:
        return out
    J = sum(r["n_tri"] for r in rows)
    out.update({
        "judgments": J,
        "maxS": max(r["maxS"] for r in rows),
        "minS": min(r["minS"] for r in rows),
        "n_S_pos": sum(r["n_S_pos"] for r in rows),
        "n_S_zero": sum(r["n_S_zero"] for r in rows),
        "n_S_neg": sum(r["n_S_neg"] for r in rows),
        "maxAbsS": max(r["maxAbsS"] for r in rows),
        "maxDef": max(r["maxDef"] for r in rows),
        "minDef": min(r["minDef"] for r in rows),
        "n_def_pos": sum(r["n_def_pos"] for r in rows),
        "n_def_zero": sum(r["n_def_zero"] for r in rows),
        "n_def_neg": sum(r["n_def_neg"] for r in rows),
        "sumDef": sum(r["sumDef"] for r in rows),
        "sumS": sum(r["sumS"] for r in rows),
        "minMargin": min(r["minMargin"] for r in rows),
        "n_margin_zero": sum(r["n_margin_zero"] for r in rows),
        "maxNegsum": max(r["maxNegsum"] for r in rows),
        "sumNegsum": sum(r["sumNegsum"] for r in rows),
        "def_pos_S0_count": sum(r["def_pos_S0_count"] for r in rows),
        "def_pos_slack_min": min((r["def_pos_slack_min"] for r in rows
                                  if r["def_pos_slack_min"] is not None), default=None),
        "scPP_pos": sum(r["scPP_pos"] for r in rows),
        "scPP_zero": sum(r["scPP_zero"] for r in rows),
        "scPP_neg": sum(r["scPP_neg"] for r in rows),
        "sum_cPS": sum(r["sum_cPS"] for r in rows),
        "sum_cPP": sum(r["sum_cPP"] for r in rows),
        "sum_cSI": sum(r["sum_cSI"] for r in rows),
        "sum_cT1T2": sum(r["sum_cT1T2"] for r in rows),
    })
    out["def_pos_ratio"] = round(out["n_def_pos"] / J, 4) if J else None
    out["S_zero_ratio"] = round(out["n_S_zero"] / J, 4) if J else None
    out["margin_zero_ratio"] = round(out["n_margin_zero"] / J, 4) if J else None
    out["ratio_max"] = max((r["max_def_negsum_ratio"] for r in rows
                            if r["max_def_negsum_ratio"] is not None), default=None)
    return out


def _worst_S_key(r):
    """最差 S 实例 = 逐三元组 minS 最负者；同分时取 |S| 更大、key 字典序更大。"""
    return (-(r.get("minS") or 0), -(r.get("maxAbsS") or 0), r["key"])


def _worst_of(rows, field, getter):
    rows = [r for r in rows if r.get("status") == "ok"]
    if not rows:
        return None
    best = max(rows, key=getter)
    rec = {"key": best["key"], "n": best["n"], "m": best["m"],
           "graph_minS": best.get("minS"), "graph_maxDef": best.get("maxDef")}
    if field == "worst_S" and best.get("worst_S"):
        rec.update(best["worst_S"])
        rec["edges"] = best["edges"]
    elif field == "worst_Def" and best.get("worst_Def"):
        rec.update(best["worst_Def"])
        rec["edges"] = best["edges"]
    return rec


def build_part1(state):
    cells = []
    all_rows = []
    for n in P1_N:
        for m in range(n, 2 * n - 1):
            rows = [r for r in state["runs"].values()
                    if r.get("part") in ("p1c", "p1s") and r.get("n") == n
                    and r.get("m") == m]
            ok = [r for r in rows if r.get("status") == "ok"]
            vac = [r for r in rows if r.get("status") == "vacuous"]
            err = [r for r in rows if r.get("status") == "error"]
            prog = state["cells"].get(f"p1|{n}|{m}", {})
            entry = {"n": n, "m": m, "r": m - n + 1,
                     "tier": classify(n, m, {"min_deg": 0, "max_mult": 0})["tier"],
                     "n_ok": len(ok), "n_vacuous": len(vac), "n_error": len(err),
                     "n_constructed": sum(1 for r in ok if r["part"] == "p1c"),
                     "n_sampled": sum(1 for r in ok if r["part"] == "p1s"),
                     "sampled_attempts": prog.get("attempts"),
                     "sampled_feasible": sum(1 for k in prog.get("found_ok", [])
                                             if state["runs"].get(k, {}).get("status") == "ok"),
                     "frac_parallel_vals": sorted({r["info"]["frac_parallel"] for r in ok}),
                     "min_deg_min": min((r["info"]["min_deg"] for r in ok), default=None),
                     "n_kernel": sum(1 for r in ok if r["classify"]["kernel"]),
                     "n_connected": sum(1 for r in ok if r["info"]["connected"]),
                     }
            entry.update(_stat_bucket(ok))
            entry["worst_S"] = _worst_of(ok, "worst_S", _worst_S_key)
            entry["worst_Def"] = _worst_of(ok, "worst_Def", lambda r: (r["maxDef"], r["key"]))
            cells.append(entry)
            all_rows.extend(ok)
    totals = _stat_bucket(all_rows)
    totals.update({
        "cells_planned": len(cells),
        "cells_with_ok": sum(1 for c in cells if c["n_ok"] > 0),
        "cells_without_ok": [f"{c['n']},{c['m']}" for c in cells if c["n_ok"] == 0],
        "graphs_vacuous": sum(1 for r in state["runs"].values()
                              if r.get("part") in ("p1c", "p1s")
                              and r.get("status") == "vacuous"),
        "worst_S_overall": _worst_of(all_rows, "worst_S", _worst_S_key),
        "worst_Def_overall": _worst_of(all_rows, "worst_Def", lambda r: (r["maxDef"], r["key"])),
    })
    return {"cells": cells, "totals": totals}


def build_part1_specials(state):
    groups = {}
    rows = [r for r in state["runs"].values() if r.get("part") == "p1reg"]
    ok = [r for r in rows if r.get("status") == "ok"]
    vac = [r for r in rows if r.get("status") == "vacuous"]
    by_tag = {}
    for r in ok:
        for tag in r.get("tags", []):
            by_tag.setdefault(tag, []).append(r)
    for tag, rs in by_tag.items():
        groups[tag] = _stat_bucket(rs)
    return {"n_graphs": len(rows), "n_ok": len(ok), "n_vacuous": len(vac),
            "n_error": sum(1 for r in rows if r.get("status") == "error"),
            "totals": _stat_bucket(ok),
            "by_tag": groups,
            "kernel_totals": _stat_bucket([r for r in ok if r["classify"]["kernel"]]),
            "worst_S": _worst_of(ok, "worst_S", _worst_S_key),
            "worst_Def": _worst_of(ok, "worst_Def", lambda r: (r["maxDef"], r["key"])),
            "rows": [{"key": r["key"], "n": r["n"], "m": r["m"], "status": r.get("status"),
                      "pi_size": r.get("pi_size"), "maxS": r.get("maxS"),
                      "maxDef": r.get("maxDef"), "n_S_pos": r.get("n_S_pos"),
                      "n_S_zero": r.get("n_S_zero"), "n_tri": r.get("n_tri"),
                      "tags": r.get("tags"), "min_deg": r["info"]["min_deg"]}
                     for r in rows]}


def build_part2(state):
    out = []
    all_rows = []
    for n in P2_N:
        m = 2 * n - 4
        rows = [r for r in state["runs"].values() if r.get("n") == n and r.get("m") == m]
        ok_mult = [r for r in rows if r.get("status") == "ok" and r.get("part") in ("p2c", "p2s")]
        ok_simple = [r for r in rows if r.get("status") == "ok" and r.get("part") == "p2simple"]
        vac = [r for r in rows if r.get("status") == "vacuous"]
        err = [r for r in rows if r.get("status") == "error"]
        gap = {"n_graphs": 0, "n_rows": 0, "n_mismatch": 0, "max_abs_delta": 0,
               "offenders": []}
        for r in ok_mult + ok_simple:
            g = r.get("gap60")
            if not g:
                continue
            gap["n_graphs"] += 1
            gap["n_rows"] += g["n_rows"]
            gap["n_mismatch"] += g["n_delta_nonzero"]
            gap["max_abs_delta"] = max(gap["max_abs_delta"], g["max_abs_delta"])
            if g["n_delta_nonzero"] and len(gap["offenders"]) < 10:
                for off in g["offenders"]:
                    o = dict(off)
                    o["key"] = r["key"]
                    gap["offenders"].append(o)
        entry = {"n": n, "m": m, "r": m - n + 1,
                 "n_multigraph": len(ok_mult),
                 "n_constructed": sum(1 for r in ok_mult if r["part"] == "p2c"),
                 "n_sampled": sum(1 for r in ok_mult if r["part"] == "p2s"),
                 "n_simple_control": len(ok_simple),
                 "n_vacuous": len(vac), "n_error": len(err),
                 "gap60": gap}
        entry.update(_stat_bucket(ok_mult))
        simple_stats = _stat_bucket(ok_simple)
        entry["simple_control_stats"] = simple_stats
        entry["frac_parallel_vals"] = sorted({r["info"]["frac_parallel"] for r in ok_mult})
        entry["min_deg_min"] = min((r["info"]["min_deg"] for r in ok_mult), default=None)
        entry["n_kernel"] = sum(1 for r in ok_mult if r["classify"]["kernel"])
        entry["worst_S"] = _worst_of(ok_mult, "worst_S", _worst_S_key)
        entry["worst_Def"] = _worst_of(ok_mult, "worst_Def", lambda r: (r["maxDef"], r["key"]))
        entry["cPS_max"] = max((r["sum_cPS"] for r in ok_mult), default=0)
        entry["cPP_max"] = max((r["sum_cPP"] for r in ok_mult), default=0)
        out.append(entry)
        all_rows.extend(ok_mult)
    totals = _stat_bucket(all_rows)
    totals.update({
        "n_graphs_multigraph": sum(e["n_multigraph"] for e in out),
        "n_graphs_simple_control": sum(e["n_simple_control"] for e in out),
        "per_n_min_multigraph": min(e["n_multigraph"] for e in out) if out else 0,
        "gap60_total": {
            "n_graphs": sum(e["gap60"]["n_graphs"] for e in out),
            "n_rows": sum(e["gap60"]["n_rows"] for e in out),
            "n_mismatch": sum(e["gap60"]["n_mismatch"] for e in out),
            "max_abs_delta": max((e["gap60"]["max_abs_delta"] for e in out), default=0),
            "offenders": [o for e in out for o in e["gap60"]["offenders"]][:10],
        },
        "worst_S_overall": _worst_of(all_rows, "worst_S", _worst_S_key),
        "worst_Def_overall": _worst_of(all_rows, "worst_Def", lambda r: (r["maxDef"], r["key"])),
    })
    return {"byn": out, "totals": totals}


def build_part3(state):
    rows = [r for r in state["runs"].values() if r.get("status") == "ok"
            and r.get("part") in ("p1c", "p1s", "p1reg", "p2c", "p2s", "p2simple")]
    by_tier = {}
    by_kernel = {}
    by_r = {}
    by_n = {}
    for r in rows:
        cls = r["classify"]
        by_tier.setdefault(cls["tier"], []).append(r)
        by_kernel.setdefault("kernel(min_deg>=3)" if cls["kernel"] else "non_kernel", []).append(r)
        by_r.setdefault(str(cls["r"]), []).append(r)
        by_n.setdefault(str(r["n"]), []).append(r)
    # gap59 残余区：kernel 且 2<=r<=n-4
    res_rows = [r for r in rows if r["classify"]["in_gap59_residual"]]
    out = {
        "rows_total": len(rows),
        "judgments_total": sum(r["n_tri"] for r in rows),
        "by_tier": {k: _stat_bucket(v) for k, v in sorted(by_tier.items())},
        "by_kernel": {k: _stat_bucket(v) for k, v in sorted(by_kernel.items())},
        "by_r": {k: _stat_bucket(v) for k, v in sorted(by_r.items(), key=lambda kv: int(kv[0]))},
        "by_n": {k: _stat_bucket(v) for k, v in sorted(by_n.items(), key=lambda kv: int(kv[0]))},
        "gap59_residual_kernel": _stat_bucket(res_rows),
        "overall": _stat_bucket(rows),
    }
    # 紧性定位：核区 vs 非核区、r 较大端的零边距比例与 Def 规模
    out["tightness_reading"] = {
        "kernel_graphs": len([r for r in rows if r["classify"]["kernel"]]),
        "gap59_residual_judgments": out["gap59_residual_kernel"].get("judgments", 0),
        "kernel_maxDef": out["by_kernel"].get("kernel(min_deg>=3)", {}).get("maxDef"),
        "non_kernel_maxDef": out["by_kernel"].get("non_kernel", {}).get("maxDef"),
        "kernel_S_zero_ratio": out["by_kernel"].get("kernel(min_deg>=3)", {}).get("S_zero_ratio"),
        "non_kernel_S_zero_ratio": out["by_kernel"].get("non_kernel", {}).get("S_zero_ratio"),
        "kernel_ratio_max": out["by_kernel"].get("kernel(min_deg>=3)", {}).get("ratio_max"),
        "non_kernel_ratio_max": out["by_kernel"].get("non_kernel", {}).get("ratio_max"),
        "overall_min_margin": out["overall"].get("minMargin"),
        "overall_margin_zero_ratio": out["overall"].get("margin_zero_ratio"),
        "overall_maxDef": out["overall"].get("maxDef"),
        "overall_def_pos_ratio": out["overall"].get("def_pos_ratio"),
    }
    return out


def build_part4(state):
    rows = list(state["part4"].values())
    ok = [r for r in rows if r.get("status") == "ok"]
    cross_hist = {}
    flip_types = {}
    n_si = 0
    n_triples = 0
    flip_total = 0
    rhs4_hits = 0
    mismatch = 0
    triples_with_off_rhs = 0
    rhs4 = {("T1", "T2"), ("T2", "T1"), ("P", "T1"), ("P", "T2")}
    for r in ok:
        mismatch += r.get("S_mask_vs_engine_mismatch", 0)
        for k, v in r["stats"].items():
            n_triples += 1
            n_si += v["n_SI"]
            for d, c in v["cross_hist"].items():
                d = int(d)
                cross_hist[d] = cross_hist.get(d, 0) + c
            in_rhs = 0
            for tt, c in v["flip_types"].items():
                flip_types[tt] = flip_types.get(tt, 0) + c
                flip_total += c
                ta, tb = tt.split(",")
                if (ta, tb) in rhs4:
                    rhs4_hits += c
                    in_rhs += c
            if v["flip_types"] and in_rhs != sum(v["flip_types"].values()):
                triples_with_off_rhs += 1
    n_count2 = cross_hist.get(2, 0)
    cross_deg_min = min(cross_hist) if cross_hist else None
    cross_deg_max = max(cross_hist) if cross_hist else None
    cross_deg_mean = (round(sum(d * c for d, c in cross_hist.items()) / n_si, 4)
                      if n_si else None)
    off4 = flip_total - rhs4_hits
    return {
        "n_candidates": len(rows),
        "n_ok": len(ok),
        "n_status": {s: sum(1 for r in rows if r.get("status") == s)
                     for s in set(r.get("status") for r in rows)},
        "n_triples_analyzed": n_triples,
        "n_SI_colorings": n_si,
        "cross_deg_hist": {str(k): v for k, v in sorted(cross_hist.items())},
        "cross_deg_min": cross_deg_min,
        "cross_deg_max": cross_deg_max,
        "cross_deg_mean": cross_deg_mean,
        "cross_deg_count_2": n_count2,
        "cross_deg_2_ratio": round(n_count2 / max(1, n_si), 4),
        "cross_deg_non2_ratio": round((n_si - n_count2) / max(1, n_si), 4),
        "F1_holds": bool(n_si) and n_count2 == n_si,
        "flip_total": flip_total,
        "flip_type_hist": dict(sorted(flip_types.items())),
        "flip_in_rhs4_count": rhs4_hits,
        "flip_off_rhs4_count": off4,
        "flip_in_rhs4_ratio": round(rhs4_hits / max(1, flip_total), 4),
        "F2_holds": bool(flip_total) and off4 == 0,
        "triples_with_off_rhs4_flip": triples_with_off_rhs,
        "S_mask_vs_engine_mismatch_total": mismatch,
        "graphs": [{"src": r.get("src"), "n": r.get("n"), "m": r.get("m"),
                    "nodes": r.get("nodes"), "node_cap_hit": r.get("node_cap_hit"),
                    "stats": r.get("stats")} for r in ok],
        "note": "跨 A 块 B 边数 q 按每个 (S,I) 染色统计；翻转像 = 把一条跨 A 块 B 边"
                "翻到 A 侧后的 (type_A', type_B')。实测 F1(q 恒为 2) 与 F2(翻转像落在 "
                "{(T1,T2),(T2,T1),(P,T1),(P,T2)}) 均不成立：q 分布见 cross_deg_hist，"
                "翻转像还大量落在 (P,I)/(T1,I)/(T2,I) 及同型 (P,P)/(T1,T1)/(T2,T2) 上；"
                "只有恒等式 c_SI = c_T1T2 + c_T1P + c_T2P 成立（与 r1511c 输出一致）。",
    }


def build_summary(state):
    p1 = build_part1(state)
    p1s = build_part1_specials(state)
    p2 = build_part2(state)
    p3 = build_part3(state)
    p4 = build_part4(state)
    cs_rows = [r for r in state["runs"].values()
               if r.get("status") == "ok"
               and r.get("part") in ("p1c", "p1s", "p1reg", "p2c", "p2s", "p2simple")]
    cs_tot = _stat_bucket(cs_rows)
    gap_tot = p2["totals"]["gap60_total"]
    summary = {
        "generated": time.strftime("%Y-%m-%dT%H:%M:%S%z"),
        "runtime_sec": elapsed(),
        "part1": p1,
        "part1_specials": p1s,
        "part2": p2,
        "part3": p3,
        "part4": p4,
        "verdicts": {
            "cs": {
                "domain": "n=9..14, m=n..2n-2 多重图 + n=12 3/4-正则 + 核区补充(n=14 3-正则, "
                          "n=13 near-cubic, n=14 cubic+edges); 每图 role_triples=3*C(n,3)。",
                "n_graphs": cs_tot.get("graphs", 0),
                "n_judgments": cs_tot.get("judgments", 0),
                "maxS": cs_tot.get("maxS"),
                "n_S_positive": cs_tot.get("n_S_pos"),
                "minMargin": cs_tot.get("minMargin"),
                "verdict": ("no counterexample (max S = 0)" if cs_tot.get("maxS") == 0
                            and cs_tot.get("n_S_pos") == 0 else "COUNTEREXAMPLE FOUND"),
            },
            "gap60": {
                "domain": "n=8..12, m=2n-4 多重图(>=40/图) + 简单图对照, 全角色三元组",
                "n_graphs": gap_tot["n_graphs"],
                "n_judgments": gap_tot["n_rows"],
                "n_mismatch": gap_tot["n_mismatch"],
                "max_abs_delta": gap_tot["max_abs_delta"],
                "verdict": ("zero mismatch (Def == 0 everywhere)" if gap_tot["n_mismatch"] == 0
                            else "MISMATCH FOUND"),
            },
            "def": {
                "maxDef": p3["overall"].get("maxDef"),
                "def_pos_ratio": p3["overall"].get("def_pos_ratio"),
                "n_judgments": p3["overall"].get("judgments"),
                "kernel_maxDef": p3["tightness_reading"]["kernel_maxDef"],
                "non_kernel_maxDef": p3["tightness_reading"]["non_kernel_maxDef"],
                "overall_min_margin": p3["tightness_reading"]["overall_min_margin"],
                "margin_zero_ratio": p3["tightness_reading"]["overall_margin_zero_ratio"],
            },
            "checks": {c["kind"]: bool(c.get("passed")) for c in state["checks"]},
        },
    }
    return summary


# ------------------------------------------------------------------ 主流程
def parse_parts(s):
    out = []
    for tok in s.replace(" ", "").split(","):
        if not tok:
            continue
        out.append(tok)
    return out


def main():
    ap = argparse.ArgumentParser(description="R1512-B (CS)/GAP-60/Def scan")
    ap.add_argument("--reset", action="store_true", help="删除 JSON 断点后重跑")
    ap.add_argument("--parts", default="1,2,4,check",
                    help="子集: 1,2,4,check（逗号分隔；默认全部）")
    ap.add_argument("--summary-only", action="store_true", help="只重算汇总")
    ap.add_argument("--max-seconds", type=float, default=None, help="时间预算（冒烟）")
    ap.add_argument("--force-checks", action="store_true", help="重跑对撞门")
    ap.add_argument("--pretty", action="store_true", default=True,
                    help="最终 JSON 缩进写出（默认 true）")
    args = ap.parse_args()

    if args.reset and os.path.exists(JSON_PATH):
        os.remove(JSON_PATH)
        log(f"[init] reset: removed {JSON_PATH}")
    state = load_state()
    parts = parse_parts(args.parts)
    deadline = None if args.max_seconds is None else time.time() + args.max_seconds
    log(f"[init] state={'new' if not state['runs'] else 'loaded'} "
        f"graphs={len(state['runs'])} parts={parts} json={JSON_PATH}")

    if not args.summary_only:
        # 0) 引擎 selftest（任务要求先确认通过）
        if "engine_selftest" not in state["gates"]:
            log("[gate] run python research/r1510c_engine.py selftest ...")
            state["gates"]["engine_selftest"] = _engine_selftest()
            st = state["gates"]["engine_selftest"]
            log(f"[gate] selftest passed={st.get('passed')} rc={st.get('returncode')}")
            for line in st.get("tail", [])[-8:]:
                log("   | " + line)
            save_state(state)
            if not st.get("passed"):
                log("[gate] SELFTEST FAILED -> abort")
                return 2
        if "1" in parts:
            scan_part1(state, deadline)
            maybe_save(state, force=True)
        if "1s" in parts or "1" in parts:
            scan_specials(state, deadline)
            maybe_save(state, force=True)
        if "2" in parts:
            scan_part2(state, deadline)
            maybe_save(state, force=True)
        if "4" in parts:
            scan_part4(state, deadline)
            maybe_save(state, force=True)
        if "check" in parts:
            if args.force_checks or not state["checks"]:
                run_checks(state, deadline)
            else:
                log("[CHK] existing checks kept (use --force-checks to rerun)")
                state["checks"] = state["checks"]
        state["summary"] = build_summary(state)
        save_state(state, pretty=args.pretty)
        log("[done] summary written")
        _print_summary(state["summary"])
        return 0

    state["summary"] = build_summary(state)
    save_state(state, pretty=args.pretty)
    log("[done] summary-only written")
    _print_summary(state["summary"])
    return 0


def _print_summary(s):
    log("=" * 78)
    for name, v in s["verdicts"].items():
        log(f"[verdict:{name}] {json.dumps(v, ensure_ascii=False)}")
    log(f"[totals] runtime={s['runtime_sec']}s")
    log("=" * 78)


if __name__ == "__main__":
    sys.exit(main())