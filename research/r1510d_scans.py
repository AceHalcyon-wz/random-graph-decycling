# -*- coding: utf-8 -*-
r"""R1510-D-2..D-6: 用独立引擎 r1510d_engine 做五组大规模判决/复核。

子命令与判据（全部判决数、失败数、witness 落盘；诊断不截断）
    i  (R1510-D-2) m=2n-4 恒等式：n=10 (m=16)、n=12 (m=20)，各 300 连通图
       （200 简单 + 100 多重）× (20 个不同终端三元组 + 10 个重合终端三元组)，
       外加 Petersen 加一条非边（全部非边）、Petersen 加倍一条边（全部边）。
       判据：Delta := c_SI-(c_Pt1+c_Pt2+c_T1T2) == 0；S = -(cPS+cPP) <= 0。
    ii (R1510-D-3) (CS) 核残余区（min deg>=3 且 2<=r=m-n+1<=n-4，m<=2n-4）：
       n=10,12,14。核区 m>=3n/2 是 min deg>=3 的必要条件，因此实际可测类为
       n=10:m=15；n=12:m=18,19；n=14:m=21,22,23。全三元组判决 max S, min Delta。
    iii(R1510-D-4) 爬升引理：n=8,9 随机连通简单图 m<=2n-5，全三元组。
       两种口径分别报告：(E1) e 为新增非边；(E2) e 为平行边（e 已存在，再加一条）。
       判据：exists e: S(U+e) >= S(U)（失败数应尽量为 0，为负结论照实报告）。
    iv (R1510-D-5) R1501-A 的 L1/L2 桶恒等式随机独立复核：
       L1（非终端叶 v，关联边 e）: c(U) = 2 c(U-e)；
       L2（非终端 2 价 v，邻居 x!=y）: c(U) = c(U*) + 2 c(U-v)，U* = U-v+xy。
       每类 300 例（150 例沿用 R1501-A 协议 n=5..7 简单图 + 150 例扩展 n<=10 含多重图）。
    v  (R1510-D-6) 复核 r1509b2_m2n4_ext.json / r1509g_core.json / r1509e_climb.json：
       以完全相同生成协议重跑，逐字段比对判决数、Delta 范围、S 最大值、witness
       与前若干例（E2/E3 例子逐项），并抽取前几图与 r1509a 逐键比对 pi。
    all 依次运行以上五组。

落盘（只写 research/r1510d_* 前缀）：
    research/r1510d_i_m2n4.json
    research/r1510d_ii_core.json
    research/r1510d_iii_climb.json
    research/r1510d_iv_bucket.json
    research/r1510d_v_recheck.json
    (ii/iii 的长跑断点文件 research/r1510d_state_{ii,iii}.json，按图粒度续跑)

复查命令（工作目录 D:\\Users\\15272\\Desktop\\AI4MATH）：
    C:\\Users\\15272\\AppData\\Local\\Programs\\Python\\Python313\\python.exe research/r1510d_scans.py i
    ... 依次 ii / iii / iv / v / all
"""
from __future__ import annotations

import itertools
import json
import random
import sys
import time
from collections import Counter
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from r1510d_engine import (  # noqa: E402
    part_pairs, matrix_from_pairs, stats, stats_np, bucket_matrices, all_triples,
    petersen_edges,
)
import r1509a_pp_engine as old  # noqa: E402  仅用于抽样逐键比对


# =====================================================================
# 通用工具
# =====================================================================
def write_json(path: Path, obj):
    tmp = path.with_suffix(path.suffix + ".tmp")
    tmp.write_text(json.dumps(obj, ensure_ascii=False, indent=1), encoding="utf-8")
    tmp.replace(path)


def gen_connected(n, m, rng, multi=False):
    """随机连通图：随机生成树 + m-(n-1) 条额外边（可含平行边/重边）。"""
    pairs = [(i, j) for i in range(n) for j in range(i + 1, n)]
    E = []
    for v in range(1, n):
        u = rng.randrange(v)
        E.append((u, v))
    need = m - (n - 1)
    if multi:
        for _ in range(need):
            E.append(pairs[rng.randrange(len(pairs))])
    else:
        used = set(E)
        rest = [p for p in pairs if p not in used]
        E.extend(rng.sample(rest, need))
    return E


def triple_sets(n, rng, ndistinct=20, ncoinc=10):
    """随机 20 个不同终端三元组 + 10 个允许终端重合的三元组。"""
    tris = rng.sample(list(itertools.combinations(range(n), 3)), ndistinct)
    coinc = []
    for _ in range(ncoinc):
        g = rng.randrange(n)
        kind = rng.randrange(3)
        if kind == 0:
            a = rng.randrange(n)
            b = a                      # a == b
        elif kind == 1:
            a = g                      # g == a
            b = rng.randrange(n)
        else:
            a = g                      # g == a == b
            b = g
        coinc.append((g, a, b))
    return tris, coinc


def new_acc():
    return dict(judgments=0, delta=Counter(), S=Counter(),
                delta_bad=0, S_pos=0, id_viol=0, seq_viol=0,
                witness_delta=None, witness_S=None)


def add_judgment(acc, st, meta):
    acc["judgments"] += 1
    acc["delta"][st["delta"]] += 1
    acc["S"][st["S"]] += 1
    if st["delta"] != 0:
        acc["delta_bad"] += 1
        if acc["witness_delta"] is None:
            acc["witness_delta"] = dict(meta, st=st)
    if st["S"] > 0:
        acc["S_pos"] += 1
        if acc["witness_S"] is None:
            acc["witness_S"] = dict(meta, st=st)
    if st["cSI"] != st["cPt1"] + st["cPt2"] + st["cT1T2"]:
        acc["id_viol"] += 1
    if st["S"] != -(st["cPS"] + st["cPP"]):
        acc["seq_viol"] += 1


def acc_out(acc):
    d = dict(acc)
    d["delta"] = dict(sorted(acc["delta"].items()))
    d["S"] = dict(sorted(acc["S"].items()))
    return d


class Resume:
    """按 item 粒度断点续跑（state JSON 只写 research/r1510d_* 前缀）。"""

    def __init__(self, path: Path, cfg: dict):
        self.path = path
        self.cfg = cfg
        data = None
        if path.exists():
            try:
                data = json.loads(path.read_text(encoding="utf-8"))
            except Exception as e:  # noqa: BLE001
                print(f"[resume] 无法解析 {path.name}: {e}；重新开始", flush=True)
                data = None
        if data is not None and data.get("cfg") == cfg:
            self.data = data
            print(f"[resume] 已恢复 {path.name}，已完成 items={len(data['items'])}", flush=True)
        else:
            self.data = {"cfg": cfg, "items": {}}

    def get(self, key):
        return self.data["items"].get(key)

    def put(self, key, val, flush=False):
        self.data["items"][key] = val
        if flush:
            write_json(self.path, self.data)

    def flush(self):
        write_json(self.path, self.data)

    def clear(self):
        if self.path.exists():
            self.path.unlink()


def _stats_batch(pi, tris):
    return [stats_np(bm) for bm in bucket_matrices(len(next(iter(pi.values() and [pi] and [[]])) and [] or []), pi, tris)] if False else [stats_np(bm) for bm in bucket_matrices_auto(pi, tris)]


def bucket_matrices_auto(pi, tris):
    n = len(next(iter(pi.keys()))[0])
    return bucket_matrices(n, pi, tris)


# =====================================================================
# (i) m = 2n-4 恒等式
# =====================================================================
def task_i(seed=20251017):
    t0 = time.time()
    out = dict(script="R1510-D-2", task="(i) m=2n-4 identity",
               engine="r1510d_engine part_pairs (label-relabel)",
               generated=time.strftime("%Y-%m-%d %H:%M:%S"),
               seed=seed, classes=[], special={}, cross_checks={})
    n_cross_pi = 0
    n_cross_vec = 0
    cross_ok = True

    for n, m in [(10, 16), (12, 20)]:
        assert m == 2 * n - 4
        n_simple, n_multi = 200, 100
        classes = {k: new_acc() for k in
                   ("simple_distinct", "simple_coincident", "multi_distinct", "multi_coincident", "all")}
        graphs = []
        for gi in range(n_simple + n_multi):
            grng = random.Random((seed, n, gi).__hash__() & 0x7FFFFFFF)
            trng = random.Random((seed, n, gi, 7).__hash__() & 0x7FFFFFFF)
            multi = gi >= n_simple
            E = gen_connected(n, m, grng, multi=multi)
            assert len(E) == m
            tris, coinc = triple_sets(n, trng)
            pi = part_pairs(n, E)
            bms = bucket_matrices_auto(pi, tris + coinc)
            tag = "multi" if multi else "simple"
            for j, (bm, tri) in enumerate(zip(bms, tris + coinc)):
                st = stats_np(bm)
                cls = tag + ("_distinct" if j < len(tris) else "_coincident")
                meta = dict(n=n, m=m, graph=gi, tri=list(tri))
                add_judgment(classes[cls], st, meta)
                add_judgment(classes["all"], st, meta)
            graphs.append(dict(gi=gi, multi=multi, edges=[list(e) for e in E]))
            # 抽样交叉校验：pi 与 r1509a 逐键相等
            if gi < 2:
                pi_old = old.part_pairs(n, E)
                n_cross_pi += 1
                if pi_old != pi:
                    cross_ok = False
                    print(f"[i] CROSS-MISMATCH n={n} graph={gi}", flush=True)
            if gi == 0:
                bm0 = bms[0]
                C0 = matrix_from_pairs(n, pi, *tris[0])
                n_cross_vec += 1
                if [list(map(int, r)) for r in bm0] != C0:
                    cross_ok = False
                    print(f"[i] VEC-MISMATCH n={n}", flush=True)
            if gi % 50 == 0:
                print(f"[i] n={n} m={m} graph {gi}/{n_simple + n_multi} "
                      f"judgments={classes['all']['judgments']}", flush=True)
        row = dict(n=n, m=m, m_eq_2n_minus_4=(m == 2 * n - 4),
                   simple_graphs=n_simple, multi_graphs=n_multi,
                   distinct_triples_per_graph=20, coincident_triples_per_graph=10,
                   classes={k: acc_out(v) for k, v in classes.items()},
                   delta_min=min(classes["all"]["delta"]),
                   delta_max=max(classes["all"]["delta"]),
                   S_min=min(classes["all"]["S"]),
                   S_max=max(classes["all"]["S"]),
                   delta_bad=classes["all"]["delta_bad"],
                   S_pos=classes["all"]["S_pos"],
                   id_viol=classes["all"]["id_viol"],
                   seq_viol=classes["all"]["seq_viol"],
                   witness_delta=classes["all"]["witness_delta"],
                   witness_S=classes["all"]["witness_S"],
                   sample_graphs=graphs[:3])
        out["classes"].append(row)
        print(f"[i] DONE n={n}: judgments={classes['all']['judgments']} "
              f"delta_bad={row['delta_bad']} S_pos={row['S_pos']} "
              f"delta_range=[{row['delta_min']},{row['delta_max']}] S_max={row['S_max']}",
              flush=True)

    # 结构化附加：Petersen n=10 m=15 -> m=16
    P = petersen_edges()
    pairs = [(i, j) for i in range(10) for j in range(i + 1, 10)]
    Pset = set(P)
    nonedges = [e for e in pairs if e not in Pset]
    sp = {"petersen_base": dict(n=10, m=len(P), triples=len(all_triples(10)))}
    acc = new_acc()
    for e in nonedges:
        E = P + [e]
        pi = part_pairs(10, E)
        for tri, st in zip(all_triples(10), [stats_np(bm) for bm in bucket_matrices(10, pi, all_triples(10))]):
            add_judgment(acc, st, dict(kind="petersen+nonedge", e=list(e), tri=list(tri)))
    sp["petersen_plus_nonedge"] = dict(n=10, m=16, added_edges=len(nonedges),
                                       variants=len(nonedges), **acc_out(acc))
    acc = new_acc()
    variants = []
    for e in P:
        E = P + [e]
        variants.append([list(e)])
        pi = part_pairs(10, E)
        for tri, st in zip(all_triples(10), [stats_np(bm) for bm in bucket_matrices(10, pi, all_triples(10))]):
            add_judgment(acc, st, dict(kind="petersen+doubled", e=list(e), tri=list(tri)))
    sp["petersen_double_edge"] = dict(n=10, m=16, doubled_edges=len(P),
                                      variants=len(P), **acc_out(acc))
    # 额外：n=10 立方图加一条边（=2n-4），全部 20 个 seed 的随机立方图 + 全部非边
    import networkx as nx
    acc = new_acc()
    cub = []
    for s in range(20):
        G = nx.random_regular_graph(3, 10, seed=s)
        E = [tuple(sorted(e)) for e in G.edges()]
        if len(E) != 15 or not nx.is_connected(G):
            continue
        Es = set(E)
        for e in pairs:
            if e in Es:
                continue
            EE = E + [e]
            pi = part_pairs(10, EE)
            tris = all_triples(10)
            for tri, st in zip(tris, [stats_np(bm) for bm in bucket_matrices(10, pi, tris)]):
                add_judgment(acc, st, dict(kind="cubic10+edge", seed=s, e=list(e), tri=list(tri)))
        cub.append(dict(seed=s, edges=[list(x) for x in E]))
    sp["cubic10_plus_one_edge"] = dict(n=10, m=16, cubic_graphs=len(cub),
                                       variants=len(cub) * len(nonedges), **acc_out(acc))
    out["special"] = sp
    out["cross_checks"] = dict(pi_vs_r1509a_checked=n_cross_pi, vec_vs_matrix_checked=n_cross_vec,
                               all_match=cross_ok)
    out["secs"] = round(time.time() - t0, 1)
    write_json(HERE / "r1510d_i_m2n4.json", out)
    print(f"[i] wrote r1510d_i_m2n4.json secs={out['secs']}", flush=True)
    return out


# =====================================================================
# (ii) (CS) 核残余区
# =====================================================================
def _gen_core(n, m, rng):
    """min deg>=3 连通图：3-正则基底 + (m-3n/2) 条随机非边。"""
    import networkx as nx
    while True:
        G = nx.random_regular_graph(3, n, seed=rng.randrange(1 << 30))
        if not nx.is_connected(G):
            continue
        E = [tuple(sorted(e)) for e in G.edges()]
        if len(E) != 3 * n // 2:
            continue
        if m > len(E):
            Es = set(E)
            pairs = [(i, j) for i in range(n) for j in range(i + 1, n)]
            non = [p for p in pairs if p not in Es]
            if m - len(E) > len(non):
                continue
            E += rng.sample(non, m - len(E))
        deg = Counter()
        for u, v in E:
            deg[u] += 1
            deg[v] += 1
        if min(deg[v] for v in range(n)) < 3 or len(E) != m:
            continue
        return E


def task_ii(seed=20251017, quick=False):
    t0 = time.time()
    classes = [(10, 15, 60), (12, 18, 40), (12, 19, 40),
               (14, 21, 12), (14, 22, 12), (14, 23, 12)]
    if quick:
        classes = [(10, 15, 10), (12, 18, 8), (14, 21, 3)]
    cfg = dict(seed=seed, classes=classes, engine="r1510d_engine")
    rs = Resume(HERE / "r1510d_state_ii.json", cfg)
    out = dict(script="R1510-D-3", task="(ii) (CS) core residual region",
               engine="r1510d_engine part_pairs (label-relabel) + bucket_matrices",
               generated=time.strftime("%Y-%m-%d %H:%M:%S"), seed=seed,
               region="min deg>=3, 2<=r=m-n+1<=n-4, m<=2n-4",
               note="min deg>=3 需要 m>=3n/2，故核区实际可测 m 类为 n=10:m=15; "
                    "n=12:m=18,19; n=14:m=21,22,23",
               classes=[], cross_checks={})
    cross_ok = True
    for (n, m, ngr) in classes:
        r = m - n + 1
        acc_all = new_acc()
        graphs_done = 0
        mins = 10 ** 9
        maxs = -10 ** 9
        mindelta = 10 ** 9
        mindeg = 10 ** 9
        rows = []
        for gi in range(ngr):
            key = f"{n}-{m}-{gi}"
            got = rs.get(key)
            if got is None:
                grng = random.Random((seed, n, m, gi).__hash__() & 0x7FFFFFFF)
                E = _gen_core(n, m, grng)
                deg = Counter()
                for u, v in E:
                    deg[u] += 1
                    deg[v] += 1
                pi = part_pairs(n, E)
                tris = all_triples(n)
                sts = [stats_np(bm) for bm in bucket_matrices(n, pi, tris)]
                got = dict(gi=gi, edges=[list(e) for e in E], min_deg=min(deg.values()),
                           stats=sts)
                rs.put(key, got, flush=True)
                if gi < 2:
                    pi_old = old.part_pairs(n, E)
                    if pi_old != pi:
                        cross_ok = False
                        print(f"[ii] CROSS-MISMATCH n={n} m={m} gi={gi}", flush=True)
            graphs_done += 1
            mins = min(mins, got["min_deg"])
            for j, st in enumerate(got["stats"]):
                add_judgment(acc_all, st, dict(n=n, m=m, r=r, graph=gi, tri=list(all_triples(n)[j])))
                maxs = max(maxs, st["S"])
                mindelta = min(mindelta, st["delta"])
            print(f"[ii] n={n} m={m} graph {gi + 1}/{ngr} min_deg={got['min_deg']} "
                  f"judgments={acc_all['judgments']}", flush=True)
        row = dict(n=n, m=m, r=r, r_in_region=(2 <= r <= n - 4), m_le_2n4=(m <= 2 * n - 4),
                   graphs=graphs_done, triples_per_graph=len(all_triples(n)),
                   judgments=acc_all["judgments"], min_degree=min_deg,
                   maxS=maxs, minDelta=mindelta,
                   S_pos=acc_all["S_pos"], delta_neg=acc_all["delta_bad"],
                   S_dist=dict(sorted(acc_all["S"].items())),
                   delta_dist=dict(sorted(acc_all["delta"].items())),
                   witness_S=acc_all["witness_S"], witness_delta=acc_all["witness_delta"])
        out["classes"].append(row)
        rs.flush()
        print(f"[ii] DONE n={n} m={m}: graphs={graphs_done} judgments={row['judgments']} "
              f"maxS={maxs} minDelta={mindelta} S_pos={row['S_pos']} delta_neg={row['delta_neg']}",
              flush=True)
    out["cross_checks"] = dict(pi_vs_r1509a_first2_per_class=True, all_match=cross_ok)
    out["secs"] = round(time.time() - t0, 1)
    write_json(HERE / "r1510d_ii_core.json", out)
    print(f"[ii] wrote r1510d_ii_core.json secs={out['secs']}", flush=True)
    return out


# =====================================================================
# (iii) 爬升引理
# =====================================================================
def _climb_one(n, m, gi, seed):
    grng = random.Random((seed, 3, n, m, gi).__hash__() & 0x7FFFFFFF)
    E = gen_connected(n, m, grng, multi=False)
    assert len(E) == m
    Es = set(E)
    pairs = [(i, j) for i in range(n) for j in range(i + 1, n)]
    nonedges = [p for p in pairs if p not in Es]
    tris = all_triples(n)
    pi0 = part_pairs(n, E)
    s0 = [st["S"] for st in (stats_np(bm) for bm in bucket_matrices(n, pi0, tris))]
    best_non = [-10 ** 9] * len(tris)
    best_par = [-10 ** 9] * len(tris)
    for e in nonedges:
        pi = part_pairs(n, E + [e])
        s = [st["S"] for st in (stats_np(bm) for bm in bucket_matrices(n, pi, tris))]
        for j in range(len(tris)):
            if s[j] > best_non[j]:
                best_non[j] = s[j]
    for e in E:
        pi = part_pairs(n, E + [e])
        s = [st["S"] for st in (stats_np(bm) for bm in bucket_matrices(n, pi, tris))]
        for j in range(len(tris)):
            if s[j] > best_par[j]:
                best_par[j] = s[j]
    fails1 = [j for j in range(len(tris)) if best_non[j] < s0[j]]
    fails2 = [j for j in range(len(tris)) if best_par[j] < s0[j]]
    fails_u = [j for j in range(len(tris)) if max(best_non[j], best_par[j]) < s0[j]]
    return dict(gi=gi, n=n, m=m, edges=[list(e) for e in E],
                n_nonedges=len(nonedges), n_parallel_candidates=len(E),
                cases=len(tris),
                fail_E1=len(fails1), fail_E2=len(fails2), fail_union=len(fails_u),
                ex_E1=[dict(tri=list(tris[j]), S0=s0[j], best=best_non[j]) for j in fails1[:5]],
                ex_E2=[dict(tri=list(tris[j]), S0=s0[j], best=best_par[j]) for j in fails2[:5]],
                gap_E1=dict(Counter(best_non[j] - s0[j] for j in range(len(tris)))),
                gap_E2=dict(Counter(best_par[j] - s0[j] for j in range(len(tris)))),
                s0=dict(Counter(s0)))


def task_iii(seed=20251017, quick=False):
    t0 = time.time()
    classes = [(8, 9, 40), (8, 10, 40), (8, 11, 40),
               (9, 11, 40), (9, 12, 40), (9, 13, 40)]
    if quick:
        classes = [(8, 11, 5), (9, 13, 5)]
    cfg = dict(seed=seed, classes=classes, engine="r1510d_engine")
    rs = Resume(HERE / "r1510d_state_iii.json", cfg)
    out = dict(script="R1510-D-4", task="(iii) climb lemma two clauses",
               engine="r1510d_engine", generated=time.strftime("%Y-%m-%d %H:%M:%S"),
               seed=seed,
               clauses=dict(E1="e 为新增非边（u,v 不在 E 中）",
                            E2="e 为平行边（e 已在 E 中，再加一条副本）"),
               classes=[], totals={})
    tot = dict(cases=0, fail_E1=0, fail_E2=0, fail_union=0,
               ex_E1=[], ex_E2=[])
    for (n, m, ngr) in classes:
        agg = dict(graphs=0, cases=0, fail_E1=0, fail_E2=0, fail_union=0,
                   gap_E1=Counter(), gap_E2=Counter(), s0=Counter(),
                   ex_E1=[], ex_E2=[])
        for gi in range(ngr):
            key = f"{n}-{m}-{gi}"
            got = rs.get(key)
            if got is None:
                got = _climb_one(n, m, gi, seed)
                rs.put(key, got, flush=True)
            agg["graphs"] += 1
            agg["cases"] += got["cases"]
            agg["fail_E1"] += got["fail_E1"]
            agg["fail_E2"] += got["fail_E2"]
            agg["fail_union"] += got["fail_union"]
            for k in ("gap_E1", "gap_E2", "s0"):
                for kk, vv in got[k].items():
                    agg[k][int(kk)] += vv
            for lst, dst in (("ex_E1", "ex_E1"), ("ex_E2", "ex_E2")):
                if len(agg[dst]) < 5:
                    for e in got[lst]:
                        if len(agg[dst]) < 5:
                            agg[dst].append(dict(n=n, m=m, **e))
            print(f"[iii] n={n} m={m} graph {gi + 1}/{ngr} cases={agg['cases']} "
                  f"fail_E1={agg['fail_E1']} fail_E2={agg['fail_E2']}", flush=True)
        row = dict(n=n, m=m, m_le_2n5=(m <= 2 * n - 5), graphs=agg["graphs"],
                   cases=agg["cases"], fail_E1=agg["fail_E1"], fail_E2=agg["fail_E2"],
                   fail_union=agg["fail_union"],
                   gap_E1=dict(sorted(agg["gap_E1"].items())),
                   gap_E2=dict(sorted(agg["gap_E2"].items())),
                   S0_dist=dict(sorted(agg["s0"].items())),
                   ex_E1=agg["ex_E1"], ex_E2=agg["ex_E2"])
        out["classes"].append(row)
        for k in ("cases", "fail_E1", "fail_E2", "fail_union"):
            tot[k] += row[k]
        for e in row["ex_E1"]:
            if len(tot["ex_E1"]) < 5:
                tot["ex_E1"].append(e)
        for e in row["ex_E2"]:
            if len(tot["ex_E2"]) < 5:
                tot["ex_E2"].append(e)
        rs.flush()
        print(f"[iii] DONE n={n} m={m}: cases={row['cases']} fail_E1={row['fail_E1']} "
              f"fail_E2={row['fail_E2']} fail_union={row['fail_union']}", flush=True)
    out["totals"] = tot
    out["secs"] = round(time.time() - t0, 1)
    write_json(HERE / "r1510d_iii_climb.json", out)
    print(f"[iii] wrote r1510d_iii_climb.json secs={out['secs']}", flush=True)
    return out


# =====================================================================
# (iv) R1501-A L1/L2 桶恒等式
# =====================================================================
def _flat_bucket(n, E, tri):
    C = matrix_from_pairs(n, part_pairs(n, E), *tri)
    return tuple(C[i][j] for i in range(5) for j in range(5))


def _rand_graph(rng, n, m, multi):
    pairs = [(i, j) for i in range(n) for j in range(i + 1, n)]
    if multi:
        return [pairs[rng.randrange(len(pairs))] for _ in range(m)]
    return rng.sample(pairs, m)


def _plain_triple(rng, n):
    return tuple(rng.sample(range(n), 3))


def task_iv(seed=1501):
    t0 = time.time()
    rng = random.Random(seed)
    out = dict(script="R1510-D-5", task="(iv) R1501-A L1/L2 bucket identities",
               engine="r1510d_engine", generated=time.strftime("%Y-%m-%d %H:%M:%S"),
               seed=seed,
               protocols=dict(
                   R1501A="n in 5..7, 简单图, m in [n, min(C(n,2),2n-3)], 3 个不同终端",
                   extended="n in 5..10, 30% 多重图, m in [n-1, min(C(n,2),2n-4)], 终端可重合"),
               checks={})

    def run_subset(protocol, nex, nmin, nmax, mmax_extra, multi_p, coincident):
        ok1 = bad1 = ok2 = bad2 = 0
        attempts = 0
        ex1, ex2 = [], []
        n_graphs = 0
        while (ok1 + bad1 < nex or ok2 + bad2 < nex) and attempts < nex * 60:
            attempts += 1
            n = rng.randint(nmin, nmax)
            pairs = list(itertools.combinations(range(n), 2))
            m = rng.randint(n - 1, min(len(pairs), 2 * n - 4))
            multi = rng.random() < multi_p
            E = _rand_graph(rng, n, m, multi)
            deg = Counter()
            for u, v in E:
                deg[u] += 1
                deg[v] += 1
            if coincident:
                kind = rng.randrange(4)
                if kind == 0:
                    tri = _plain_triple(rng, n)
                else:
                    g = rng.randrange(n)
                    a = rng.randrange(n)
                    b = g if kind == 1 else (a if kind == 2 else rng.randrange(n))
                    tri = (g, a, b)
            else:
                tri = _plain_triple(rng, n)
            terms = set(tri)
            n_graphs += 1
            MB = _flat_bucket(n, E, tri)
            # L1
            if ok1 + bad1 < nex:
                leaf = next((v for v in range(n) if deg[v] == 1 and v not in terms), None)
                if leaf is not None:
                    e = next(e for e in E if leaf in e)
                    E1 = [x for x in E if x != e]
                    MB1 = _flat_bucket(n, E1, tri)
                    pred = tuple(2 * c for c in MB1)
                    if pred == MB:
                        ok1 += 1
                    else:
                        bad1 += 1
                        if len(ex1) < 3:
                            ex1.append(dict(n=n, E=[list(e) for e in E], tri=list(tri),
                                            leaf=leaf, diff={str(i): [MB[i], pred[i]]
                                                             for i in range(25) if MB[i] != pred[i]}))
            # L2
            if ok2 + bad2 < nex:
                v2 = next((v for v in range(n) if deg[v] == 2 and v not in terms), None)
                if v2 is not None:
                    nb = sorted((y if x == v2 else x) for (x, y) in E if v2 in (x, y))
                    if len(nb) == 2 and nb[0] != nb[1]:
                        E_s = [(x, y) for (x, y) in E if v2 not in (x, y)] + [(nb[0], nb[1])]
                        E_d = [(x, y) for (x, y) in E if v2 not in (x, y)]
                        MBs = _flat_bucket(n, E_s, tri)
                        MBd = _flat_bucket(n, E_d, tri)
                        pred = tuple(MBs[i] + 2 * MBd[i] for i in range(25))
                        if pred == MB:
                            ok2 += 1
                        else:
                            bad2 += 1
                            if len(ex2) < 3:
                                ex2.append(dict(n=n, E=[list(e) for e in E], tri=list(tri),
                                                v=v2, nb=nb,
                                                diff={str(i): [MB[i], pred[i]]
                                                      for i in range(25) if MB[i] != pred[i]}))
        return dict(protocol=protocol, graphs_tried=n_graphs,
                    L1=dict(ok=ok1, bad=bad1, examples=ex1),
                    L2=dict(ok=ok2, bad=bad2, examples=ex2))

    out["checks"]["subset_R1501A"] = run_subset("R1501A", 150, 5, 7, 0, 0.0, False)
    out["checks"]["subset_extended"] = run_subset("extended", 150, 5, 10, 0, 0.3, True)
    for k, v in out["checks"].items():
        print(f"[iv] {k}: L1 ok={v['L1']['ok']} bad={v['L1']['bad']}; "
              f"L2 ok={v['L2']['ok']} bad={v['L2']['bad']}", flush=True)
    out["secs"] = round(time.time() - t0, 1)
    write_json(HERE / "r1510d_iv_bucket.json", out)
    print(f"[iv] wrote r1510d_iv_bucket.json secs={out['secs']}", flush=True)
    return out


# =====================================================================
# (v) 复核既有 JSON
# =====================================================================
def _reproduce_b2(n, m, graphs=60, ntri=20, seed=424242):
    """逐行复刻 r1509b2_m2n4_ext.run 的生成协议（不得改动 RNG 调用顺序）。"""
    rng = random.Random(seed)
    pairs = list(itertools.combinations(range(n), 2))
    dmax, dmin, smax, cnt = -10 ** 9, 10 ** 9, -10 ** 9, 0
    wit = None
    for t in range(graphs):
        if rng.random() < 0.4:
            E = [pairs[rng.randrange(len(pairs))] for _ in range(m)]
        else:
            E = rng.sample(pairs, m)
        pi = part_pairs(n, E)
        for tri in rng.sample(list(itertools.combinations(range(n), 3)), ntri):
            st = stats(matrix_from_pairs(n, pi, *tri))
            cnt += 1
            if st["delta"] > dmax:
                dmax, wit = st["delta"], dict(graph=t, tri=list(tri), st=st)
            dmin = min(dmin, st["delta"])
            smax = max(smax, st["S"])
    return dict(n=n, m=m, graphs=graphs, judgments=cnt, delta_min=dmin, delta_max=dmax,
                S_max=smax, witness=wit if dmax else None)


def _reproduce_g(n, seeds=20):
    import networkx as nx
    t0 = time.time()
    worst_S = 0
    worst_D = 10 ** 9
    info = None
    cnt = 0
    per_graph = []
    for seed in range(seeds):
        G = nx.random_regular_graph(3, n, seed=seed)
        E = [tuple(sorted(e)) for e in G.edges()]
        assert len(E) == 3 * n // 2
        pi = part_pairs(n, E)
        tris = itertools.combinations(range(n), 3)
        sts = [stats_np(bm) for bm in bucket_matrices(n, pi, list(tris))]
        for (tri, st) in zip(itertools.combinations(range(n), 3), sts):
            cnt += 1
            if st["S"] > worst_S:
                worst_S = st["S"]
                info = dict(seed=seed, tri=list(tri), st=st)
            worst_D = min(worst_D, st["delta"])
        per_graph.append(dict(seed=seed, PI_legit=sum(pi.values()), PI_distinct=len(pi)))
        print(f"[v-g] n={n} seed={seed} legit={sum(pi.values())} ", flush=True)
    return dict(graphs=seeds, triples=cnt, maxS=worst_S, minDelta=worst_D,
                witness=info, secs=round(time.time() - t0, 1), per_graph=per_graph)


def _reproduce_climb():
    import networkx as nx
    t0 = time.time()
    nE1 = nE2 = nE3 = tot = 0
    ex1, ex2, ex3 = [], [], []
    ngraphs = 0
    piset_vs_old = 0
    piset_ok = True
    for G in nx.graph_atlas_g():
        n = G.number_of_nodes()
        if n < 4 or n > 7 or not nx.is_connected(G):
            continue
        H = nx.convert_node_labels_to_integers(G)
        E = [tuple(sorted(e)) for e in H.edges()]
        m = len(E)
        if m > 2 * n - 5:
            continue
        allE = list(itertools.combinations(range(n), 2))
        S0 = set(E)
        miss = [e for e in allE if e not in S0]
        if not miss:
            continue
        ngraphs += 1
        tris = list(itertools.combinations(range(n), 3))
        pi0 = part_pairs(n, E)
        if ngraphs <= 3:
            piset_vs_old += 1
            if old.part_pairs(n, E) != pi0:
                piset_ok = False
                print(f"[v-climb] PI-MISMATCH n={n} E={E}", flush=True)
        s0 = [st["S"] for st in (stats_np(bm) for bm in bucket_matrices(n, pi0, tris))]
        vals = []
        for e in miss:
            pi = part_pairs(n, E + [e])
            s = [st["S"] for st in (stats_np(bm) for bm in bucket_matrices(n, pi, tris))]
            vals.append((s, e))
        for j, tri in enumerate(tris):
            best = max(s[j] for (s, _) in vals)
            tot += 1
            if best < s0[j]:
                nE1 += 1
                if len(ex1) < 5:
                    ex1.append(dict(n=n, m=m, edges=[list(x) for x in E], tri=list(tri),
                                    S0=s0[j], best=best))
            nt = [s[j] for (s, e) in vals if e[0] not in tri and e[1] not in tri]
            if nt and max(nt) < s0[j]:
                nE2 += 1
                if len(ex2) < 5:
                    ex2.append(dict(n=n, m=m, edges=[list(x) for x in E], tri=list(tri),
                                    S0=s0[j], best=max(nt)))
            avg = sum(s[j] - s0[j] for (s, _) in vals) / len(vals)
            if avg < 0:
                nE3 += 1
                if len(ex3) < 5:
                    ex3.append(dict(n=n, m=m, edges=[list(x) for x in E], tri=list(tri),
                                    S0=s0[j], avg=round(avg, 4)))
        print(f"[v-climb] graph {ngraphs} n={n} m={m} cases={tot}", flush=True)
    return dict(cases=tot, viol_E1=nE1, viol_E2=nE2, viol_E3=nE3,
                ex_E1=ex1, ex_E2=ex2, ex_E3=ex3, graphs=ngraphs,
                secs=round(time.time() - t0, 1),
                pi_vs_old_first3=dict(checked=piset_vs_old, all_match=piset_ok))


def task_v(seed=None):
    t0 = time.time()
    out = dict(script="R1510-D-6", task="(v) reproduce existing JSON judgments",
               engine="r1510d_engine",
               generated=time.strftime("%Y-%m-%d %H:%M:%S"), results={})
    # --- r1509b2_m2n4_ext.json
    ref_b2 = json.loads((HERE / "r1509b2_m2n4_ext.json").read_text(encoding="utf-8"))
    mine_b2 = [_reproduce_b2(8, 12), _reproduce_b2(9, 14)]
    cmp_b2 = []
    for ref, mine in zip(ref_b2, mine_b2):
        fields = ("n", "m", "graphs", "judgments", "delta_min", "delta_max", "S_max")
        match = {f: (ref.get(f) == mine.get(f)) for f in fields}
        match["witness"] = (ref.get("witness") is None) == (mine.get("witness") is None)
        cmp_b2.append(dict(ref=ref, mine=mine, field_match=match,
                           all_match=all(match.values())))
        print(f"[v-b2] n={ref['n']} ref_judgments={ref['judgments']} "
              f"mine_judgments={mine['judgments']} all_match={cmp_b2[-1]['all_match']}",
              flush=True)
    # --- r1509g_core.json
    ref_g = json.loads((HERE / "r1509g_core.json").read_text(encoding="utf-8"))
    mine_g = {}
    for n in (10, 12):
        mine_g[str(n)] = _reproduce_g(n, seeds=ref_g[str(n)]["graphs"])
        ref = ref_g[str(n)]
        mine = mine_g[str(n)]
        fields = ("graphs", "triples", "maxS", "minDelta")
        match = {f: (ref.get(f) == mine.get(f)) for f in fields}
        match["witness"] = (ref.get("witness") is None) == (mine.get("witness") is None)
        if ref.get("witness") and mine.get("witness"):
            match["witness_exact"] = (ref["witness"] == mine["witness"])
        mine["field_match"] = match
        mine["all_match"] = all(match.values())
        print(f"[v-g] n={n}: judgments {ref['triples']}->{mine['triples']} "
              f"maxS {ref['maxS']}->{mine['maxS']} minDelta {ref['minDelta']}->{mine['minDelta']} "
              f"all_match={mine['all_match']}", flush=True)
    # --- r1509e_climb.json
    ref_c = json.loads((HERE / "r1509e_climb.json").read_text(encoding="utf-8"))
    mine_c = _reproduce_climb()
    fields = ("cases", "viol_E1", "viol_E2", "viol_E3")
    match = {f: (ref_c.get(f) == mine_c.get(f)) for f in fields}
    match["ex_E1"] = ref_c.get("ex_E1") == mine_c.get("ex_E1")
    match["ex_E2"] = ref_c.get("ex_E2") == mine_c.get("ex_E2")
    match["ex_E3"] = ref_c.get("ex_E3") == mine_c.get("ex_E3")
    mine_c["field_match"] = match
    mine_c["all_match"] = all(match.values())
    print(f"[v-climb] cases {ref_c['cases']}->{mine_c['cases']} "
          f"E1 {ref_c['viol_E1']}->{mine_c['viol_E1']} "
          f"E2 {ref_c['viol_E2']}->{mine_c['viol_E2']} "
          f"E3 {ref_c['viol_E3']}->{mine_c['viol_E3']} all_match={mine_c['all_match']}",
          flush=True)
    out["results"] = dict(r1509b2_m2n4_ext=cmp_b2, r1509g_core=mine_g,
                          r1509e_climb=mine_c)
    out["secs"] = round(time.time() - t0, 1)
    write_json(HERE / "r1510d_v_recheck.json", out)
    print(f"[v] wrote r1510d_v_recheck.json secs={out['secs']}", flush=True)
    return out


# =====================================================================
# CLI
# =====================================================================
def main(argv):
    cmd = argv[1] if len(argv) > 1 else "all"
    t0 = time.time()
    if cmd == "i":
        task_i()
    elif cmd == "ii":
        task_ii(quick=("--quick" in argv))
    elif cmd == "iii":
        task_iii(quick=("--quick" in argv))
    elif cmd == "iv":
        task_iv()
    elif cmd == "v":
        task_v()
    elif cmd == "all":
        task_i()
        task_ii()
        task_iii()
        task_iv()
        task_v()
    else:
        print("usage: python research/r1510d_scans.py [i|ii|iii|iv|v|all] [--quick]")
        return 2
    print(f"[main] {cmd} total {time.time() - t0:.1f}s", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv))
