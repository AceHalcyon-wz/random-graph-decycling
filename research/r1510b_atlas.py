# -*- coding: utf-8 -*-
"""R1510-B-2: 终端对新增边的 Delta 零化引理 (Lemma A) 与全域判决.

目的
  (A) 恒等式（纸面证明见 research/r1510b_notes.md §1；此处做独立计算判决）：
      设 U 为连通（多重）图，tri=(g,a,b)，S=S(U;tri)，c_XY 为 (A型=X,B型=Y) 的合法染色数。
      (A1) 若 g != a（顶点不同）：令 U^ga = U + {ga}（ga 已是边则加平行边），则
             Delta_{(g,a)} := S(U^ga) - S(U) = -S(U)，  从而 S(U^ga) = 0。
      (A2) 若 g != b：Delta_{(g,b)} = -S(U)。
      (A3) 若 a != b：Delta_{(a,b)} = -S(U) - c_SS - 2*c_SP，从而 S(U+ab) = -(c_SS+2c_SP) <= 0。
    推论（由 A1/A2 直接得到）：
      (C1) g 与 a 相邻 或 g 与 b 相邻  =>  S(U)=0；
      (C2) a 与 b 相邻 => S(U) <= 0；
      (C3) 顶点重合：g==a 或 g==b => S=0；a==b => S = -c_T1T2 - c_P,!=I <= 0；
      (C4) 零化选边定理：若 U 非完全，则存在非边 e 使 S(U+e)=0。选法：
           e=(g,a)（若非边且 g!=a）；否则 e=(g,b)（若非边且 g!=b）；否则任取非边。
      (C5) 爬升引理在 S(U)<=0 时平凡成立（上述 e 给 S(U+e)=0 >= S(U)）。

  (B) 全域判决（atlas n<=7 + 多重图 n<=6 + 随机 n=8,9 + n=10 全部立方图 + n=11,12 核）：
      逐 (U,tri) 检查 (A1)-(A3)、C1-C3、S(U)<=0、"构造性爬升/零化"选取的 e 的 Delta。

判据
  (i) 恒等式失配数 = 0；(ii) 推论违例 = 0；(iii) max S = 0（S<=0 零正例）；
  (iv) 构造性选边 e 的 Delta == -S(U) 失配 = 0；
  (v) 与标量引擎 r1510b_engine.delta_direct / S_of 的直接对撞失配 = 0（含平行边新增）。

复跑命令
  C:/Users/15272/AppData/Local/Programs/Python/Python313/python.exe research/r1510b_atlas.py
  输出 research/r1510b_atlas.json（UTF-8 无 BOM）；stdout 仅 ASCII 摘要。
"""
from __future__ import annotations

import itertools
import json
import random
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import networkx as nx  # noqa: E402

from r1510b_engine import (  # noqa: E402
    legal_masks,
    labels_from_mask,
    S_of,
    delta_direct,
    connected,
)

S, T1, T2, P, I = 0, 1, 2, 3, 4
TYPECH = ("S", "T1", "T2", "P", "I")


# ------------------------------------------------------------------ vector core
def build_parts(n, edges):
    """返回 (pa, pb, eset, ne_list)：pa/pb 为 (M,n) 标签矩阵；eset 为边计数字典。"""
    masks = legal_masks(n, edges)
    M = len(masks)
    pa = np.empty((M, n), dtype=np.int16)
    pb = np.empty((M, n), dtype=np.int16)
    for i, mk in enumerate(masks):
        a_, b_ = labels_from_mask(n, edges, mk)
        pa[i] = a_
        pb[i] = b_
    eset = {}
    for u, v in edges:
        k = (u, v) if u < v else (v, u)
        eset[k] = eset.get(k, 0) + 1
    ne_list = [(u, v) for u in range(n) for v in range(u + 1, n) if (u, v) not in eset]
    return pa, pb, eset, ne_list


def _type_from_bools(x, y, z):
    out = np.zeros(len(x), dtype=np.int8)
    out[z] = P
    out[y] = T2
    out[x] = T1
    out[x & y] = I
    return out


def types_of(part, g, a, b):
    x = part[:, g] == part[:, a]
    y = part[:, g] == part[:, b]
    z = part[:, a] == part[:, b]
    return _type_from_bools(x, y, z)


def merge_types(part, u, v, g, a, b):
    pu = part[:, u]
    pv = part[:, v]

    def same(x, y):
        px = part[:, x]
        py = part[:, y]
        return (px == py) | (((px == pu) | (px == pv)) & ((py == pu) | (py == pv)))

    return _type_from_bools(same(g, a), same(g, b), same(a, b))


def eta_of(tA, tB):
    v = np.zeros(len(tA), dtype=np.int64)
    v[(tA == S) & (tB == I)] += 1
    v[(tA == T1) & (tB == T2)] -= 1
    v[(tA == P) & (tB != I)] -= 1
    return v


def counts_of(tA, tB):
    idx = tA.astype(np.int64) * 5 + tB.astype(np.int64)
    return np.bincount(idx, minlength=25).reshape(5, 5)


def delta_from_parts(pa, pb, tA, tB, e, g, a, b):
    """Delta_e = sum_x[-eta + alpha*eta(A-merge) + beta*eta(B-merge)]."""
    u, v = e
    al = pa[:, u] != pa[:, v]
    be = pb[:, u] != pb[:, v]
    d = -eta_of(tA, tB)
    if al.any():
        d = d + np.where(al, eta_of(merge_types(pa, u, v, g, a, b), tB), 0)
    if be.any():
        d = d + np.where(be, eta_of(tA, merge_types(pb, u, v, g, a, b)), 0)
    return int(d.sum())


# ------------------------------------------------------------------ counters
class Ctr:
    def __init__(self):
        self.d = {}

    def inc(self, k, v=1):
        self.d[k] = self.d.get(k, 0) + v

    def as_dict(self):
        return dict(self.d)


C = Ctr()
SAMPLES = {"negS": [], "ident_mismatch": [], "claim_mismatch": [], "posS": []}


def note(key, item, cap=8):
    if len(SAMPLES[key]) < cap:
        SAMPLES[key].append(item)


# ------------------------------------------------------------------ one graph
def analyze_graph(n, edges, ctr, *, triples, m_limit, tag):
    """对一张图逐三元组检查全部断言。返回统计 dict。"""
    m = len(edges)
    assert m <= m_limit
    pa, pb, eset, ne_list = build_parts(n, edges)
    stat = {"tag": tag, "n": n, "m": m, "masks": int(pa.shape[0]), "cases": 0,
            "s_neg": 0, "s_zero": 0, "s_pos": 0, "min_s": 0, "max_s": 0,
            "mism_A1": 0, "mism_A2": 0, "mism_A3": 0, "viol_C1": 0, "viol_C2": 0,
            "viol_C3": 0, "viol_climb": 0, "cases_climb": 0, "mism_choose": 0}
    adj = {tuple(sorted(e)) for e in edges}
    for g, a, b in triples:
        stat["cases"] += 1
        tA = types_of(pa, g, a, b)
        tB = types_of(pb, g, a, b)
        e0 = eta_of(tA, tB)
        Su = int(e0.sum())
        if Su < stat["min_s"]:
            stat["min_s"] = Su
        if Su > stat["max_s"]:
            stat["max_s"] = Su
        if Su < 0:
            stat["s_neg"] += 1
            note("negS", {"n": n, "m": m, "edges": edges, "tri": [g, a, b], "S": Su})
        elif Su == 0:
            stat["s_zero"] += 1
        else:
            stat["s_pos"] += 1
            note("posS", {"n": n, "m": m, "edges": edges, "tri": [g, a, b], "S": Su})
        ctr.inc("cases")

        # ---- (A1)/(A2): Delta_(g,a) = Delta_(g,b) = -S ; (A3) Delta_(a,b)
        if g != a:
            d = delta_from_parts(pa, pb, tA, tB, (g, a), g, a, b)
            if d != -Su:
                stat["mism_A1"] += 1
                note("ident_mismatch", {"kind": "A1", "n": n, "m": m, "edges": edges,
                                        "tri": [g, a, b], "delta": d, "S": Su})
            ctr.inc("A1")
        if g != b:
            d = delta_from_parts(pa, pb, tA, tB, (g, b), g, a, b)
            if d != -Su:
                stat["mism_A2"] += 1
                note("ident_mismatch", {"kind": "A2", "n": n, "m": m, "edges": edges,
                                        "tri": [g, a, b], "delta": d, "S": Su})
            ctr.inc("A2")
        if a != b:
            c = counts_of(tA, tB)
            pred = -Su - int(c[S, S]) - 2 * int(c[S, P])
            d = delta_from_parts(pa, pb, tA, tB, (a, b), g, a, b)
            if d != pred:
                stat["mism_A3"] += 1
                note("ident_mismatch", {"kind": "A3", "n": n, "m": m, "edges": edges,
                                        "tri": [g, a, b], "delta": d, "pred": pred, "S": Su})
            ctr.inc("A3")

        # ---- 推论 C1/C2/C3 的直接检查
        if g != a and (min(g, a), max(g, a)) in adj:
            if Su != 0:
                stat["viol_C1"] += 1
                note("claim_mismatch", {"kind": "C1-ga", "n": n, "m": m,
                                        "edges": edges, "tri": [g, a, b], "S": Su})
        if g != b and (min(g, b), max(g, b)) in adj:
            if Su != 0:
                stat["viol_C1"] += 1
                note("claim_mismatch", {"kind": "C1-gb", "n": n, "m": m,
                                        "edges": edges, "tri": [g, a, b], "S": Su})
        if a != b and (min(a, b), max(a, b)) in adj:
            if Su > 0:
                stat["viol_C2"] += 1
                note("claim_mismatch", {"kind": "C2-ab", "n": n, "m": m,
                                        "edges": edges, "tri": [g, a, b], "S": Su})
        if g == a or g == b:
            if Su != 0:
                stat["viol_C3"] += 1
                note("claim_mismatch", {"kind": "C3-g-eq", "n": n, "m": m,
                                        "edges": edges, "tri": [g, a, b], "S": Su})
        if a == b and g != a:
            c = counts_of(tA, tB)
            pred = -(int(c[T1, T2]) + int(c[P, S]) + int(c[P, T1]) + int(c[P, T2]) + int(c[P, P]))
            if Su != pred or Su > 0:
                stat["viol_C3"] += 1
                note("claim_mismatch", {"kind": "C3-a-eq-b", "n": n, "m": m,
                                        "edges": edges, "tri": [g, a, b], "S": Su,
                                        "pred": pred})

        # ---- (C4)/(C5) 构造性选边：e 使 S(U+e)=0（即 Delta=-S）
        if m <= 2 * n - 5 and ne_list:
            stat["cases_climb"] += 1
            e = None
            if g != a and (min(g, a), max(g, a)) not in adj:
                e = (g, a)
            elif g != b and (min(g, b), max(g, b)) not in adj:
                e = (g, b)
            else:
                e = ne_list[0]
            d = delta_from_parts(pa, pb, tA, tB, e, g, a, b)
            if d != -Su:
                stat["mism_choose"] += 1
                note("claim_mismatch", {"kind": "choose", "n": n, "m": m,
                                        "edges": edges, "tri": [g, a, b], "e": e,
                                        "delta": d, "S": Su})
            if d < 0:
                stat["viol_climb"] += 1
    return stat


# ------------------------------------------------------------------ triples
def all_triples(n):
    return list(itertools.product(range(n), repeat=3))


def some_triples(n, k, rng):
    out = list(itertools.product(range(n), repeat=3))
    rng.shuffle(out)
    return out[:k]


# ------------------------------------------------------------------ graph sets
def atlas_graphs(max_n=7, max_m_factor=2):
    out = []
    for G in nx.graph_atlas_g():
        n = G.number_of_nodes()
        if n < 2 or n > max_n:
            continue
        if not nx.is_connected(G):
            continue
        edges = [tuple(sorted(e)) for e in G.edges()]
        m = len(edges)
        if m > max_m_factor * n - 4:
            continue
        out.append((n, edges))
    return out


def multigraphs(n, rng, sample=None, mult=2):
    pairs = list(itertools.combinations(range(n), 2))
    out = []
    if len(pairs) <= 10:
        for mults in itertools.product(range(mult + 1), repeat=len(pairs)):
            edges = []
            for (u, v), k in zip(pairs, mults):
                edges += [(u, v)] * k
            if len(edges) <= 2 * n - 4 and connected(n, edges):
                out.append((n, edges))
        if sample is not None and len(out) > sample:
            rng.shuffle(out)
            out = out[:sample]
    else:
        for _ in range(sample or 200):
            edges = []
            for (u, v) in pairs:
                k = rng.choices([0, 1, 2], weights=[6, 3, 1])[0]
                edges += [(u, v)] * k
            if len(edges) <= 2 * n - 4 and connected(n, edges):
                out.append((n, edges))
    return out


def random_simple(n, m, rng, tries=200):
    pairs = list(itertools.combinations(range(n), 2))
    for _ in range(tries):
        E = rng.sample(pairs, m)
        if connected(n, E):
            return E
    return None


def cubic_graphs(n, want, rng):
    """生成 n 顶点全部连通 3-正则同构类（n=10 时应有 19 类）。"""
    reps = []
    for _ in range(4000):
        if len(reps) >= want:
            break
        try:
            G = nx.random_regular_graph(3, n, seed=rng.randrange(1 << 30))
        except nx.NetworkXError:
            continue
        if not nx.is_connected(G):
            continue
        if any(nx.is_isomorphic(G, H) for H in reps):
            continue
        reps.append(G)
    return [sorted(tuple(sorted(e)) for e in G.edges()) for G in reps]


# ------------------------------------------------------------------ phases
def phase_atlas(ctr, stats):
    rng = random.Random(20261017)
    for n, edges in atlas_graphs(max_n=7, max_m_factor=2):
        stats.append(analyze_graph(n, edges, ctr, triples=all_triples(n),
                                   m_limit=2 * n - 4, tag="atlas"))


def phase_multigraph(ctr, stats):
    rng = random.Random(20261018)
    for n in (3, 4):
        for n_, edges in multigraphs(n, rng):
            stats.append(analyze_graph(n_, edges, ctr, triples=all_triples(n_),
                                       m_limit=2 * n_ - 4, tag="multi"))
    for n, keep in ((5, 250), (6, 120)):
        multis = multigraphs(n, rng, sample=keep)
        for n_, edges in multis:
            stats.append(analyze_graph(n_, edges, ctr, triples=all_triples(n_),
                                       m_limit=2 * n_ - 4, tag="multi"))


def phase_random(ctr, stats):
    rng = random.Random(20261019)
    for n in (8, 9):
        for m in range(n - 1, min(2 * n - 4, n * (n - 1) // 2) + 1):
            for _ in range(14):
                E = random_simple(n, m, rng)
                if E is None:
                    continue
                stats.append(analyze_graph(n, E, ctr, triples=some_triples(n, 96, rng),
                                           m_limit=2 * n - 4, tag="rand"))
    # 稠密端：m=2n-3 应 S=0（R1500-A 对照）
    for n in (8, 9):
        for _ in range(10):
            E = random_simple(n, 2 * n - 3, rng)
            if E is not None:
                stats.append(analyze_graph(n, E, ctr, triples=some_triples(n, 40, rng),
                                           m_limit=2 * n - 3, tag="dense"))


def phase_cubic10(ctr, stats):
    rng = random.Random(20261020)
    graphs = cubic_graphs(10, 19, rng)
    n = 10
    for edges in graphs:
        stats.append(analyze_graph(n, edges, ctr, triples=all_triples(n),
                                   m_limit=2 * n - 4, tag="cubic10"))


def phase_kernels(ctr, stats):
    rng = random.Random(20261021)
    # n=11,12 近 3-正则核（m <= 2n-5 与 2n-4 混合），随机三元组
    for n in (11, 12):
        for _ in range(60):
            try:
                G = nx.random_regular_graph(3, n, seed=rng.randrange(1 << 30))
            except nx.NetworkXError:
                continue
            edges = [tuple(sorted(e)) for e in G.edges()]
            m = len(edges)
            if m > 2 * n - 4:
                continue
            stats.append(analyze_graph(n, edges, ctr, triples=some_triples(n, 140, rng),
                                       m_limit=2 * n - 4, tag="kernel"))
    # n=12 加一条额外边到 m=2n-5，以及 n=10 立方加边
    for n in (10, 12):
        base = cubic_graphs(n, 8, rng)
        for edges in base:
            pairs = list(itertools.combinations(range(n), 2))
            es = set(edges)
            extra = [p for p in pairs if p not in es]
            rng.shuffle(extra)
            e = extra[0]
            edges2 = edges + [e]
            if len(edges2) <= 2 * n - 4:
                stats.append(analyze_graph(n, edges2, ctr,
                                           triples=some_triples(n, 140, rng),
                                           m_limit=2 * n - 4, tag="kernel+"))


def phase_crosscheck(ctr):
    """向量化引擎 vs 标量引擎（含平行边新增、以及 S(U+e) 全枚举）。"""
    rng = random.Random(20261022)
    bad = 0
    n_cases = 0
    for n in range(3, 7):
        for _ in range(40):
            pairs = list(itertools.combinations(range(n), 2))
            m = rng.randint(n - 1, 2 * n - 4)
            E = rng.sample(pairs, m)
            if not connected(n, E):
                continue
            pa, pb, eset, ne_list = build_parts(n, E)
            for _ in range(6):
                g, a, b = (rng.randrange(n), rng.randrange(n), rng.randrange(n))
                tA = types_of(pa, g, a, b)
                tB = types_of(pb, g, a, b)
                Su = int(eta_of(tA, tB).sum())
                if Su != S_of(n, E, g, a, b):
                    bad += 1
                for (u, v) in [(g, a), (g, b), (a, b)] + [rng.choice(pairs) for _ in range(2)]:
                    if u == v:
                        continue
                    d_vec = delta_from_parts(pa, pb, tA, tB, (u, v), g, a, b)
                    d_sca = delta_direct(n, sorted(E), (u, v) if u < v else (v, u), g, a, b)
                    if d_vec != d_sca:
                        bad += 1
                        note("claim_mismatch", {"kind": "crosscheck", "n": n, "edges": E,
                                                "tri": [g, a, b], "e": [u, v],
                                                "vec": d_vec, "sca": d_sca})
                    n_cases += 1
    ctr.inc("crosscheck_cases", n_cases)
    ctr.inc("crosscheck_bad", bad)


# ------------------------------------------------------------------ main
def main():
    rng0 = random.Random(20261023)
    stats = []
    phase_atlas(C, stats)
    phase_multigraph(C, stats)
    phase_random(C, stats)
    phase_cubic10(C, stats)
    phase_kernels(C, stats)
    phase_crosscheck(C)

    tot = {k: 0 for k in ("cases", "mism_A1", "mism_A2", "mism_A3", "viol_C1",
                          "viol_C2", "viol_C3", "viol_climb", "cases_climb",
                          "mism_choose")}
    max_s = -10 ** 9
    min_s = 10 ** 9
    n_cases = 0
    s_neg = s_pos = s_zero = 0
    for st in stats:
        n_cases += st["cases"]
        max_s = max(max_s, st["max_s"])
        min_s = min(min_s, st["min_s"])
        s_neg += st["s_neg"]
        s_pos += st["s_pos"]
        s_zero += st["s_zero"]
        for k in tot:
            tot[k] += st[k]

    out = {
        "script": "R1510-B-2 r1510b_atlas.py",
        "graphs": len(stats),
        "cases": n_cases,
        "S_neg": s_neg,
        "S_zero": s_zero,
        "S_pos": s_pos,
        "max_S": max_s,
        "min_S": min_s,
        "identity_cases": {"A1": C.d.get("A1", 0), "A2": C.d.get("A2", 0),
                           "A3": C.d.get("A3", 0)},
        "mismatches": {k: tot[k] for k in ("mism_A1", "mism_A2", "mism_A3")},
        "corollary_violations": {k: tot[k] for k in ("viol_C1", "viol_C2", "viol_C3")},
        "climb": {"cases": tot["cases_climb"], "violations": tot["viol_climb"],
                  "choose_mismatch": tot["mism_choose"]},
        "crosscheck": {"cases": C.d.get("crosscheck_cases", 0),
                       "bad": C.d.get("crosscheck_bad", 0)},
        "samples": SAMPLES,
        "per_graph": stats,
    }
    p = HERE / "r1510b_atlas.json"
    p.write_text(json.dumps(out, ensure_ascii=False, indent=1), encoding="utf-8")
    print("graphs", len(stats), "cases", n_cases)
    print("S neg/zero/pos", s_neg, s_zero, s_pos, "maxS", max_s, "minS", min_s)
    print("mism A1/A2/A3", tot["mism_A1"], tot["mism_A2"], tot["mism_A3"])
    print("viol C1/C2/C3", tot["viol_C1"], tot["viol_C2"], tot["viol_C3"])
    print("climb cases", tot["cases_climb"], "viol", tot["viol_climb"],
          "choose_mis", tot["mism_choose"])
    print("crosscheck", C.d.get("crosscheck_cases", 0), "bad", C.d.get("crosscheck_bad", 0))
    print("json ->", p)


if __name__ == "__main__":
    main()
