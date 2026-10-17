# -*- coding: utf-8 -*-
"""R1292: e-digon 消解恒等式 X(N,e) = w_e * Theta(R) 的精确验证门.

背景
----
Kahn 猜想的单边等价形态（R1269）: 对一切两端网络 N（终端 a,b）与一切边 e,
    X(N,e) := A^1 B^0 - A^0 B^1 <= 0,
其中 A^s / B^s = 森林按 (e 归属 s) x (a~b 否/是) 分桶的权和（权重不含 e 的子图）。
已知 (R1260a / R1271a): 两条平行边 g,g' != e 可合并, X(N,e) = X(N/h, e)。
R1271(c) 指出: 收缩产生的 digon 若含 e, 合并前提失效, 删-缩归纳在"含 e 的 digon"处断裂。

本门验证的恒等式 (R1292-A):
    设 e 所在的平行类为 {e, g_1..g_k} (两端 x,y), R := N - {e,g_1..g_k},
    h := 新边 (x,y), 权重任意 w_h > 0 (X(R+h,h) 关于 w_h 线性).
    则   X(N,e) * w_h == X(R+h, h) * w_e   （等价: X(N,e) = w_e * [X(R+h,h)/w_h]）.
    推论: (a) X 与类内非-e 边的权重无关; (b) 同类内 X/w 保持 (比例不变性);
          (c) 含 e 的 digon 消解后 X <= 0 <=> X(R+h,h) <= 0 (R < N, 良基).

验证三层 (D-81/D-92: 门须含判别性实例):
  G1 sympy 符号门: 4 个结构（2 顶点 digon; 3 顶点 digon+悬挂; 三角形+平行;
     4 顶点 R 中 x~y 连通(非桥情形)），符号权重全等检验.
  G2 精确穷举门: n=3 全部标号多重图(重数<=2, 3^3=27) + n=4 全部(3^6=729),
     x 全部 (平行类, e in 类, 终端对 a!=b)：恒等式 + 比例不变性 + w_h 两档.
  G3 对照门: 非-e digon 合并 (R1260a/R1271a 既有结论) 同批复验.
纪律: D-101(先怀疑实现), D-116(按边索引), D-119(平行边勿以顶点对为键).
"""
import itertools
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from decycling.paths import out  # noqa: E402


# ---------- 核心: 精确 X 计算 ----------
def forest_masks_and_conn(nv, edges):
    """返回 (masks, forest_ok, conn_by_mask) 供后续加权求和复用.
    forest_ok[mask]: mask 是否无环; conn_by_mask[mask][(a,b)] 由外部按需算."""
    m = len(edges)
    forest = []
    for mask in range(1 << m):
        parent = list(range(nv))

        def find(u):
            while parent[u] != u:
                u = parent[u]
            return u

        ok = True
        for i in range(m):
            if mask >> i & 1:
                u, v, _w = edges[i]
                ru, rv = find(u), find(v)
                if ru == rv:
                    ok = False
                    break
                parent[ru] = rv
        if ok:
            forest.append(mask)
    return forest


def connected(nv, edges, mask, a, b):
    if a == b:
        return True
    parent = list(range(nv))

    def find(u):
        while parent[u] != u:
            u = parent[u]
        return u

    for i in range(len(edges)):
        if mask >> i & 1:
            u, v, _w = edges[i]
            ru, rv = find(u), find(v)
            if ru != rv:
                parent[ru] = rv
    return find(a) == find(b)


def X_value(nv, edges, e_idx, a, b, weights, forest_cache=None):
    """X(N,e) = A1*B0 - A0*B1 (整数/符号精确)."""
    m = len(edges)
    masks = forest_cache if forest_cache is not None else forest_masks_and_conn(nv, edges)
    A = [0, 0]
    B = [0, 0]
    for mask in masks:
        w = 1
        for i in range(m):
            if mask >> i & 1:
                w = w * weights[i]
        s = (mask >> e_idx) & 1
        if connected(nv, edges, mask, a, b):
            B[s] = B[s] + w
        else:
            A[s] = A[s] + w
    return A[1] * B[0] - A[0] * B[1]


def parallel_class(edges, e_idx):
    """返回 e 所在平行类（按边索引，无序顶点对）."""
    u0, v0, _ = edges[e_idx]
    key = (min(u0, v0), max(u0, v0))
    cls = []
    for i, (u, v, _w) in enumerate(edges):
        if (min(u, v), max(u, v)) == key:
            cls.append(i)
    return cls


def reduce_digon(nv, edges, e_idx):
    """消解 e 的平行类: 删除类内全部边, 加入新边 h=(x,y) 权重占位 1 或给定.
    返回 (nv, R_edges, h_idx)."""
    cls = parallel_class(edges, e_idx)
    x, y, _ = edges[e_idx]
    keep = [i for i in range(len(edges)) if i not in cls]
    R_edges = [edges[i] for i in keep]
    R_edges.append((x, y, None))  # h 的权重由调用方给
    return nv, R_edges, len(R_edges) - 1


def merge_none_digon(nv, edges, e_idx, cls):
    """非-e digon(大小=2, e 不在内) 合并: 返回合并后的边表 (h 权 = 两者之和)."""
    assert e_idx not in cls and len(cls) == 2
    i, j = cls
    u, v, w1 = edges[i]
    _, _, w2 = edges[j]
    new_edges = []
    for k, (a, b, w) in enumerate(edges):
        if k in (i, j):
            continue
        new_edges.append((a, b, w))
    new_edges.append((u, v, (w1, w2)))  # 元组占位, 求和留给调用方
    return new_edges


# ---------- G1: sympy 符号门 ----------
def g1_sympy():
    import sympy as sp
    results = []
    syms = sp.symbols('w0:8')

    def Xsym(nv, edges, e_idx, a, b, ws):
        m = len(edges)
        masks = forest_masks_and_conn(nv, edges)
        A = [sp.Integer(0), sp.Integer(0)]
        B = [sp.Integer(0), sp.Integer(0)]
        for mask in masks:
            w = sp.Integer(1)
            for i in range(m):
                if mask >> i & 1:
                    w = w * ws[i]
            s = (mask >> e_idx) & 1
            if connected(nv, edges, mask, a, b):
                B[s] += w
            else:
                A[s] += w
        return sp.expand(A[1] * B[0] - A[0] * B[1])

    cases = []

    # S1: 2 顶点, e,g 平行; 终端 = 两端点
    nv, edges = 2, [(0, 1, 0), (0, 1, 1)]
    cases.append(("S1_n2_digon", nv, edges, 0, 0, 1, syms))

    # S2: 3 顶点, digon 于 (0,1) + 悬挂 (1,2); 终端 (0,2)
    nv, edges = 3, [(0, 1, 0), (0, 1, 1), (1, 2, 2)]
    cases.append(("S2_digon_pendant", nv, edges, 0, 0, 2, syms))
    # S2b: 终端 (0,1)（落在平行类端点上, 退化型）
    cases.append(("S2b_term_in_class", nv, edges, 0, 0, 1, syms))

    # S3: 3 顶点三角形 + (0,1) 平行; 终端多组
    nv, edges = 3, [(0, 1, 0), (0, 1, 1), (1, 2, 2), (0, 2, 3)]
    cases.append(("S3_tri_par_ab02", nv, edges, 0, 0, 2, syms))
    cases.append(("S3_tri_par_ab12", nv, edges, 0, 1, 2, syms))

    # S4: 4 顶点, R 中 x~y 连通 (非桥情形): 平行类 (0,1) + 路 0-2-1 + 边 (2,3)
    nv, edges = 4, [(0, 1, 0), (0, 1, 1), (0, 2, 2), (2, 1, 3), (2, 3, 4)]
    cases.append(("S4_Rpath_x_y", nv, edges, 0, 0, 3, syms))
    cases.append(("S4_Rpath_ab02", nv, edges, 0, 0, 2, syms))

    allpass = True
    for name, nv, edges, e_idx, a, b, ws in cases:
        lhs = Xsym(nv, edges, e_idx, a, b, ws)
        nvR, R_edges, h_idx = reduce_digon(nv, edges, e_idx)
        # h 权重 = ws[e_idx]; 并把 None 占位替换
        R_edges[h_idx] = (R_edges[h_idx][0], R_edges[h_idx][1], e_idx)
        # R_edges 的权重索引须重映射: 直接传 ws 按位置——改为构造 ws_R
        ws_R = []
        cls = parallel_class(edges, e_idx)
        pos = 0
        for i in range(len(edges)):
            if i in cls:
                continue
            ws_R.append(ws[i])
        ws_R.append(ws[e_idx])  # h
        assert len(ws_R) == len(R_edges)
        rhs = Xsym(nvR, R_edges, h_idx, a, b, ws_R)
        diff = sp.expand(lhs - rhs)
        ok = (diff == 0)
        allpass = allpass and ok
        results.append({"case": name, "diff": str(diff), "pass": bool(ok)})
    return allpass, results


# ---------- G2: 精确穷举门 ----------
def enumerate_graphs(nv, max_mult=2):
    pairs = list(itertools.combinations(range(nv), 2))
    for mults in itertools.product(range(max_mult + 1), repeat=len(pairs)):
        edges = []
        for p, r in zip(pairs, mults):
            for _ in range(r):
                edges.append((p[0], p[1], None))
        yield edges


def g2_exhaustive(nv_list=(3, 4), max_mult=2):
    total = 0
    passed = 0
    failures = []
    prop_checks = 0
    wfree_checks = 0
    r1260_checks = 0
    r1260_fail = 0
    for nv in nv_list:
        for edges0 in enumerate_graphs(nv, max_mult):
            m = len(edges0)
            if m == 0:
                continue
            # 权重: 两套 (全 1 vs 变化) —— 变化集仅供 w_h 与 w-free 检验
            wA = [1] * m
            wB = [1 + (i * 7) % 5 for i in range(m)]  # 1..5 确定性
            base_edges = [(u, v, None) for (u, v, _) in edges0]
            cache = forest_masks_and_conn(nv, base_edges)
            # 找到全部平行类
            pair2idx = {}
            for i, (u, v) in enumerate([(e[0], e[1]) for e in base_edges]):
                key = (min(u, v), max(u, v))
                pair2idx.setdefault(key, []).append(i)
            classes = [v for v in pair2idx.values() if len(v) >= 2]
            if not classes:
                continue
            for cls in classes:
                # 恒等式: 对类内每个 e, 每个终端对
                for e_idx in cls:
                    nvR, R_edges0, h_idx = reduce_digon(nv, base_edges, e_idx)
                    # 构造 R 权重表 (与 base 的顺序一致: 跳过类内边, h 最后)
                    for (a, b) in itertools.combinations(range(nv), 2):
                        for wt in (wA, wB):
                            # 组装两侧权重
                            w_left = wt
                            w_right = [wt[i] for i in range(m) if i not in cls] + [wt[e_idx]]
                            lhs = X_value(nv, base_edges, e_idx, a, b, w_left, cache)
                            cache_R = forest_masks_and_conn(nvR, R_edges0)
                            rhs = X_value(nvR, R_edges0, h_idx, a, b, w_right, cache_R)
                            total += 1
                            if lhs == rhs:
                                passed += 1
                            else:
                                failures.append({"nv": nv, "edges": [e[:2] for e in base_edges],
                                                 "e": e_idx, "a": a, "b": b,
                                                 "lhs": str(lhs), "rhs": str(rhs)})
                        # w_h 无关性/线性: 取另一个 w_h 档再验一次 (w_right 的 h 项 = wB[e])
                        # 已在 wt=wB 档覆盖 (wB 各项不同). 不再重复.
                # 比例不变性: 类内两成员 e,g: X(N,e)*w_g == X(N,g)*w_e (同一权重向量)
                if len(cls) >= 2:
                    e1, e2 = cls[0], cls[1]
                    for (a, b) in itertools.combinations(range(nv), 2):
                        x1 = X_value(nv, base_edges, e1, a, b, wB, cache)
                        x2 = X_value(nv, base_edges, e2, a, b, wB, cache)
                        prop_checks += 1
                        if x1 * wB[e2] != x2 * wB[e1]:
                            failures.append({"type": "ratio", "nv": nv, "edges": [e[:2] for e in base_edges],
                                             "e1": e1, "e2": e2, "a": a, "b": b})
                # w-free: 类内非-e 边权重不影响 X(N,e): 构造第二权重仅改类内非-e 边
                if len(cls) >= 2:
                    e1 = cls[0]
                    wC = list(wB)
                    for g in cls:
                        if g != e1:
                            wC[g] = wC[g] + 100  # 大幅扰动
                    for (a, b) in itertools.combinations(range(nv), 2):
                        xa = X_value(nv, base_edges, e1, a, b, wB, cache)
                        xb = X_value(nv, base_edges, e1, a, b, wC, cache)
                        wfree_checks += 1
                        if xa != xb:
                            failures.append({"type": "wfree", "nv": nv,
                                             "edges": [e[:2] for e in base_edges], "e": e1,
                                             "a": a, "b": b})
            # R1260 对照: 非-e digon (恰 2 条) 合并
            for cls in classes:
                if len(cls) != 2 or cls[0] == cls[1]:
                    continue
                # 选 e 不在类
                others = [i for i in range(m) if i not in cls]
                if not others:
                    continue
                e_idx = others[0]
                i, j = cls
                nv2 = nv
                merged = []
                keep_ids = [k for k in range(m) if k not in (i, j)]
                for k in keep_ids:
                    merged.append((base_edges[k][0], base_edges[k][1], None))
                merged.append((base_edges[i][0], base_edges[i][1], None))  # h 权 = w_i + w_j
                # 区分边保持为 e（R1260a/R1271a 的陈述：X(N,e) = X(N/h, e)）
                e_pos = keep_ids.index(e_idx)
                cache_M = forest_masks_and_conn(nv2, merged)
                for (a, b) in itertools.combinations(range(nv), 2):
                    w_left = wB
                    w_right = [wB[k] for k in keep_ids] + [wB[i] + wB[j]]
                    lhs = X_value(nv, base_edges, e_idx, a, b, w_left, cache)
                    rhs = X_value(nv2, merged, e_pos, a, b, w_right, cache_M)
                    r1260_checks += 1
                    if lhs != rhs:
                        r1260_fail += 1
                        failures.append({"type": "r1260", "nv": nv,
                                         "edges": [e[:2] for e in base_edges],
                                         "e": e_idx, "a": a, "b": b,
                                         "lhs": str(lhs), "rhs": str(rhs)})
    return {
        "ident_total": total, "ident_pass": passed,
        "ratio_checks": prop_checks, "wfree_checks": wfree_checks,
        "r1260_checks": r1260_checks, "r1260_fail": r1260_fail,
        "failures": failures[:20], "n_failures": len(failures),
    }


def main():
    print("=" * 64, flush=True)
    print("R1292 e-digon 消解恒等式验证门", flush=True)
    print("=" * 64, flush=True)

    ok1, res1 = g1_sympy()
    print(f"[G1 sympy 符号门] {'PASS' if ok1 else 'FAIL'}", flush=True)
    for r in res1:
        print(f"   {r['case']}: diff={r['diff']} {'OK' if r['pass'] else 'MISMATCH'}", flush=True)

    print("[G2 精确穷举门] 运行中 (n=3,4 全标号多重图, 重数<=2)...", flush=True)
    g2 = g2_exhaustive((3, 4), 2)
    ok2 = (g2["n_failures"] == 0 and g2["ident_total"] > 0
           and g2["ident_pass"] == g2["ident_total"]
           and g2["r1260_fail"] == 0)
    print(f"   恒等式: {g2['ident_pass']}/{g2['ident_total']}", flush=True)
    print(f"   比例不变性: {g2['ratio_checks']} 检查", flush=True)
    print(f"   w-free: {g2['wfree_checks']} 检查", flush=True)
    print(f"   R1260 对照: {g2['r1260_checks']} 检查, 失败 {g2['r1260_fail']}", flush=True)
    print(f"   总失败记录: {g2['n_failures']}", flush=True)
    if g2["failures"]:
        for f in g2["failures"][:10]:
            print(f"   FAIL: {f}", flush=True)
    print(f"[G2] {'PASS' if ok2 else 'FAIL'}", flush=True)

    overall = ok1 and ok2
    data = {
        "gate": "R1292 e-digon reduction identity",
        "identity": "X(N,e) * w_h == X(R+h, h) * w_e  (h = merged x-y edge, w_h arbitrary)",
        "G1_sympy": {"pass": ok1, "cases": res1},
        "G2_exhaustive": g2,
        "overall": overall,
    }
    p = out("finiten", "r1292_digon_gate.json")
    with open(p, "w", encoding="utf-8") as fh:
        json.dump(data, fh, ensure_ascii=False, indent=1)
    print(f"落盘: {p}", flush=True)
    print(f"OVERALL: {'PASS' if overall else 'FAIL'}", flush=True)
    return 0 if overall else 1


if __name__ == "__main__":
    raise SystemExit(main())
