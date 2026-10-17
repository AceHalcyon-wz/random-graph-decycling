# -*- coding: utf-8 -*-
"""r1434_indep_abstract_check.py —— 独立复核 R1430/R1431：基例 4-胞引理与 7-标签划分归约。

【定义来源】随机图去环数.md §1.5.9 R1370–R1371 与 §9.6.2 (xlix)–(liii)。

【命题（待独立复核）】固定图 N 的标记 {g,a,b}、星边 s1=(g,y1)、s2=(g,y2)、
幽灵边 e=(u,v)（e 不是 N 的边）。胞 (f,G)：f、G 各为 N 的森林，且两星边各恰好
出现在 f 或 G 之一。胞值 V(f,G) = T(φ(f), γ(G))：
  γ(X) = {g,a,b} 在森林 X 中的连通型 ∈ {gab, ga, gb, ab, sep}；
  φ(X) = 'ux'（若 u,v 在 X 中已连通，此时 V=0），否则把 X 中 comp(u) 与 comp(v)
          合并后，再取 {g,a,b} 的连通型；
  T = 对称 5×5 表：T(gab,sep)=T(sep,gab)=-1；T(ab,ab)=+2；T(ga,gb)=T(gb,ga)=1；
      T(ga,ab)=T(ab,ga)=T(gb,ab)=T(ab,gb)=T(ab,sep)=T(sep,ab)=1；其余 = 0。

基例桶（填充桶）：
  B(S) := Σ_{(f,G) 胞, f⊇S, G⊇S, 且两胞在 S 外只使用星边} V(f,G)
        = Σ_{4 个星分配 (Fs,Gs)} [若 f=S∪Fs 与 G=S∪Gs 均森林则取 V，否则跳过]，
  其中 4 分配 = {(s1s2,∅), (∅,s1s2), (s1,s2), (s2,s1)}。

命题：① B(S) ≥ 0（任意 N、任意森林 S、任意 e、任意星配置）；
      ② B(S) 只依赖 S 在 7 标签 {g,a,b,u,v,y1,y2} 上诱导的划分 π。

【本脚本独立性】不 import、不复制 research/r1430_abstract_base.py 与
research/r1431_abstract_bridge.py 的任何代码路径；从上面定义直接实现：
  1. Bell(7)=877 个划分（受限增长串 RGS 枚举）；
  2. 每个 π 构造"最简见证图"：7 标签 + 辅助顶点，同块标签以树边相连（树的所有边
     都经由辅助顶点，天然绕开禁忌直边 (g,y1),(g,y2),(u,v)）；直接枚举 4 个星分配、
     用并查集判定两侧森林性并算 V、求和得 B；
  3. 五种见证构造（star/path/path2：每块分别用 1 / k-1 / 2(k-1) 个辅助顶点；
     direct：块内生成树允许非禁忌直边，仅禁忌对用辅助顶点绕开；
     hanging：star 见证 + 悬挂结构（额外顶点/边"不进入"测试））＋
     一种"纯抽象块"实现，六路对撞以验证"B 只依赖 π"；
  4. 对照参考：r1430（min=0，分布 {0:847,2:2,4:17,6:2,8:9}）、r1431（877/877 match）；
  5. 附加：S∪{s1,s2} 非森林（nonfull）子域仅剩两个分裂胞 (s1,s2)/(s2,s1)，
     验证该子和 ≥ 0（对应 R1424 的 nonfull 域补测）。

运行：python research/r1434_indep_abstract_check.py
输出：decycling_results/finiten/r1434_indep_abstract.json（decycling.paths 不可用时
      退回 research/r1434_indep_abstract.json 并注明）。
"""

import json
import os
import sys
import time
from collections import Counter

# stdout 编码兜底（Windows 管道）
try:
    sys.stdout.reconfigure(encoding="utf-8")
except Exception:
    pass

# ---------------------------------------------------------------------------
# 标签与常量
# ---------------------------------------------------------------------------
G, A, B, U, V, Y1, Y2 = range(7)          # 标签索引：g,a,b,u,v,y1,y2
LABELS = ("g", "a", "b", "u", "v", "y1", "y2")
S1E = (G, Y1)                             # 星边 s1 = (g, y1)
S2E = (G, Y2)                             # 星边 s2 = (g, y2)
FORBIDDEN_DIRECT = (frozenset((G, Y1)), frozenset((G, Y2)), frozenset((U, V)))
STYLES = ("star", "path", "path2", "direct", "hanging")

# T 表（对称；未列入者恒 0）—— 从 R1371(b)/R1407 的定义逐格录入
T_TABLE = {
    ("gab", "sep"): -1, ("sep", "gab"): -1,
    ("ab", "ab"): 2,
    ("ga", "gb"): 1, ("gb", "ga"): 1,
    ("ga", "ab"): 1, ("ab", "ga"): 1,
    ("gb", "ab"): 1, ("ab", "gb"): 1,
    ("ab", "sep"): 1, ("sep", "ab"): 1,
}
ABC_TYPES = ("gab", "ga", "gb", "ab", "sep")


def t_of(phi, gam):
    return T_TABLE.get((phi, gam), 0)


def t_table_symmetric():
    return all(t_of(x, y) == t_of(y, x) for x in ABC_TYPES for y in ABC_TYPES)


# ---------------------------------------------------------------------------
# 并查集
# ---------------------------------------------------------------------------
class DSU:
    __slots__ = ("p",)

    def __init__(self, n):
        self.p = list(range(n))

    def find(self, x):
        p = self.p
        while p[x] != x:
            p[x] = p[p[x]]
            x = p[x]
        return x

    def union(self, x, y):
        rx, ry = self.find(x), self.find(y)
        if rx == ry:
            return False          # 已连通 ⇒ 此边将闭链
        self.p[rx] = ry
        return True

    def conn(self, x, y):
        return self.find(x) == self.find(y)

    def clone(self):
        d = DSU.__new__(DSU)
        d.p = self.p[:]
        return d


# ---------------------------------------------------------------------------
# 胞值 V 与 4-胞和 B
# ---------------------------------------------------------------------------
def abc_type(d):
    """{g,a,b} 在并查集 d 中的连通型。"""
    rg, ra, rb = d.find(G), d.find(A), d.find(B)
    if rg == ra and rg == rb:
        return "gab"
    if rg == ra:
        return "ga"
    if rg == rb:
        return "gb"
    if ra == rb:
        return "ab"
    return "sep"


def cell_value(uf_f, uf_g):
    """V(f, G) = T(φ(f), γ(G))；φ='ux'（u~v in f）时值 0。"""
    if uf_f.conn(U, V):
        return 0
    d2 = uf_f.clone()
    d2.union(U, V)               # 合并 comp(u) 与 comp(v)
    phi = abc_type(d2)
    gam = abc_type(uf_g)
    return t_of(phi, gam)


def build_forest(extra_edges, nv, base_dsu):
    """在 base_dsu（S 的连通性）上加入 extra_edges；闭链则返回 None（非森林）。"""
    d = base_dsu.clone()
    for (x, y) in extra_edges:
        if not d.union(x, y):
            return None
    return d


ALLOCATIONS = (
    ("both2f", (S1E, S2E), ()),
    ("both2G", (), (S1E, S2E)),
    ("split_s1f", (S1E,), (S2E,)),
    ("split_s2f", (S2E,), (S1E,)),
)


def compute_cell_sum(base_dsu, nv):
    """4 个星分配的胞和。返回 (B, B_split, ok_full, detail)。

    B        = Σ_{4 分配}[两侧皆森林 → V]（填充桶定义式）；
    B_split  = 只含 (s1,s2)/(s2,s1) 两个分裂分配的同类和；
    ok_full  = S∪{s1,s2} 是否森林（= 前两个"整块"分配是否可能有效）；
    """
    total = 0
    total_split = 0
    detail = []
    for name, fs_edges, gs_edges in ALLOCATIONS:
        uf_f = build_forest(fs_edges, nv, base_dsu)
        uf_g = build_forest(gs_edges, nv, base_dsu)
        v = None
        if uf_f is not None and uf_g is not None:
            v = cell_value(uf_f, uf_g)
            total += v
            if name.startswith("split"):
                total_split += v
        detail.append({
            "alloc": name,
            "f_forest": uf_f is not None,
            "G_forest": uf_g is not None,
            "V": v,
        })
    ok_full = build_forest((S1E, S2E), nv, base_dsu) is not None
    return total, total_split, ok_full, detail


# ---------------------------------------------------------------------------
# 见证图（具体实现）
# ---------------------------------------------------------------------------
def build_witness(blocks, style):
    """7 标签 + 辅助顶点；同块标签用树边相连（全部经由辅助顶点 ⇒ 无任何直边）。

    star : 每块 1 个辅助中心 c，边 (c, t) ∀t∈块；
    path : 每块沿标签序列 t0 - c - t1 - c' - t2 - ...（每对相邻标签 1 个辅助顶点）；
    path2: 每对相邻标签 2 个辅助顶点（更长的路径）。
    返回 (edges, n_vertices)。
    """
    edges = []
    nxt = 7
    for blk in blocks:
        if len(blk) < 2:
            continue
        if style == "star":
            c = nxt
            nxt += 1
            for t in blk:
                edges.append((c, t))
        elif style == "path":
            prev = blk[0]
            for t in blk[1:]:
                c = nxt
                nxt += 1
                edges.append((prev, c))
                edges.append((c, t))
                prev = t
        elif style == "path2":
            prev = blk[0]
            for t in blk[1:]:
                c1, c2 = nxt, nxt + 1
                nxt += 2
                edges.append((prev, c1))
                edges.append((c1, c2))
                edges.append((c2, t))
                prev = t
        else:
            raise ValueError(style)
    return edges, nxt


def build_witness_direct(blocks):
    """块内生成树，允许使用非禁忌直边；(g,y1),(g,y2),(u,v) 三对仍用辅助顶点绕开。"""
    edges = []
    nxt = 7
    for blk in blocks:
        if len(blk) < 2:
            continue
        prev = blk[0]
        for t in blk[1:]:
            if frozenset((prev, t)) in FORBIDDEN_DIRECT:
                c = nxt
                nxt += 1
                edges.append((prev, c))
                edges.append((c, t))
            else:
                edges.append((prev, t))
            prev = t
    return edges, nxt


def build_witness_hanging(blocks):
    """star 见证 + 悬挂结构（孤立辅助边 + 挂到 g / u 的树叶边）。

    验证"额外顶点/边不进入"：悬挂结构不改变 7 标签诱导划分，也不应改变 B。
    """
    edges, nv = build_witness(blocks, "star")
    x1, x2, x3, x4 = nv, nv + 1, nv + 2, nv + 3
    edges = list(edges) + [(x1, x2), (x3, G), (x4, U)]
    return edges, nv + 4


def build_witness_any(blocks, style):
    if style in ("star", "path", "path2"):
        return build_witness(blocks, style)
    if style == "direct":
        return build_witness_direct(blocks)
    if style == "hanging":
        return build_witness_hanging(blocks)
    raise ValueError(style)


def no_forbidden_edges(edges):
    return all(frozenset(e) not in FORBIDDEN_DIRECT for e in edges)


def dsu_of_edges(edges, nv):
    d = DSU(nv)
    for (x, y) in edges:
        if not d.union(x, y):
            return None
    return d


def partition_of_dsu(d):
    groups = {}
    for i in range(7):
        groups.setdefault(d.find(i), []).append(i)
    return frozenset(frozenset(g) for g in groups.values())


def partition_of_blocks(blocks):
    return frozenset(frozenset(b) for b in blocks)


def blocks_dsu(blocks):
    """纯抽象实现：把每块标签直接并入同一分量（不用任何辅助顶点）。"""
    d = DSU(7)
    for blk in blocks:
        fst = blk[0]
        for t in blk[1:]:
            assert d.union(fst, t)
    return d


# ---------------------------------------------------------------------------
# 受限增长串（RGS）枚举：Bell(7) = 877
# ---------------------------------------------------------------------------
def gen_rgs(n):
    a = [0] * n
    yield tuple(a)
    while True:
        i = n - 1
        while i >= 1:
            if a[i] <= max(a[:i]):
                break
            i -= 1
        if i < 1:
            return
        a[i] += 1
        for j in range(i + 1, n):
            a[j] = 0
        yield tuple(a)


def rgs_to_blocks(rgs):
    groups = {}
    for i, v in enumerate(rgs):
        groups.setdefault(v, []).append(i)
    return [tuple(groups[v]) for v in sorted(groups)]


# ---------------------------------------------------------------------------
# 手算锚点（防实现错误的内置 sanity）
# ---------------------------------------------------------------------------
ANCHOR_CASES = (
    # (blocks, 预期 B, 说明) —— blocks 用标签索引 (g,a,b,u,v,y1,y2)=(0..6)
    (((0,), (1,), (2,), (3,), (4,), (5,), (6,)), 0, "全分离：四胞皆 V=0"),
    (((1, 2), (0,), (3,), (4,), (5,), (6,)), 8, "a~b 单块：四胞皆 T(ab,ab)=2"),
    (((5, 1), (6, 2), (0,), (3,), (4,)), 0, "y1~a,y2~b：两 -1 与两 +1 相消"),
    (((0, 1, 3), (4, 2), (5,), (6,)), 0, "g~a~u 与 v~b：四胞 φ=gab,γ=ga ⇒ 0"),
)


def run_anchor(blocks, expected, desc):
    ds_abs = blocks_dsu(blocks)
    b_abs = compute_cell_sum(ds_abs, 7)[0]
    edges, nv = build_witness(blocks, "star")
    dsw = dsu_of_edges(edges, nv)
    b_wit = compute_cell_sum(dsw, nv)[0]
    ok = (b_abs == expected) and (b_wit == expected)
    return ok, {"desc": desc, "expected": expected, "abstract": b_abs, "witness_star": b_wit}


# ---------------------------------------------------------------------------
# 主流程
# ---------------------------------------------------------------------------
def main():
    t_start = time.time()
    assert t_table_symmetric(), "T 表自检失败（不对称）"

    # 0) 手算锚点
    anchors = []
    for blocks, exp, desc in ANCHOR_CASES:
        ok, row = run_anchor(blocks, exp, desc)
        assert ok, ("锚点失败", row)
        anchors.append(row)

    # 1) 877 个划分
    rgs_list = list(gen_rgs(7))
    assert len(rgs_list) == 877, len(rgs_list)

    # 2) 逐划分计算（三风格具体见证 + 纯抽象，四路对撞）
    per_style = {st: {} for st in STYLES}
    abs_table = {}
    split_table = {}
    full_table = {}
    pos_detail = {}
    disagree = []

    for rgs in rgs_list:
        key = "".join(str(v) for v in rgs)
        blocks = rgs_to_blocks(rgs)
        part = partition_of_blocks(blocks)

        vals = {}
        for st in STYLES:
            edges, nv = build_witness_any(blocks, st)
            assert no_forbidden_edges(edges), ("禁忌直边出现", key, st)
            ds = dsu_of_edges(edges, nv)
            assert ds is not None, ("S 非森林", key, st)
            assert partition_of_dsu(ds) == part, ("见证诱导划分不符", key, st)
            b_val, b_split, ok_full, det = compute_cell_sum(ds, nv)
            vals[st] = b_val
            per_style[st][key] = b_val
            if st == "star":
                split_table[key] = b_split
                full_table[key] = ok_full
                if b_val > 0:
                    pos_detail[key] = det

        ds_abs = blocks_dsu(blocks)
        b_abs, b_split_abs, ok_full_abs, _ = compute_cell_sum(ds_abs, 7)
        abs_table[key] = b_abs

        if len(set(vals.values())) != 1:
            disagree.append({"pi": key, "kind": "style_mismatch", "vals": vals})
        if b_abs != vals["star"]:
            disagree.append({"pi": key, "kind": "abstract_vs_witness",
                             "abstract": b_abs, "star": vals["star"]})
        if ok_full_abs != full_table[key]:
            disagree.append({"pi": key, "kind": "ok_full_mismatch"})
        if not full_table[key] and split_table[key] != per_style["star"][key]:
            disagree.append({"pi": key, "kind": "nonfull_B_ne_Bsplit"})

    # 3) 统计
    b_table = per_style["star"]
    dist = Counter(b_table.values())
    min_b = min(b_table.values())
    negatives = sorted(k for k, v in b_table.items() if v < 0)
    nonfull_keys = sorted(k for k in b_table if not full_table[k])
    nonfull_dist = Counter(b_table[k] for k in nonfull_keys)
    full_dist = Counter(b_table[k] for k in b_table if full_table[k])
    split_min = min(split_table.values())
    split_negs = sorted(k for k, v in split_table.items() if v < 0)
    all_agree = len(disagree) == 0

    ref_dist = {0: 847, 2: 2, 4: 17, 6: 2, 8: 9}
    ref_match = (min_b == 0) and (dict(dist) == ref_dist)

    # 4) 落盘
    here = os.path.dirname(os.path.abspath(__file__))
    root = os.path.dirname(here)
    if root not in sys.path:
        sys.path.insert(0, root)
    try:
        from decycling.paths import out as _out
        out_path = _out("finiten", "r1434_indep_abstract.json")
        out_note = "decycling.paths -> decycling_results/finiten/"
    except Exception as exc:  # pragma: no cover
        out_path = os.path.join(here, "r1434_indep_abstract.json")
        out_note = "research/ fallback (%r)" % (exc,)

    elapsed = time.time() - t_start
    data = {
        "script": "research/r1434_indep_abstract_check.py",
        "generated_at": time.strftime("%Y-%m-%d %H:%M:%S"),
        "python_version": sys.version.split()[0],
        "output_note": out_note,
        "definitions_source": "随机图去环数.md §1.5.9 R1370–R1371 与 §9.6.2 (xlix)–(liii)",
        "independence": {
            "imports_r1430_r1431": False,
            "witness_styles": list(STYLES),
            "abstract_blocks_method": True,
            "partition_enumeration": "RGS (restricted growth strings), Bell(7)=877",
        },
        "label_order": list(LABELS),
        "n_partitions": len(rgs_list),
        "hand_anchors": anchors,
        "min_B": min_b,
        "distribution": {str(k): v for k, v in sorted(dist.items())},
        "n_negative": len(negatives),
        "negative_examples": negatives,
        "all_methods_agree": all_agree,
        "n_disagree": len(disagree),
        "disagree_examples": disagree[:20],
        "reference_r1430": {"min": 0, "distribution": {str(k): v for k, v in ref_dist.items()}},
        "match_r1430_min_dist": ref_match,
        "match_r1431_style": {
            "description": "r1431: 抽象值 vs 具体见证/census 877/877 全等；"
                           "本脚本对应物 = 抽象块实现 vs 五种具体见证构造（六路）全等",
            "agreement": all_agree,
            "n_match": len(rgs_list) - len({d['pi'] for d in disagree}),
        },
        "nonfull_domain": {
            "definition": "S∪{s1,s2} 非森林；此时整块胞不可能，仅两个分裂胞 (s1,s2)/(s2,s1)",
            "n_nonfull": len(nonfull_keys),
            "B_distribution": {str(k): v for k, v in sorted(nonfull_dist.items())},
            "min_B": min(b_table[k] for k in nonfull_keys) if nonfull_keys else None,
            "n_negative": sum(1 for k in nonfull_keys if b_table[k] < 0),
            "keys": nonfull_keys,
        },
        "full_domain": {
            "n_full": len(rgs_list) - len(nonfull_keys),
            "B_distribution": {str(k): v for k, v in sorted(full_dist.items())},
        },
        "split_checks": {
            "min_B_split": split_min,
            "n_negative_B_split": len(split_negs),
            "negative_examples": split_negs[:20],
            "B_full_equals_B_split_on_nonfull": all(
                split_table[k] == b_table[k] for k in nonfull_keys
            ),
        },
        "per_style_min": {st: min(per_style[st].values()) for st in STYLES},
        "per_style_distribution": {
            st: {str(k): v for k, v in sorted(Counter(per_style[st].values()).items())}
            for st in STYLES
        },
        "positive_B_detail": pos_detail,
        "B_by_partition_rgs": b_table,
    }

    with open(out_path, "w", encoding="utf-8") as fh:
        json.dump(data, fh, ensure_ascii=False, indent=1, sort_keys=False)

    # 5) 报告
    print("=" * 74)
    print("r1434 独立复核（自实现；未 import r1430/r1431）")
    print("-" * 74)
    print("手算锚点 (4/4):", "OK" if len(anchors) == 4 else "FAIL")
    print("划分总数 (Bell(7)) :", len(rgs_list))
    print("min B              :", min_b)
    print("B 分布             :", dict(sorted(dist.items())))
    print("负例个数           :", len(negatives), negatives[:10])
    print("六路实现一致       :", all_agree, "(不一致条目:", len(disagree), ")")
    print("对照 r1430(min/dist):", "MATCH" if ref_match else "MISMATCH")
    print("对照 r1431(877/877) :", "MATCH" if all_agree else "MISMATCH")
    print("full 域   : n=%d, dist=%s" % (len(rgs_list) - len(nonfull_keys),
                                         dict(sorted(full_dist.items()))))
    print("nonfull 域: n=%d, dist=%s, min=%s" % (
        len(nonfull_keys),
        dict(sorted(nonfull_dist.items())),
        min(b_table[k] for k in nonfull_keys) if nonfull_keys else None))
    print("B_split 全局: min=%d, 负例=%d, nonfull 上与 B 恒等: %s" % (
        split_min, len(split_negs),
        all(split_table[k] == b_table[k] for k in nonfull_keys)))
    print("输出文件           :", out_path)
    print("耗时               : %.2fs" % elapsed)
    print("=" * 74)


if __name__ == "__main__":
    main()
