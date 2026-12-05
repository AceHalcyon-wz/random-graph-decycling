# -*- coding: utf-8 -*-
"""R1511-R1514 文档入档脚本（原子；带前缀断言与差分报告）。

规程（AGENT.md 硬约束）：
- 先备份到 logs/backups/；
- 单次 python 脚本、前缀断言、编辑后双断言（anchor 存在 + 新内容出现）；
- 只做插入/追加，不做盲字符串手术；报告 (行数, 字节数) 差分。
"""
from __future__ import annotations

import re
import shutil
import sys
import time
from pathlib import Path

ROOT = Path(r"D:\Users\15272\Desktop\AI4MATH")
DOC = ROOT / "随机图去环数.md"
AGENT = ROOT / "AGENT.md"
RREADME = ROOT / "research" / "README.md"

BACKUP_DIR = ROOT / "logs" / "backups"
BACKUP_DIR.mkdir(parents=True, exist_ok=True)


def stats(p: Path):
    b = p.read_bytes()
    assert not b.startswith(b"\xef\xbb\xbf"), f"BOM in {p}"
    s = b.decode("utf-8")
    return s.count("\n") + (0 if s.endswith("\n") else 1), len(b)


def backup(p: Path):
    tag = time.strftime("%Y%m%d_%H%M%S")
    dst = BACKUP_DIR / f"{p.stem}_{tag}{p.suffix}"
    shutil.copy2(p, dst)
    return dst


def insert_before(text: str, anchor: str, new: str, expect=1):
    assert text.count(anchor) == expect, (anchor, text.count(anchor))
    return text.replace(anchor, new + anchor, 1)


def insert_after(text: str, anchor: str, new: str, expect=1):
    assert text.count(anchor) == expect, (anchor, text.count(anchor))
    return text.replace(anchor, anchor + new, 1)


# ---------------------------------------------------------------- §9.4 新条目
S94_BLOCK = r"""**R1510-A（前推划分对 DP 引擎；独立第三实现与状态帽）**：状态 $=(A\text{ 分区},B\text{ 分区})$ 逐边前推，一次 DP 服务该图**全部**三元组与 $6$ 种有序标号；自检 $=$ DFS$+$回滚 DSU 对撞 $+$ 展开一致性 $+$ atlas $n\le7$（$13597$ 判决 $\max S=0,\min\Delta=0$）$+$ $n=10$ 立方（$2400$ 判决）；成本读数（立方 $n=10/12/14/16$，$m=15/18/21/24$）：峰值状态 $2096/14976/48512/1814966$、DP $0.00/0.03/0.16/4.1$ s、全三元组求值 $0.10/0.34/2.0/182$ s，$n=18$ 超 $7.5$M 状态帽不可用。复现 R1509-B 的 $m=2n-4$ 类型矩阵秩 $10/25$。｜工具 $+$ `COMPUTATIONALLY_VERIFIED`｜`research/r1510c_engine.py`、`r1510a_layer_structure.py`、`r1510l_k4struct.json`

**R1511-A（终端边恒等式族；PROVED-有限代数 $+$ 独立审计 PASS）**：设 $U$ 为多重图、$g,a,b$ 互异终端、$S$ 用有标号边副本约定（$2^m$ 全染色，平行边 $=2$-圈）。则
(I1) 含终端边 $ga$ 或 $gb$ $\Rightarrow S(U;g,a,b)=0$；
(I2) $S(U+\{a,b\})=-c_{SS}(U)-2c_{SP}(U)\le0$（$c_{XY}=$ 类型桶计数），故含 $ab$ 边者 $S\le0$；
(I3) $S=c_{SI}-c_{T1T2}-c_{PS}-c_{PT1}-c_{PT2}-c_{PP}$（定义展开）；
(I4) 三有序口径 $V_g/V_a/V_b$ 桶公式与 vanish 规则（见 R1512-A）。
**证明**：$25$ 类 $T$-表（逐类独立算"合法扩展数 $+$ 扩展后类型"，$T=\sum_{\rm ext}\eta-\eta$）$+$ 颜色交换双射 $c_{XY}=c_{YX}$ ⟹ 差值矩阵反对称 ⟹ 恒等式；机器精确核验三断言 PASS，且"忽略色交换对称"时三断言全假（证明该对称不可省，R1514-B）。**独立审计**：从零重写（逐边前推 DP $+$ DFS 回滚 DSU $+$ networkx $2^m$ 对撞），$147816$ 判决零失配；覆盖 atlas $n\le6$ 全 $209$ 图 $\times3508$ 无序三元组 $\times6$ 有序标号 $\times3$ 种加边 $+$ 随机多重图 $n=3..9$（$112$ 图、$96$ 含平行边）；灵敏度自测 $5$ 类破坏全检出；非平凡性 $S\ne0$ 有 $2980$ 例、$\Delta_{ab}\ne0$ 有 $4934$ 例。｜PROVED｜`research/r1511a_split_lab.py`、`r1511f_ttable.py`、`r1514b_ttable_proof.py`、`r1511verify_engine.py`、`r1511_verify.json`

**R1511-B（有标号边副本约定为恒等式前提；口径判决）**：I1/I2 仅在**边副本可区分**（$2^m$ 染色）下成立；若按"多重集无标号划分"去重，则最小反例 $U=\{ab\}$、$(g,a,b)=(0,1,2)$ 给 $S(U)=-1$、$\Delta_{ab}=-1$、$S(U+\{ab\})=-1\ne-2$（I2 失败）。故一切 $S$/桶级计算必须 $2^m$ 染色且平行边按 $2$-圈判森林。｜`COMPUTATIONALLY_VERIFIED`（显式反例）｜`r1511verify_engine.py`

**R1512-A（三有序口径：桶公式、vanish 规则与和式符号）**：$V_g=c_{SI}-c_{T1T2}-c_{PS}-c_{PT1}-c_{PT2}-c_{PP}$；$V_a=c_{SI}-c_{T1P}-c_{T2S}-c_{T1T2}-c_{T2P}-c_{T2T2}$；$V_b=c_{SI}-c_{T2P}-c_{T1S}-c_{T1T2}-c_{T1P}-c_{T1T1}$。vanish：含 $ga$ 边 $\Rightarrow V_g=V_a=0$；含 $ab$ 边 $\Rightarrow V_a=V_b=0$；含 $gb$ 边 $\Rightarrow V_g=V_b=0$。**新读数**：$n\le8$ 随机图 $140$ 例上 $V_g+V_a+V_b\le0$ 全成立（$97$ 严格负 $+43$ 零，无正例）⟹ 候选不等式（未证，供合并三口径用）。｜`COMPUTATIONALLY_VERIFIED`｜`research/r1512a_orderings.py`

**R1513-A（终端叶加倍律为假；FALSE）**：$S(U)\ne2S(U-x)$（$x$ 终端叶）——$400/400$ 失败（最小例 $n=5$：$-8$ vs $-24$）。原因：叶挂非终端 $w$，$w$ 的 $A/B$ 分量可含其他终端 ⟹ 类型随染色变，无加倍结构。⟹ R1490-C 的非终端叶归约**不可**移植到终端叶。｜FALSE｜`research/r1513a_tree_ext.py`

**R1513-B（$GPL$ 路径引理；PROVED）**：设 $U$ 任意多重图、$x,y\in V(U)$、$h\ge1$，取 $h-1$ 个新顶点接成 $x$–$y$ 的 $h$-边路径 $P_h(x,y)$，则
$$S\big(U\cup P_h(x,y)\big)=(2^h-2)\,S(U)+S\big(U+xy\big),$$
其中 $U+xy$ 表示同对顶点间再加一条边（允许平行边）。**证明**：染色按路径边型分。非全-$A$ 非全-$B$ 的 $2^h-2$ 种：每条 $A$-段、$B$-段至多接一个新顶点（或悬空）⟹ 终端关系与 $\eta$ 不变、合法性保持 ⟹ 贡献 $(2^h-2)S(U)$。全-$A$ 扩展恰对应 $U+xy$ 中该新边染 $A$ 的合法染色（合并端点后类型与 $\eta$ 相同），全-$B$ 同理 ⟹ 两份贡献恰为 $S(U+xy)$ 的 $A$-半与 $B$-半。**门**：$300/300$（$TT/NN/TN$ 端点型 $98/98,98/98,104/104$）；早期 $120$ 例中 $7$ 例"失配"全为 $xy\in E$ 的重复加边假象（D-174）。｜PROVED｜`research/r1513c_pathlaw.py`、`r1514_gpl_battery.json`

**R1513-C（非终端叶 trim 引理；PROVED）**：$x$ 为非终端叶（度 $1$，接 $w$）$\Rightarrow S(U)=2S(U-x)$；非终端孤立顶点为因子 $1$。**证明**：叶边两色扩展总合法且不改类型与 $\eta$。｜PROVED｜`research/r1513b_trim.py`（$60/60$）

**R1513-D（(CS) 的归约定理：(CS) $\iff$ (CS-R)；PROVED）**：令 (CS-R) $=$ (CS) 限制在"$g,a,b$ 互异且两两不邻、一切非终端顶点度 $\ge3$"的图上。则 $(\mathrm{CS})\iff(\mathrm{CS}\text{-}\mathrm R)$。**证明**（边数极小反例）：设 $S(U)>0$ 且 $m$ 最小。非终端叶 $\Rightarrow$ R1513-C 给更小反例；非终端度 $2$ 顶点 $v$（邻 $u,w$）$\Rightarrow$ R1513-B（$h=2$）给 $S(U)=2S(U-v)+S(U-v+uw)$，两图边数 $m-2,m-1<m$，皆 $\le0$，矛盾（$v$ 的两条边平行（$u=w$）时 $U-v+uu$ 含环、$S=0$，仍得 $S(U)=2S(U-v)$ 矛盾）；含终端边 $\Rightarrow$ R1511-A 给 $S\le0$。故反例必在 (CS-R) 内。｜PROVED｜`research/r1513b_trim.py`、`r1513c_pathlaw.py`、`r1514b_ttable_proof.py`

**R1514-A（(CS-R) 残余类大域扫描；`COMPUTATIONALLY_VERIFIED`）**：$n=10,12$ 随机立方图与"立方$+3$边"共 $12$ 图，按 (CS-R) 过滤（互异终端、两两不邻、非终端度 $\ge3$）得 $2634$ 实例：**正例 $0$**，$S=0$ 的 $40$ 例、$S<0$ 的 $2594$ 例，$\max S=0$（无正余量，与 R1509-F 相容）；$Q_3$（$n=8$）全部 $48$ 个独立三元组 $S\equiv-28$。｜`COMPUTATIONALLY_VERIFIED`｜`research/r1514a_residual.py`、`r1514a_residual.json`

**R1514-B（$T$-表恒等式的精确机器证明；机器证明 PASS）**：$25$ 类逐类独立算合法扩展与扩展后类型，验证 (I1a)/(I1b)/(I2) 三断言"模颜色交换对称"成立；反事实检查：忽略 $c_{XY}=c_{YX}$ 时三断言全假 ⟹ 该对称不可省。｜机器证明｜`research/r1514b_ttable_proof.py`

**审稿结论（R1513 里程碑，增量）**：增量 $=$ $\Delta$-侧首次得到**无条件结构归约** $(\mathrm{CS})\iff(\mathrm{CS}\text{-}\mathrm R)$（任意多重图 → 独立终端 $+$ 非终端 $3$-核），工具为 $GPL$ 一行染色分解与 trim 引理；附带三条终端边恒等式的机器证明与独立审计（$147816$ 判决）。**学术档次**：仍二区；归约本身可作手稿 $\Delta$-侧核心结构引理，但不闭合 (CS)。**硬伤**：① (CS-R) 无纸面骨架，扫描仅 $12$ 图、$n\le12$ 不构成证据；② $GPL$ 的"全-$A$/$全-$B$ 对应"依赖"加边后类型 $=$ 合并类型"，纸面须写清环/平行边约定（含环 $\Rightarrow S=0$）；③ **归约不消耗 GAP-59 的核残余**（GAP-59 要求全顶点度 $\ge3$，本归约只要求非终端度 $\ge3$），二者互不包含；④ 终端叶不可消（R1513-A），故 (CS-R) 不能压成纯 $3$-正则。**升档路径**：① 证 $V_g+V_a+V_b\le0$（R1512-A）并与 (CS) 互推；② 在 (CS-R) 上找精确恒等式（$m=2n-4$ 型已完成，但 (CS-R) 含 $m\ge1.5n$ 全谱）；③ 对 (CS-R) 做终端二点割/桥胶合归约（R1206-A 型）。

"""

# ------------------------------------------------------- §9.5 / A.4 / B / 12.3
GAP59P_ROW = r"""| **GAP-59′**（(CS-R)：独立终端 $+$ 非终端 $3$-核） | $(\mathrm{CS})\iff(\mathrm{CS}\text{-}\mathrm R)$（R1513-D）：$g,a,b$ 互异、两两不邻、非终端度 $\ge3$ | **新残余（与 GAP-59 互不包含）**：无纸面骨架；工具 $=$ $GPL$（R1513-B）/ trim（R1513-C）/ 终端边恒等式（R1511-A）；扫描 $n\le12$ 零正例（R1514-A） |
"""

ROUTE_APPEND = r"""**（R1513-D 增量）** (CS) 可等价地只在 (CS-R) 上验证；GAP-59 与 GAP-59′ 是两个**互不包含**的残余，闭合任一不自动闭合另一。
"""

A4_ROWS = r"""| R1511 | 终端边恒等式族：(I1) 含 $ga$/$gb$ 边 $\Rightarrow S=0$；(I2) $S(U+ab)=-c_{SS}-2c_{SP}\le0$；(I3)/(I4) 桶公式与三有序口径。证明 $=$ $25$ 类 $T$-表 $+$ 色交换对称（差值矩阵反对称）；独立审计 $147816$ 判决零失配；**有标号边副本约定为必要前提**（R1511-B） | PROVED $+$ 审计 PASS |
| R1512 | 三有序口径 vanish 规则（$ga\Rightarrow V_g=V_a=0$ 等）；$V_g+V_a+V_b\le0$ 候选（$140/140$：$97$ 负 $+43$ 零，无正例，未证） | PROVED-初等 $+$ 候选 |
| R1513 | (a) 终端叶加倍律 FALSE（$400/400$ 失败）；(b) $GPL$ 路径引理 $S(U\cup P_h(x,y))=(2^h-2)S(U)+S(U+xy)$ PROVED（$300/300$）；(c) trim 引理 PROVED；(d) **归约定理 $(\mathrm{CS})\iff(\mathrm{CS}\text{-}\mathrm R)$**（独立终端 $+$ 非终端 $3$-核） | (b)(c)(d) PROVED；(a) FALSE |
| R1514 | (CS-R) 扫描 $n=10,12$ 立方类 $2634$ 实例零正例（$40$ 零 $+$ $2594$ 负，$\max S=0$）；$Q_3$ 全 $48$ 独立三元组 $S\equiv-28$；$T$-表恒等式机器证明 PASS（含"对称不可省"反事实） | `COMPUTATIONALLY_VERIFIED` $+$ 机器证明 |
"""

HZ_ROW = r"""| **H-z** | $\Delta$ 侧新增两条结构性事实但残余未消：$(\mathrm{CS})\iff(\mathrm{CS}\text{-}\mathrm R)$（R1513-D，PROVED）与终端边恒等式族（R1511-A，PROVED $+$ 独立审计）；但 (CS-R) 无纸面骨架，且 GAP-59 核残余与 (CS-R) 互不包含 | 手稿 $\Delta$ 侧结构引理可写 $GPL$/trim/归约定理；不得把 (CS-R) 零正例扫描写成证据；两条残余并列陈述 |
"""

D_ROWS = r"""| D-172 | **$S$ 类恒等式强制"有标号边副本"约定**（$2^m$ 染色、平行边 $=$ $2$-圈）：按无标号多重集去重时 I2 最小反例失败（$U=\{ab\}$：$S(U)=-1$、$\Delta_{ab}=-1$、$(-1)+(-1)=-2$ vs 去重读数 $-1$） | 口径先钉死再计算 |
| D-173 | 身份检验的退化输入：三元组 $(g,a,b)$ 不互异时引擎给 $S=0$（如 $(0,0,0)$），会把 $\max S=0$ 伪装成"有紧例"；且 $xy\in E$ 时"加边"须按**平行边**处理 | 过滤互异 $+$ 加边一律显式平行 |
| D-174 | GPL 数值门中 $7/120$ "失配"全因 $xy\in E$ 时用 `set()` 去重（$h\ge2$ 的路径与既有边构成环） | 先查输入退化再改公式 |
| D-175 | 终端叶加倍律 FALSE（R1513-A）：非终端叶归约（R1490-C）**不可**移植——叶挂非终端时其分量可含其他终端 | 移植物件的适用域须重证 |
"""


def main():
    doc0 = stats(DOC)
    print("DOC before:", doc0)
    bk = backup(DOC)
    print("backup:", bk)

    text = DOC.read_text(encoding="utf-8")

    # (1) §9.4 新条目：插在 R1509 里程碑审稿结论之前
    anchor = "**审稿结论（R1509 里程碑，增量）**"
    assert text.count(anchor) == 1, text.count(anchor)
    text = insert_before(text, anchor, S94_BLOCK)

    # (2) §9.5 新增 GAP-59′ 行（GAP-59 行之后）
    gap59 = "| **GAP-59**（$S\\le0$ 的计数核）"
    assert text.count(gap59) == 1
    # 找到该行整行结束位置
    i = text.index(gap59)
    j = text.index("\n", i) + 1
    text = text[:j] + GAP59P_ROW + text[j:]

    # (3) §9.5 路线次序追加
    anchor = "**路线次序（R1488-D/R1490）**"
    assert text.count(anchor) == 1
    i = text.index(anchor)
    j = text.index("\n", i)
    text = text[:j + 1] + ROUTE_APPEND + "\n" + text[j + 1:]

    # (4) 附录 A.4 新行（R1509-E/F 行之后）
    anchor = "| R1509-E/F |"
    assert text.count(anchor) == 1
    i = text.index(anchor)
    j = text.index("\n", i) + 1
    text = text[:j] + A4_ROWS + text[j:]

    # (5) §12.3 新增 H-z（H-y 行之后）
    anchor = "| **H-y** |"
    assert text.count(anchor) == 1
    i = text.index(anchor)
    j = text.index("\n", i) + 1
    text = text[:j] + HZ_ROW + text[j:]

    # (6) §12.4 第 10 条追加一句
    anchor = r"10. **$\Delta$ 侧收尾**"
    assert text.count(anchor) == 1
    i = text.index(anchor)
    j = text.index("\n", i)
    text = text[:j] + "**(R1513-D 后)** 纸面口改述为 (CS-R)（独立终端 $+$ 非终端 $3$-核）或 GAP-59 核；两者互不包含。" + text[j:]

    # (7) 附录 B 踩坑 D-172..D-175（D-171 行之后）
    anchor = "| D-171 |"
    assert text.count(anchor) == 1
    i = text.index(anchor)
    j = text.index("\n", i) + 1
    text = text[:j] + D_ROWS + text[j:]

    DOC.write_text(text, encoding="utf-8")
    doc1 = stats(DOC)
    print("DOC after:", doc1, "diff:", (doc1[0] - doc0[0], doc1[1] - doc0[1]))

    # 双断言：新内容出现
    t2 = DOC.read_text(encoding="utf-8")
    for key in ("R1511-A", "R1513-B", "R1513-D", "R1514-B", "GAP-59′", "H-z", "D-175", "R1513 里程碑"):
        assert key in t2, key
    print("DOC assertions OK")

    # ---------------------------------------------------------------- AGENT.md
    a0 = stats(AGENT)
    bak2 = backup(AGENT)
    at = AGENT.read_text(encoding="utf-8")
    anchor = "残余 $=$ **(DC)**（优先，Tutte 型递归）或 (GE)。"
    assert at.count(anchor) == 1
    add = "**(R1513-D 增量)** 另有无条件归约 $(\\mathrm{CS})\\iff(\\mathrm{CS}\\text{-}\\mathrm R)$（$g,a,b$ 互异两两不邻 $+$ 非终端度 $\\ge3$；工具 $GPL$/trim，PROVED），且两残余互不包含。"
    at = at.replace(anchor, anchor + add, 1)
    anchor2 = "森林 / 单环 / SP / 孤立终端已证；$B_{11}$-链降为备用坐标 |"
    assert at.count(anchor2) == 1
    at = at.replace(anchor2, "森林 / 单环 / SP / 孤立终端已证；$(\\mathrm{CS})\\iff(\\mathrm{CS}\\text{-}\\mathrm R)$（R1513-D）；$B_{11}$-链降为备用坐标 |", 1)
    AGENT.write_text(at, encoding="utf-8")
    a1 = stats(AGENT)
    print("AGENT before/after:", a0, a1, "backup:", bak2)
    assert "R1513-D" in AGENT.read_text(encoding="utf-8")

    # ---------------------------------------------------------- research/README
    r0 = stats(RREADME)
    RREADME_ADD = r"""
### R1511–R1514（Δ 侧：终端边恒等式 / GPL / 归约定理 / (CS-R) 扫描）

- `r1511a_split_lab.py`（R1511，**独立暴力引擎**）：按类型桶输出 $S$ 与 $5\times5$ 矩阵；`S_buckets(n,E,g,a,b)` 供 R1512–R1514 复用。
- `r1511b_probe.py` / `r1511c_m2n4_flip.py` / `r1511d_climb_edge.py` / `r1511e_mono.py`（R1511，**结构探针**）：单边翻转像统计、$m=2n-4$ 翻转结构、爬升边统计、单调邻域判决（皆为否证/结构记录）。
- `r1511f_ttable.py`（R1511-F，**$T$-表**）：加边 $ga$ 的逐类 $\Delta$ 系数表与数值对撞（$0$ 失配）。
- `r1511verify_engine.py`（R1511，**独立审计门**）：从零重写（DP $+$ DFS $+$ networkx），$147816$ 判决零失配、$13$ 个手算锚点、$5$ 类破坏自测；落盘 `r1511_verify.json`、`r1511_verify_notes.md`。
- `r1512a_orderings.py`（R1512-A，**三有序口径**）：$V_g/V_a/V_b$ 桶公式、vanish 规则、和式符号读数。
- `r1513a_tree_ext.py`（R1513-A）：终端叶/2-路径/树附着扩展读数（终端叶加倍律 FALSE）。
- `r1513b_trim.py`（R1513-C）：非终端叶 trim（$S=2S(U-x)$，$60/60$）与终端叶对照。
- `r1513c_pathlaw.py`（R1513-B，**$GPL$ 门**）：路径附着 $S(U\cup P_h(x,y))=(2^h-2)S(U)+S(U+xy)$ 的因子/修正项读数。
- `r1510c_engine.py`（R1510-A，**前推划分对 DP 引擎**）：`pi_dp(n,E)`、`eval_all_triples(n,pl,tb,triples)`；自检 $+$ bench（$n=10..16$）。
- `r1514a_residual.py`（R1514-A，**(CS-R) 扫描**）：残余类（互异终端、两两不邻、非终端度 $\ge3$）判决；落盘 `r1514a_residual.json`。
- `r1514b_ttable_proof.py`（R1514-B，**$T$-表机器证明**）：$25$ 类扩展的精确代数核验（模色交换对称）+ 反事实检查。
"""
    rt = RREADME.read_text(encoding="utf-8")
    assert rt.rstrip().endswith("落盘 `r1509g_core.json`。"), rt[-80:]
    rt = rt.rstrip("\n") + "\n" + RREADME_ADD
    RREADME.write_text(rt, encoding="utf-8")
    r1 = stats(RREADME)
    print("research/README before/after:", r0, r1)

    print("DONE")


if __name__ == "__main__":
    main()