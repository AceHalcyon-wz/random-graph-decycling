# -*- coding: utf-8 -*-
"""R1516 doc addendum: single-flip injection no-go + bucket-level linear-certificate no-go."""
import os, io, datetime, shutil

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DOC = os.path.join(ROOT, "随机图去环数.md")
AGENT = os.path.join(ROOT, "AGENT.md")
RR = os.path.join(ROOT, "research", "README.md")
BAK = os.path.join(ROOT, "logs", "backups")
stamp = datetime.datetime.now().strftime("%Y%m%d_%H%M%S")

def load(p):
    return io.open(p, "r", encoding="utf-8").read()

def save_atomic(p, s):
    tmp = p + ".tmp_r1516e"
    io.open(tmp, "w", encoding="utf-8", newline="\n").write(s)
    os.replace(tmp, p)

doc = load(DOC); orig = doc
shutil.copyfile(DOC, os.path.join(BAK, "随机图去环数_%s.md" % stamp))

BLOCK = """**R1516-A（单边翻转注入族 no-go；`COMPUTATIONALLY_VERIFIED`）**：两条自然"单边翻转"注入均不成立。(i) bad $\\to$ (S,I)（移动 $A$-路径上终端边，规则 E1/E2：分别取 incident to 缺失终端 / 其伙伴）：$1197$ 个图-三元组上图象常非 (S,I)（如 $(S,T_2)$），该族不闭合；(ii) (S,I) $\\to$ 负类五元组（移动单条 $B$ 边）：$154$ 个终端无关实例中 $69$ 个**无任何**单边邻接（其中 $65$ 个存在"孤立" (S,I) 染色），四条规范选边规则命中率 $R_g=16/312$、$R_a=111/312$、$R_b=56/312$、$R_{ab}=52/312$。$\\Longrightarrow$ 一切"单边翻转 $+$ 规范选边"型注入/双射（含 Hall 匹配型论证）在 (CS-R) 域上原理上不可能；与 R1509-C 的非单调双射 no-go 同族但覆盖全域与五负类。｜`COMPUTATIONALLY_VERIFIED`｜`research/r1516a_delta_injection.py`、`r1516b_singleflip.py`、`r1516c_cs_matching.py`

**R1516-B（桶级线性证书唯一性 no-go；PROVED）**：以 $15$ 个颜色交换对称桶计数为坐标（$1207$ 个实例，$n\\le7$），列空间秩 $=15$、零空间维数 $0$ $\\Longrightarrow$ 任何在**全部图**上成立的桶级线性恒等式代表 $S$ 都唯一：$S=\\tfrac12c_{SI}-\\tfrac12c_{T1T2}-\\tfrac12(c_{SP}+c_{T1P}+c_{T2P})-c_{PP}$（对称坐标；$0$ 失配）。故 (CS) **不可能**由「桶级线性恒等式 $+$ 非负系数」证明（唯一表示含负系数）；一切证明必须动用桶计数的非线性约束（如 (CS′) 的非线性注入）或非单调双射/爬升（GAP-60/61）。｜PROVED（有限实例张成 $\\mathbb R^{15}$）｜`research/r1516d_rank.py`、`r1516d_rank.json`

"""
anchor = "**审稿结论（R1515 里程碑，增量）**"
assert doc.count(anchor) == 1
i = doc.index(anchor)
doc = doc[:i] + BLOCK + doc[i:]

ROW = "| R1516 | (a) 单边翻转注入族 no-go（bad$\\to$SI 与 SI$\\to$五负类；$154$ 实例 $69$ 无邻接；四规则命中率 $16/111/56/52$ 于 $312$）；(b) 桶级线性证书唯一性 no-go（$15$ 桶 $1207$ 实例秩 $15$、零空间 $0$）$\\Longrightarrow$ 仅非线性/非单调论证可行 | `COMPUTATIONALLY_VERIFIED` $+$ PROVED |\n"
anchor2 = "| R1515 | (a) 死枝乘法引理 $S(U)=S(U_2)F(U_1)$（割点粘贴、终端全在一侧）PROVED（$200/200$）；(b) 终端边桶级恒等式（$ga/gb$：$c_{PS}=c_{PP}=\\Delta=0$；$ab$：$c_{PS}=c_{SS}$、$c_{PP}=2c_{SP}$、$\\Delta=0$）PROVED $+$ $0$ 失配（$78864$ 判决）；(c) 猜想 (CS′)：$\\Delta\\ge0$ 且 $\\Delta\\le c_{PS}$ $\\Longrightarrow$ (CS)，$444765$ 判决零违例 | (a)(b) PROVED；(c) CONJECTURAL |\n"
assert doc.count(anchor2) == 1
doc = doc.replace(anchor2, anchor2 + ROW, 1)

save_atomic(DOC, doc)

rr = load(RR); orig_rr = rr
shutil.copyfile(RR, os.path.join(BAK, "research_README_%s.md" % stamp))
a = "- `r1512b_scan.py`（R1512-B，**(CS)/GAP-60 大域扫描**）：$657$ 图 / $365901$ 三元组判决 + $102555$ 行 GAP-60 复核；落盘 `r1512b_cs_scan.json`、`r1512b_notes.md`。\n"
ADD = ("- `r1516a_delta_injection.py`、`r1516b_singleflip.py`、`r1516c_cs_matching.py`（R1516-A，**单边翻转注入 no-go**）：bad$\\to$SI 与 SI$\\to$负类五元组的单边翻转/匹配判决。\n"
       "- `r1516d_rank.py`（R1516-B，**桶泛函秩**）：$15$ 个对称桶计数 $1207$ 实例秩 $15$、零空间 $0$（线性证书唯一性）；落盘 `r1516d_rank.json`。\n")
assert rr.count(a) == 1
rr = rr.replace(a, a + ADD, 1)
save_atomic(RR, rr)

ag = load(AGENT); orig_ag = ag
shutil.copyfile(AGENT, os.path.join(BAK, "AGENT_%s.md" % stamp))
a55 = "另有死枝乘法引理剪去无终端附着块（R1515-A）。"
assert ag.count(a55) == 1
ag = ag.replace(a55, a55 + " **（R1516 增量）** 单边翻转注入族（bad$\\to$SI、SI$\\to$五负类）与桶级线性非负证书均判死（R1516-A/B）$\\Longrightarrow$ 残余只剩非线性注入 / 非单调双射（GAP-60）/ 爬升选边（GAP-61）。", 1)
# route row line 98
a98 = "(CS′) 两条计数不等式（GAP-62）；死枝乘法引理（R1515-A）"
assert ag.count(a98) == 1
ag = ag.replace(a98, a98 + "；单边注入/线性证书判死（R1516）", 1)
save_atomic(AGENT, ag)

def st(s): return (s.count("\n"), len(s.encode("utf-8")))
print("DOC   ", st(orig), "->", st(doc))
print("README", st(orig_rr), "->", st(rr))
print("AGENT ", st(orig_ag), "->", st(ag))
print("OK")