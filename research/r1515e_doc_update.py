# -*- coding: utf-8 -*-
"""R1515 doc update: R1512-B / R1515-A,B,C + GAP-62 + H-aa + D-176,177 + appendix rows.

Writes: 随机图去环数.md, AGENT.md, research/README.md.  Atomic (tmp + replace), prefix asserts.
"""
import os, sys, shutil, datetime, io

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DOC = os.path.join(ROOT, "随机图去环数.md")
AGENT = os.path.join(ROOT, "AGENT.md")
RR = os.path.join(ROOT, "research", "README.md")
BAK = os.path.join(ROOT, "logs", "backups")
os.makedirs(BAK, exist_ok=True)
stamp = datetime.datetime.now().strftime("%Y%m%d_%H%M%S")

def load(p):
    with io.open(p, "r", encoding="utf-8") as f:
        return f.read()

def save_atomic(p, s):
    tmp = p + ".tmp_r1515e"
    with io.open(tmp, "w", encoding="utf-8", newline="\n") as f:
        f.write(s)
    os.replace(tmp, p)

def ins_before(s, anchor, block, name):
    n = s.count(anchor)
    assert n == 1, "%s: anchor count %d" % (name, n)
    i = s.index(anchor)
    return s[:i] + block + s[i:]

def ins_after(s, anchor, block, name):
    n = s.count(anchor)
    assert n == 1, "%s: anchor count %d" % (name, n)
    i = s.index(anchor) + len(anchor)
    return s[:i] + block + s[i:]

# ---------------- main doc ----------------
doc = load(DOC)
orig_doc = doc
shutil.copyfile(DOC, os.path.join(BAK, "随机图去环数_%s.md" % stamp))

S94 = """**R1512-B（(CS) 与 GAP-60 的大域判决；`COMPUTATIONALLY_VERIFIED`）**：$657$ 图 / $365901$ 条角色三元组判决（$n=9..14$、$m=n..2n-2$ 共 $63/63$ 格 $367$ 图；核区补充 $25$ 图；GAP-60 部分 $265$ 图 $n=8..12$ 多重图）。$S>0$ 计数 $0$，$\\max S=0$，且 $63/63$ 格均**达到** $S=0$（无一致正裕量，与 R1509-F 相容）；$a\\leftrightarrow b$ 对称 $6624$ 对零反例；最差 $S=-147660$（$n=14,m=21$ 立方类）。**GAP-60 复核**：$102555$ 行 $\\Delta\\equiv0$、$\\max|{\\rm mismatch}|=0$；$m=2n-4$ 上 $c_{PS}\\equiv0$、$S+c_{PP}\\equiv0$。**两条经验律**：(A) $\\Delta\\ge0$ 全域（${\\rm Def}<0$ 恒 $0$）；(B) $S+c_{PP}\\le0$（正例 $0$ / 零 $320029$ / 负 $45872$）$\\iff\\Delta\\le c_{PS}$。紧性重心 $=$ 核区 $r=8,9,10$（${\\rm Def}>0$ 比例 $0.3657$ vs 非核 $0.0654$；$\\max\\Delta=25120$ 且该例 $\\Delta=c_{PS}$；$r\\ge11$ 结构性 $\\Delta=0$）。**vacuous 陷阱**：$m\\ge2n-3$ 时 $S\\equiv0$（无 $(S,I)$ 染色，结构性 vacuous）；$n=12$ 四正则 $10$ 图 $m=24>2n-2$ 亦 vacuous——**不得作 (CS) 证据**（D-177）。F1/F2 单层双计数被否（跨 $A$ 块 $B$ 边数 $3..9$；翻转像命中 $4$ 目标型仅 $33.14\\%$）。｜`COMPUTATIONALLY_VERIFIED`｜`research/r1512b_scan.py`、`r1512b_cs_scan.json`、`r1512b_notes.md`

**R1515-A（死枝乘法引理；PROVED）**：设 $U=U_1\\cup U_2$、$U_1\\cap U_2=\\{v\\}$，终端 $g,a,b\\in V(U_2)$（$U_1$ 不含终端）。则每个桶 $c_{XY}(U)=c_{XY}(U_2)\\cdot F(U_1)$，其中 $F(U_1)$ 为 $U_1$ 的二森林染色总数；特别 $S(U)=S(U_2)\\,F(U_1)$。**证明**：合法二染色在块上独立分解，终端型只由 $U_2$ 侧决定。**推论**：终端全在一侧时任意大附着块可整体剪去而符号不变；(CS) 可只对"每个叶块含终端"的图证明。门 $200/200$。补充读数：终端分居两侧（割点共享）随机 $120$ 例 $S\\le0$ 全成立（无正例，未证）。｜PROVED｜`research/r1515a_cuts.py`

**R1515-B（终端边图的桶级恒等式；PROVED）**：$G=U+e$，$U$ 终端两两不邻。型映射（单边并入色类）：$f_{ga}:S\\mapsto T_1,T_1\\mapsto T_1,T_2\\mapsto I,P\\mapsto I,I\\mapsto I$（有效域 $\\{S,T_2,P\\}$）；$f_{gb}:S\\mapsto T_2,T_1\\mapsto I,T_2\\mapsto T_2,P\\mapsto I,I\\mapsto I$（有效域 $\\{S,T_1,P\\}$）；$g_{ab}:S\\mapsto P,T_1\\mapsto I,T_2\\mapsto I,P\\mapsto P,I\\mapsto I$（有效域 $\\{S,T_1,T_2\\}$）。则 (i) $e\\in\\{ga,gb\\}$：$c_{PS}(G)=c_{PP}(G)=\\Delta(G)=0$、$S(G)=0$；(ii) $e=ab$：$c_{PS}(G)=c_{SS}(U)$、$c_{PP}(G)=2c_{SP}(U)$、$\\Delta(G)=0$、$S(G)=-c_{SS}(U)-2c_{SP}(U)$。**证明**：逐染色枚举单边扩展（合法性只依赖当前色类的终端型且可逆）。机器核对 $78864$ 判决（$n\\le5$ 全简单图 $+$ $n=6$ 抽样，全有序三元组）$0$ 失配。**顺序相关性**：多边扩展时第二条边的有效域依赖第一条并入后的终端型，不能按"逐边独立域之积"处理（D-176）。｜PROVED｜`research/r1511f_ttable.py`、`r1515d_csprime.py`

**R1515-C（(CS′) 猜想：$\\Delta\\ge0$ 且 $\\Delta\\le c_{PS}$；两条独立大域零违例）**：记 $\\Delta:=c_{SI}-c_{T1T2}-c_{PT1}-c_{PT2}$（$=$ R1502-A 的 $\\Delta$）。恒等式 $S=\\Delta-c_{PS}-c_{PP}$（R1511-A/I3）。**猜想 (CS′)**：$\\Delta\\ge0$ 且 $\\Delta\\le c_{PS}$；则 $S\\le-c_{PP}\\le0$ $\\Longrightarrow$ (CS)。证据：本机 $78864$ 判决（$n\\le5$ 全 $+$ $n=6$ 抽样）零违例（$\\Delta$ 负例 $0$、$\\max(\\Delta-c_{PS})=0$）；scanner 独立 $365901$ 判决零违例（${\\rm Def}<0$ 恒 $0$；$S+c_{PP}$ 正例 $0$）。终端边图由 R1515-B 给 $\\Delta=c_{PS}=0$（(CS′) 在该域退化为等式）。残余域 $=$ (CS-R)。｜CONJECTURAL｜`research/r1515d_csprime.py`、`r1515c_csprime.json`、`r1512b_cs_scan.json`

**审稿结论（R1515 里程碑，增量）**：增量 $=$ (CS) 的残余被重新分解为 $S=\\Delta-c_{PS}-c_{PP}$，其中两条计数不等式（$\\Delta\\ge0$、$\\Delta\\le c_{PS}$）在 $444765$ 判决（$78864$ 本机 $+$ $365901$ scanner）零违例，且在终端边图上由 R1515-B 恒等变为**定理**；另有死枝乘法引理（R1515-A）把"终端全在一侧"的任意附着块消去。**学术档次**：仍二区；形态价值 $=$ 把"无结构校准"变成"一条恒等式 $+$ 两条计数不等式"，可作手稿 $\\Delta$-侧引理框架。**硬伤**：① (CS′) 无纸面证明，且 (CS-R) 域只测到 $n\\le14$，不得写成定理；② $\\Delta$ 的桶级定义依赖有标号边副本约定（R1511-B/D-172），纸面须钉死；③ 多边扩展的**顺序相关性**（D-176）使一切"逐边独立"论证失效；④ 紧例存在（$\\Delta=c_{PS}$、$S=-c_{PP}$）$\\Longrightarrow$ 不能用余量/扰动（与 R1509-F 一致）。**升档路径**：① 证 $\\Delta\\ge0$ 的注入（$(S,I)$ 染色 $\\to$ $(T_1,T_2)/(P,T_1)/(P,T_2)$ 类；候选：$B$ 的最小终端子树叶边移入 $A$）；② 证 $\\Delta\\le c_{PS}$（终端边情形已是定理；一般情形候选：同一注入的剩余落入 $c_{PS}$）；③ 用 $GPL$（R1513-B）把 (CS′) 归约到 (CS-R)。

"""
doc = ins_before(doc, "**审稿结论（R1513 里程碑，增量）**", S94, "S94")

GAP62 = """| **GAP-62**（(CS′) 两条计数不等式） | 证 $\\Delta:=c_{SI}-c_{T1T2}-c_{PT1}-c_{PT2}\\ge0$ 且 $\\Delta\\le c_{PS}$（$\\Longrightarrow$ (CS)，因 $S=\\Delta-c_{PS}-c_{PP}$，R1515-C） | $444765$ 判决零违例（$78864$ 本机 $+$ $365901$ scanner）；终端边图由 R1515-B 恒等（$\\Delta=c_{PS}=0$）；残余域 $=$ (CS-R)；无纸面骨架 |
"""
doc = ins_after(doc, "| **GAP-61**（爬升引理） | $\\forall U(m\\le2n-5)\\ \\exists e\\notin E:S(U+e)\\ge S(U)$ ⟹ (CS) 归约到 $m=2n-4$（R1509-E） | $8478$ 判决零违例；\"非终端边\"（$114$ 例失败）与\"非边平均\"（$1230$ 例失败）两版**均假** ⟹ 须结构性选边，当前无规则 |\n", GAP62, "GAP62")

ROUTE = "**（R1515-C 增量）** 残余可改攻两条计数不等式 (CS′)（$\\Delta\\ge0$、$\\Delta\\le c_{PS}$），它蕴含 (CS) 且在最难域（终端边图）为恒等；死枝引理（R1515-A）额外允许剪去无终端附着块。\n"
doc = ins_after(doc, "**（R1513-D 增量）** (CS) 可等价地只在 (CS-R) 上验证；GAP-59 与 GAP-59′ 是两个**互不包含**的残余，闭合任一不自动闭合另一。\n", ROUTE, "ROUTE")

HAA = """| **H-aa** | $\\Delta$ 侧新增分解 $S=\\Delta-c_{PS}-c_{PP}$ 与两条经验律 $\\Delta\\ge0$、$\\Delta\\le c_{PS}$（$444765$ 判决零违例，终端边图为恒等）$\\Longrightarrow$ (CS) 可退化为两条计数不等式；死枝乘法引理（R1515-A）消去无终端附着块；但均无纸面证明，残余域只测到 $n\\le14$ | 不得把 (CS′)/R1515-A 的数值门写成定理；手稿须声明顺序相关性（D-176）与有标号边副本约定；残余三条（GAP-59 / GAP-59′ / GAP-62）互不包含 |
"""
doc = ins_after(doc, "| **H-z** | $\\Delta$ 侧新增两条结构性事实但残余未消：$(\\mathrm{CS})\\iff(\\mathrm{CS}\\text{-}\\mathrm R)$（R1513-D，PROVED）与终端边恒等式族（R1511-A，PROVED $+$ 独立审计）；但 (CS-R) 无纸面骨架，且 GAP-59 核残余与 (CS-R) 互不包含 | 手稿 $\\Delta$ 侧结构引理可写 $GPL$/trim/归约定理；不得把 (CS-R) 零正例扫描写成证据；两条残余并列陈述 |\n", HAA, "HAA")

R1515ROW = """| R1515 | (a) 死枝乘法引理 $S(U)=S(U_2)F(U_1)$（割点粘贴、终端全在一侧）PROVED（$200/200$）；(b) 终端边桶级恒等式（$ga/gb$：$c_{PS}=c_{PP}=\\Delta=0$；$ab$：$c_{PS}=c_{SS}$、$c_{PP}=2c_{SP}$、$\\Delta=0$）PROVED $+$ $0$ 失配（$78864$ 判决）；(c) 猜想 (CS′)：$\\Delta\\ge0$ 且 $\\Delta\\le c_{PS}$ $\\Longrightarrow$ (CS)，$444765$ 判决零违例 | (a)(b) PROVED；(c) CONJECTURAL |
"""
doc = ins_after(doc, "| R1514 | (CS-R) 扫描 $n=10,12$ 立方类 $2634$ 实例零正例（$40$ 零 $+$ $2594$ 负，$\\max S=0$）；$Q_3$ 全 $48$ 独立三元组 $S\\equiv-28$；$T$-表恒等式机器证明 PASS（含\"对称不可省\"反事实） | `COMPUTATIONALLY_VERIFIED` $+$ 机器证明 |\n", R1515ROW, "R1515ROW")

PIT = """| D-176 | **多边扩展的有效性顺序相关**：两条边同并入一个色类时，第二条的合法性依赖第一条并入后的终端型（例：$B$ 已连 $a,b$ 时先加 $ga$ 再加 $gb$ 成圈）$\\Longrightarrow$ 联合有效域 $\\ne$ 逐边有效域之积 | 逐边独立假设禁用 |
| D-177 | **vacuous 判决陷阱**：$m\\ge2n-3$ 时 $S\\equiv0$（无 $(S,I)$ 染色）、$n=12$ 四正则 $m=24>2n-2$ 亦 vacuous——这些"零正例"不是证据 | 判据须先验"存在 $(S,I)$ 染色" |
"""
doc = ins_after(doc, "| D-175 | 终端叶加倍律 FALSE（R1513-A）：非终端叶归约（R1490-C）**不可**移植——叶挂非终端时其分量可含其他终端 | 移植物件的适用域须重证 |\n", PIT, "PIT")

# GAP-60 row: append scanner confirmation
old60 = "；$6165$ 图秩刚性（R1509-B）+ $670$ 判决支持 |"
new60 = "；$6165$ 图秩刚性（R1509-B）+ $670$ 判决支持；scanner 复核 $102555$ 行零失配（R1512-B） |"
assert doc.count(old60) == 1, "GAP60 anchor count %d" % doc.count(old60)
doc = doc.replace(old60, new60, 1)

# 12.4 item 10: append sentence
old10 = "**(R1513-D 后)** 纸面口改述为 (CS-R)（独立终端 $+$ 非终端 $3$-核）或 GAP-59 核；两者互不包含。"
new10 = old10 + " **(R1515-C 后)** 纸面口并列三条：GAP-60/61、GAP-59′ (CS-R)、GAP-62 (CS′)；三者互不包含。"
assert doc.count(old10) == 1, "12.4 anchor count %d" % doc.count(old10)
doc = doc.replace(old10, new10, 1)

save_atomic(DOC, doc)

# ---------------- research/README.md ----------------
rr = load(RR)
orig_rr = rr
shutil.copyfile(RR, os.path.join(BAK, "research_README_%s.md" % stamp))
anchor485 = "- `r1514b_ttable_proof.py`（R1514-B，**$T$-表机器证明**）：$25$ 类扩展的精确代数核验（模色交换对称）+ 反事实检查。\n"
ADD = ("- `r1515a_cuts.py`（R1515-A，**死枝乘法引理门**）：割点粘贴、终端单侧附着块读数（$S(U)=S(U_2)F(U_1)$ 门 $200/200$）；含跨侧读数（$120$ 例 $S\\le0$）。落盘 `r1515a_cuts.json`。\n"
       "- `r1515d_csprime.py`（R1515-B/C，**(CS′) 判决**）：全简单图 $n\\le5$ + $n=6$ 抽样、全有序三元组；$\\Delta\\ge0$、$\\Delta\\le c_{PS}$、桶恒等式核对；落盘 `r1515c_csprime.json`。\n"
       "- `r1512b_scan.py`（R1512-B，**(CS)/GAP-60 大域扫描**）：$657$ 图 / $365901$ 三元组判决 + $102555$ 行 GAP-60 复核；落盘 `r1512b_cs_scan.json`、`r1512b_notes.md`。\n")
rr = ins_after(rr, anchor485, ADD, "RRADD")
save_atomic(RR, rr)

# ---------------- AGENT.md ----------------
ag = load(AGENT)
orig_ag = ag
shutil.copyfile(AGENT, os.path.join(BAK, "AGENT_%s.md" % stamp))
a55 = "**(R1513-D 增量)** 另有无条件归约 $(\\mathrm{CS})\\iff(\\mathrm{CS}\\text{-}\\mathrm R)$（$g,a,b$ 互异两两不邻 $+$ 非终端度 $\\ge3$；工具 $GPL$/trim，PROVED），且两残余互不包含。"
assert ag.count(a55) == 1, "AGENT55 count %d" % ag.count(a55)
ag = ag.replace(a55, a55 + " **(R1515-C 增量)** (CS) 残余改攻两条计数不等式 $\\Delta\\ge0$、$\\Delta\\le c_{PS}$（$S=\\Delta-c_{PS}-c_{PP}$；$444765$ 判决零违例，终端边图为恒等；GAP-62），另有死枝乘法引理剪去无终端附着块（R1515-A）。", 1)
a98 = "森林 / 单环 / SP / 孤立终端已证；$(\\mathrm{CS})\\iff(\\mathrm{CS}\\text{-}\\mathrm R)$（R1513-D）；$B_{11}$-链降为备用坐标"
assert ag.count(a98) == 1, "AGENT98 count %d" % ag.count(a98)
ag = ag.replace(a98, "森林 / 单环 / SP / 孤立终端已证；$(\\mathrm{CS})\\iff(\\mathrm{CS}\\text{-}\\mathrm R)$（R1513-D）；(CS′) 两条计数不等式（GAP-62）；死枝乘法引理（R1515-A）；$B_{11}$-链降为备用坐标", 1)
save_atomic(AGENT, ag)

def stat(s):
    return (s.count("\n"), len(s.encode("utf-8")))
print("DOC    ", stat(orig_doc), "->", stat(doc))
print("README ", stat(orig_rr), "->", stat(rr))
print("AGENT  ", stat(orig_ag), "->", stat(ag))
print("OK")