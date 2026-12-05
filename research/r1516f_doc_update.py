# -*- coding: utf-8 -*-
"""R1516-C addendum: component-sum invariant + extremal-layer structure."""
import os, io, datetime, shutil

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DOC = os.path.join(ROOT, "随机图去环数.md")
BAK = os.path.join(ROOT, "logs", "backups")
stamp = datetime.datetime.now().strftime("%Y%m%d_%H%M%S")

doc = io.open(DOC, "r", encoding="utf-8").read()
orig = doc
shutil.copyfile(DOC, os.path.join(BAK, "随机图去环数_%s.md" % stamp))

BLOCK = """**R1516-C（分量和不变式与极值层结构；PROVED）**：对任意合法二染色（$A,B$ 均为森林），$|A|=n-c(A)$、$|B|=n-c(B)$，故 $c(A)+c(B)=2n-m$ **与染色无关**（精确恒等式）。推论：(i) $m\\ge2n-3$ 时一切染色 $c(A)+c(B)\\le3$，而所有 $\\eta\\ne0$ 的类最小分量和 $=4$（$(S,I)$：$3+1$；$(T_1,T_2),(P,T_1),(P,T_2),(P,P)$：$2+2$）$\\Longrightarrow$ 类全空、$S\\equiv0$（R1500-A 的一行证明）；(ii) $m=2n-4$ 时每个染色分量和恰 $=4$，非零类只余 $(S,I)$（分量型 $(3,1)$）与四负类（型 $(2,2)$）$\\Longrightarrow$ $S=-(c_{PS}+c_{PP})$，且 $\\Delta=c_{SI}-c_{T1T2}-c_{PT1}-c_{PT2}$ 是「$(3,1)$ 层 vs $(2,2)$ 层」的**层计数相消**（GAP-60 的新坐标：不必是边级双射，可为层计数恒等式）。实例（$1207$ 个图-三元组）上 $c(A)+c(B)=2n-m$ 零失配。｜PROVED｜`research/r1516d_rank.py`

"""
anchor = "**审稿结论（R1515 里程碑，增量）**"
assert doc.count(anchor) == 1
i = doc.index(anchor)
doc = doc[:i] + BLOCK + doc[i:]

# extend R1516 appendix row
old = "| R1516 | (a) 单边翻转注入族 no-go（bad$\\to$SI 与 SI$\\to$五负类；$154$ 实例 $69$ 无邻接；四规则命中率 $16/111/56/52$ 于 $312$）；(b) 桶级线性证书唯一性 no-go（$15$ 桶 $1207$ 实例秩 $15$、零空间 $0$）$\\Longrightarrow$ 仅非线性/非单调论证可行 | `COMPUTATIONALLY_VERIFIED` $+$ PROVED |"
new = "| R1516 | (a) 单边翻转注入族 no-go（bad$\\to$SI 与 SI$\\to$五负类；$154$ 实例 $69$ 无邻接；四规则命中率 $16/111/56/52$ 于 $312$）；(b) 桶级线性证书唯一性 no-go（$15$ 桶 $1207$ 实例秩 $15$、零空间 $0$）；(c) 分量和不变式 $c(A)+c(B)=2n-m$（与染色无关）$\\Longrightarrow$ $m\\ge2n-3$ 时 $S\\equiv0$；$m=2n-4$ 时非零类只剩型 $(3,1)$ 与 $(2,2)$（层计数相消） | `COMPUTATIONALLY_VERIFIED` $+$ PROVED |"
assert doc.count(old) == 1
doc = doc.replace(old, new, 1)

# note in GAP-60 row
old60 = "；$6165$ 图秩刚性（R1509-B）+ $670$ 判决支持；scanner 复核 $102555$ 行零失配（R1512-B） |"
new60 = "；$6165$ 图秩刚性（R1509-B）+ $670$ 判决支持；scanner 复核 $102555$ 行零失配（R1512-B）；R1516-C 给出新坐标「$(3,1)$ 层 vs $(2,2)$ 层」层计数恒等式 |"
assert doc.count(old60) == 1
doc = doc.replace(old60, new60, 1)

tmp = DOC + ".tmp_r1516f"
io.open(tmp, "w", encoding="utf-8", newline="\n").write(doc)
os.replace(tmp, DOC)
print("DOC", (orig.count("\n"), len(orig.encode("utf-8"))), "->", (doc.count("\n"), len(doc.encode("utf-8"))))