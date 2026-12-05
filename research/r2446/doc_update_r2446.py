# -*- coding: utf-8 -*-
"""R2446 文档更新."""
import io
import os
import shutil

DOC = r"d:\Users\15272\Desktop\AI4MATH\随机图去环数.md"
BAK = r"d:\Users\15272\Desktop\AI4MATH\logs\backups\decycling_20261121_pre-R2446.md"
src = io.open(DOC, "r", encoding="utf-8", newline="").read()
n0 = src.count("\n") + (0 if src.endswith("\n") else 1)
b0 = len(src.encode("utf-8"))
os.makedirs(os.path.dirname(BAK), exist_ok=True)
shutil.copy2(DOC, BAK)
assert os.path.exists(BAK)

anchor = "exact=$(\\Delta\\text{行},\\Delta B)=(+10,+2792)$"
assert src.count(anchor) == 1

R = r"""[R2446-A]
object=两条分级加强的 no-go（$(\vert F\vert,\vert K\vert)$ 双分级与全多元）与 $T_{\rm c}$ 的低壳闭式；状态 PROVED 加 COMPUTATIONALLY_VERIFIED 加 FALSE
exact=(i) 对象：$B=z(G-e)^{\top}\Phi z(G/e)$ 按两副本各自边数分级记 $B_{i,j}$（$[t^k]B=\sum_{i+j=k}B_{i,j}$），按边变量全多元分级记 $B^{\rm multi}$。
exact=(ii) no-go 甲（PROVED-显式见证）：$B_{i,j}\ge0$ 假。$G=K_4$、$e=(0,3)$、终端 $(0,1,2)$：$u=z(G-e)$ 的 $t^0$ 部分只有 $n_0=1$，$v=z(G/e)$ 的 $t^2$ 部分只有 $e_2=8$，故 $B_{0,2}=\Phi_{ne}\cdot1\cdot8=-8<0$。故按 $(\vert F\vert,\vert K\vert)$ 双分级的逐格非负不成立，"先把两副本按边数分开再逐格证"整族排除。
exact=(iii) no-go 乙（PROVED-显式见证）：$B^{\rm multi}\succeq0$ 假。同图上取 $F=\varnothing$（类 $n$）与 $K$ 为收缩图的生成树（类 $e$；收缩图为多重图 $(0,1)^2,(0,2)^2,(1,2)$，$K=\{(0,1),(0,2),(1,2)\}$ 合法），该森林对的单项系数为 $\Phi_{ne}=-1<0$；故 R2333-A 的"边级多元环消去伪相消"技术在 (DC) 上不可移植。
exact=(iv) 结构性结论：(DC) 的正性严格是"总次数对角"现象——两副本必须先按 $\vert F\vert+\vert K\vert$ 合并才能相消，任何保留两副本分离分级的加强都不成立；这解释了壳 $0/1/2$ 为何只能走 R2443-A／R2445-A 的闭式吸收路线，而不能逐单项非负。
exact=(v) 正面副产品（PROVED）：$T_{\rm c}$ 的低壳闭式 $[t^1]T_{\rm c}=\mathrm{mult}(uw)$、$[t^2]T_{\rm c}=P_2+c_1^2+2c_1n_1$（$P_2=\sum_{z\notin\{u,v,w\}}\mathrm{mult}(uz)\mathrm{mult}(zw)$），右端显式非负；即 $\mathcal K$ 的壳 $0$（恒 $0$）、$1$、$2$ 与顶壳（R2166-A(iii) 的 $\tau^2TI^2$）均有显号闭式，残余严格落在中间壳 $3\le k\le 2n-5$。
exact=(vi) 门（COMPUTATIONALLY_VERIFIED）：低壳闭式在 303 图（含多条多重边族与 $K_4,K_{3,3}$）零失配；两条分级见证为精确整数（$-8$ 与 $-1$）。脚本 research/r2446/shellQ_graded.py 与 decycling_results/finiten/r2446_shellQ_graded.json。
exact=(vii) 适用与残余：(ii)(iii) 只否证两条加强路线，不否证 (DC) 本身；$B\succeq0$ 一般情形未证，$\mathcal K$／$(L)$／P1a 未证。
exact=$(\Delta\text{行},\Delta B)=(+%d,+%d)$"""
src = src.replace(anchor, anchor + "\n" + R % (0, 0), 1)

old = "exact=最新 R = R2445-A。"
assert src.count(old) == 1
src = src.replace(old, "exact=最新 R = R2446-A。", 1)

old2 = """exact=下一动作：① 攻壳 $k\\ge3$（壳 $0/1/2$ 已由 R2445-A 逐型吸收全部闭合，障碍起点后移）；"""
new2 = """exact=下一动作：① 攻壳 $k\\ge3$，且只能用总次数分级（R2446-A(ii)(iii) 已否证两副本分离分级与全多元分级）；"""
assert src.count(old2) == 1
src = src.replace(old2, new2, 1)

old3 = "exact=已证／已否：R2445-A 使 (DC) 的壳 $0/1/2$ 对定义域内一切边闭合"
new3 = "exact=已证／已否：R2446-A 否证两条分级加强（显式见证 $-8$、$-1$）并给 $T_{\\rm c}$ 低壳闭式 $[t^1]T_{\\rm c}=\\mathrm{mult}(uw)$、$[t^2]T_{\\rm c}=P_2+c_1^2+2c_1n_1$；R2445-A 使 (DC) 的壳 $0/1/2$ 对定义域内一切边闭合"
assert src.count(old3) == 1
src = src.replace(old3, new3, 1)

q = "exact=队首（R2445-A 后）："
i = src.find(q)
assert i >= 0 and src.count(q) == 1
j = src.find("\n", i)
newq = ("exact=队首（R2446-A 后）：① 攻 (DC) 的壳 $k\\ge3$——只允许按总次数分级（分离分级与全多元分级已被 R2446-A(ii)(iii) 以显式见证 $-8$、$-1$ 否证）；"
        "② 在含三终端的 2-连通块上证 (DC) 两副本比较；③ 算 $\\Delta_{\\rm top}(7)$、证 $\\delta_{\\rm H}=o(n/\\log n)$；④ GAP-4／GAP-2 与三个未构造构件。"
        "禁止再用 $h$-向量非负性、单负块、ULC、低阶幂和加纯约束族、固定划分跨边单调性、coalescent 五类逐项非负、"
        "把 $s_0$ 当 $s_{\\min}$ 定标、按 $T_{\\rm c}$ 零点分类缩减 (DC) 定义域（R2442-A(iii)）。")
src = src[:i] + newq + src[j:]

n1 = src.count("\n") + (0 if src.endswith("\n") else 1)
b1 = len(src.encode("utf-8"))
dl, db = n1 - n0, b1 - b0
src = src.replace("exact=$(\\Delta\\text{行},\\Delta B)=(+0,+0)$",
                  "exact=$(\\Delta\\text{行},\\Delta B)=(+%d,+%d)$" % (dl, db), 1)
with io.open(DOC, "w", encoding="utf-8", newline="\n") as f:
    f.write(src)
txt = io.open(DOC, "r", encoding="utf-8", newline="").read()
assert "\r" not in txt and "\t" not in txt and "\u007c" not in txt
assert txt.count("$") % 2 == 0
print("delta_lines", dl, "delta_bytes", db, "total_lines", txt.count("\n") + 1)
