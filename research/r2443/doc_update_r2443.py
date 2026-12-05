# -*- coding: utf-8 -*-
"""R2443 文档更新."""
import io
import os
import shutil

DOC = r"d:\Users\15272\Desktop\AI4MATH\随机图去环数.md"
BAK = r"d:\Users\15272\Desktop\AI4MATH\logs\backups\decycling_20261121_pre-R2443.md"
src = io.open(DOC, "r", encoding="utf-8", newline="").read()
n0 = src.count("\n") + (0 if src.endswith("\n") else 1)
b0 = len(src.encode("utf-8"))
os.makedirs(os.path.dirname(BAK), exist_ok=True)
shutil.copy2(DOC, BAK)
assert os.path.exists(BAK)

anchor = "exact=$(\\Delta\\text{行},\\Delta B)=(+11,+3223)$"
assert src.count(anchor) == 1

R = r"""[R2443-A]
object=(DC) 的 $t^2$ 壳精确闭式、终端无关切片上的三壳闭合与难点局部化；状态 PROVED 加 COMPUTATIONALLY_VERIFIED
exact=(i) 单图恒等式（PROVED，307 例零失配，含多重边）：对任一图 $X$ 与三终端记 $a_1=\mathrm{mult}(uv)$、$b_1=\mathrm{mult}(vw)$、$c_1=\mathrm{mult}(uw)$、$n_1=m-a_1-b_1-c_1$、$P_2=\sum_{z\notin\{u,v,w\}}\mathrm{mult}(uz)\mathrm{mult}(zw)$，则 $(c_2-e_2)+(a_1+c_1)(b_1+c_1)=P_2+c_1^2+c_1n_1$；机制是"$2$ 边连通三终端的森林恰为三条终端对边之二"，把 $c_2$ 拆成 $u$-$x$-$w$ 型路与"$uw$ 边加一条不接通 $v$ 的边"两类后逐项相消。
exact=(ii) $[t^2]B$ 闭式（PROVED，714 条边零失配）：$[t^2]B=uP+c_1^{u\,2}+c_1^un_1^u+vP+c_1^{v\,2}+c_1^vn_1^v+n_1^uc_1^v+n_1^vc_1^u-\Delta_a\Delta_b$，其中 $\Delta_a=(a_1+c_1)(G-e)-(a_1+c_1)(G/e)$、$\Delta_b=(b_1+c_1)(G-e)-(b_1+c_1)(G/e)$，$uP,vP$ 为 $G-e$ 与 $G/e$ 的 $P_2$。
exact=(iii) 修正项形状（PROVED）：$\Delta_a\Delta_b\succeq0$ 恒成立，且只由 $e$ 的非终端端点的边重数构成——$e=xy$（$x,y$ 均非终端）时 $\Delta_a=\Delta_b=0$；$e=ux$ 时 $\Delta_a\Delta_b=\mathrm{mult}(xv)\mathrm{mult}(xw)$；$e=vx$ 时为 $\mathrm{mult}(xu)\mathrm{mult}(xw)$；$e=wx$ 时为 $\mathrm{mult}(xu)(\mathrm{mult}(xv)+\mathrm{mult}(xu))$。
exact=(iv) 切片定理（PROVED）：$e$ 的两端点均不在 $\{u,w\}$ 时 $[t^2]B$ 是六个显式非负项之和；配 $[t^0]B=0$ 与 $[t^1]B\succeq0$（R2442-A(iv)），(DC) 在"边避开 $u,w$"的切片上三壳全过。
exact=(v) 局部化：故 (DC) 在壳 $2$ 上唯一需非显式补偿的位置是 $e$ 触终端（$e=ux$ 或 $wx$，即 $T$-$N$ 边）；与 (M) 的终端对边已由 R1862-A 精确闭合相对照，(DC) 的全部残余难度集中在 $T$-$N$ 边与壳 $k\ge3$。
exact=(vi) 门（COMPUTATIONALLY_VERIFIED）：单图恒等式 307 例（含两条多重边族）零失配；闭式 714 条边（$n\le7$ 随机加 $K_4,K_{3,3}$、$C_4$ 挂尾、三角挂共享点）零失配且 $[t^2]B$ 零负，其中"避开 $u,w$"的 163 条边零负。脚本 research/r2443/shell2_identity.py、shell2_closed.py 与 decycling_results/finiten/r2443_shell2_identity.json、r2443_shell2_closed.json。
exact=(vii) 适用与残余：$[t^2]B\succeq0$ 的 $T$-$N$ 边情形未证；$B\succeq0$ 一般情形未证，故 $\mathcal K$／$(L)$／P1a 未证。
exact=$(\Delta\text{行},\Delta B)=(+%d,+%d)$"""

src = src.replace(anchor, anchor + "\n" + R % (0, 0), 1)

old = "exact=最新 R = R2442-A。"
assert src.count(old) == 1
src = src.replace(old, "exact=最新 R = R2443-A。", 1)

old2 = """exact=下一动作：① 在"含三终端的 2-连通块"上证 (DC) 的两副本比较（R2442-A(ii) 已把 1-和归约掉）；② 给 $[t^2]B$ 的跨壳补偿恒等式（唯一已知需补偿的非平凡壳）；③ 在 $n\\le30$ 精确谱上定标 $u_\\ell$ 位移分布；④ 攻 $\\delta_{\\rm H}\\le C$ 与 $\\Pr_p[\\mathrm{pf}]$ 的 ER 率；⑤ 构造 GAP-99 顶点数插值耦合。"""
new2 = """exact=下一动作：① 证 $T$-$N$ 边（$e=ux$ 或 $wx$）的 $[t^2]B\succeq0$——这是壳 $2$ 上唯一需补偿的位置（R2443-A(iii)(v)）；② 在"含三终端的 2-连通块"上证 (DC) 的两副本比较（1-和已由 R2442-A(ii) 归约）；③ 在 $n\\le30$ 精确谱上定标 $u_\\ell$ 位移分布；④ 攻 $\\delta_{\\rm H}\\le C$ 与 $\\Pr_p[\\mathrm{pf}]$ 的 ER 率；⑤ 构造 GAP-99 顶点数插值耦合。"""
assert src.count(old2) == 1
src = src.replace(old2, new2, 1)

q = "exact=队首（R2442-A 后）："
i = src.find(q)
assert i >= 0 and src.count(q) == 1
j = src.find("\n", i)
newq = ("exact=队首（R2443-A 后）：① 证 $T$-$N$ 边（$e=ux$／$wx$）的 $[t^2]B\\succeq0$（壳 $2$ 唯一补偿点），再推 $k\\ge3$ 壳；"
        "② 在含三终端的 2-连通块上证 (DC) 两副本比较 $u_n(v_e-v_c)+v_n(u_e-u_c)\\preceq(u_a+u_c)(v_b+v_c)+(u_b+u_c)(v_a+v_c)$（1-和已归约）；"
        "③ 算 $\\Delta_{\\rm top}(7)$；④ 证 $\\delta_{\\rm H}=o(n/\\log n)$；⑤ GAP-4／GAP-2 与三个未构造构件。"
        "禁止再用 $h$-向量非负性、单负块、ULC、低阶幂和加纯约束族、固定划分跨边单调性、coalescent 五类逐项非负、"
        "把 $s_0$ 当 $s_{\\min}$ 定标、以及按 $T_{\\rm c}$ 零点分类缩减 (DC) 定义域（R2442-A(iii)）。")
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
