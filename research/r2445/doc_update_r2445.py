# -*- coding: utf-8 -*-
"""R2445 文档更新: 追加 R2445-A, 修正 R2443-A(iii) 的 e=ux 项, §11.2 一行, §0.0 与 §10.5."""
import io
import os
import shutil

DOC = r"d:\Users\15272\Desktop\AI4MATH\随机图去环数.md"
BAK = r"d:\Users\15272\Desktop\AI4MATH\logs\backups\decycling_20261121_pre-R2445.md"
src = io.open(DOC, "r", encoding="utf-8", newline="").read()
n0 = src.count("\n") + (0 if src.endswith("\n") else 1)
b0 = len(src.encode("utf-8"))
os.makedirs(os.path.dirname(BAK), exist_ok=True)
shutil.copy2(DOC, BAK)
assert os.path.exists(BAK)

# ---- 1. 修正 R2443-A(iii) 的 e=ux 项 ----
old = r"$e=ux$ 时 $\Delta_a\Delta_b=\mathrm{mult}(xv)\mathrm{mult}(xw)$；"
new = r"$e=ux$ 时 $\Delta_a\Delta_b=(\mathrm{mult}(xv)+\mathrm{mult}(xw))\mathrm{mult}(xw)$（R2445-A 勘误）；"
assert src.count(old) == 1, src.count(old)
src = src.replace(old, new, 1)

# ---- 2. §11.2 一行 ----
anchor112 = "exact=旧值→替代（R2428-A）："
i = src.find(anchor112)
assert i >= 0 and src.count(anchor112) == 1
SEC = ("exact=旧值→替代（R2445-A）：R2443-A(iii) 原写 $e=ux$ 时 $\\Delta_a\\Delta_b=\\mathrm{mult}(xv)\\mathrm{mult}(xw)$；"
       "替代为 $(\\mathrm{mult}(xv)+\\mathrm{mult}(xw))\\mathrm{mult}(xw)$——收缩把 $x$ 并入 $u$ 时同时改变 $a_1$ 与 $c_1$，两处增量都进入 $\\Delta_a$。"
       "R2443-A(ii) 的闭式本身由 $\\Delta_a=(a_1+c_1)(G-e)-(a_1+c_1)(G/e)$ 定义，故该条闭式与门（714 条边）不受影响；仅 (iii) 的展开式与 R2444-A(iv) 的引用需按本修正读。\n")
src = src[:i] + SEC + src[i:]

# ---- 3. 追加 R2445-A（放在 R2444-A 块末）----
anchor = "exact=$(\\Delta\\text{行},\\Delta B)=(+8,+1548)$"
assert src.count(anchor) == 1
R = r"""[R2445-A]
object=(DC) 的壳 $0/1/2$ 全部闭合（逐型吸收证书）；状态 PROVED 加 COMPUTATIONALLY_VERIFIED
exact=(i) 结论：对 (DC) 定义域内的一切边（至多一个终端端点，多重图），$[t^0]B=0$、$[t^1]B\succeq0$、$[t^2]B\succeq0$；故 (DC) 的剩余内容从壳 $3$ 起。
exact=(ii) 逐型吸收（PROVED）：以 $e$ 的端点是否在 $\{u,v,w\}$ 与哪一个为准分四型，$[t^2]B=\text{六项非负和}-\Delta_a\Delta_b$（R2443-A(ii)）且 $\Delta_a\Delta_b$ 被指定项吸收——A 型（$e$ 两端均非终端）：$\Delta_a=\Delta_b=0$，六项和即 $[t^2]B$；B 型（$e=ux$）：$\Delta_a\Delta_b=(\mathrm{mult}(xv)+\mathrm{mult}(xw))\mathrm{mult}(xw)\preceq c_1^{v\,2}+n_1^uc_1^v$（用 $c_1^v\ge\mathrm{mult}(xw)$、$n_1^u\ge\mathrm{mult}(xv)$）；C 型（$e=vx$）：$\Delta_a\Delta_b=\mathrm{mult}(xu)\mathrm{mult}(xw)\preceq uP$（$uP$ 的 $z=x$ 项即为该积，因 $e=vx$ 不动 $ux$ 与 $xw$）；D 型（$e=wx$）：$\Delta_a\Delta_b=\mathrm{mult}(xu)(\mathrm{mult}(xv)+\mathrm{mult}(xu))\preceq c_1^{v\,2}+n_1^uc_1^v$（用 $c_1^v=\mathrm{mult}(uw)+\mathrm{mult}(xu)\ge\mathrm{mult}(xu)$）。
exact=(iii) 机制：$\Delta_a,\Delta_b$ 只来自收缩对 $a_1+c_1$、$b_1+c_1$ 的增量，而同一收缩把 $x$ 的邻接重数搬进 $u$ 或 $w$，故 $c_1^v$ 与 $n_1^u$ 恰好携带补偿所需的重数；三类 $T$-$N$ 边各由一项或两项承担，不需要跨壳配对。
exact=(iv) 门（COMPUTATIONALLY_VERIFIED）：973 条边（$n\le7$ 随机加 $K_4,K_{3,3}$、$C_4$ 挂尾、两条多重边族）逐型核对吸收不等式与 $[t^2]B\succeq0$：A 202、B 253、C 269、D 249 例全过，零违例；脚本 research/r2445/shell2_absorption.py 与 decycling_results/finiten/r2445_shell2_absorption.json。
exact=(v) 勘误（§11.2 同步）：R2443-A(iii) 的 B 型展开式原写 $\mathrm{mult}(xv)\mathrm{mult}(xw)$，正确为 $(\mathrm{mult}(xv)+\mathrm{mult}(xw))\mathrm{mult}(xw)$；闭式 (ii) 与 714 条边门不受影响。
exact=(vi) 适用与残余：壳 $k\ge3$ 未证；$B\succeq0$ 一般情形未证，故 $\mathcal K$／$(L)$／P1a 未证。
exact=$(\Delta\text{行},\Delta B)=(+%d,+%d)$"""
src = src.replace(anchor, anchor + "\n" + R % (0, 0), 1)

# ---- 4. §0.0 ----
old = "exact=最新 R = R2444-A。"
assert src.count(old) == 1
src = src.replace(old, "exact=最新 R = R2445-A。", 1)

old2 = """exact=下一动作：① 给 $e=wx$ 的 $[t^2]B\\succeq0$ 的逐型精确配对（R2444-A(iv)：$e=ux$ 与 $e=vx$ 已由单侧吸收证；紧性 0 排除松弛论证）；"""
new2 = """exact=下一动作：① 攻壳 $k\\ge3$（壳 $0/1/2$ 已由 R2445-A 逐型吸收全部闭合，障碍起点后移）；"""
assert src.count(old2) == 1
src = src.replace(old2, new2, 1)

old3 = "exact=已证／已否：R2441-A 给合并向量=收缩向量"
new3 = "exact=已证／已否：R2445-A 使 (DC) 的壳 $0/1/2$ 对定义域内一切边闭合（逐型吸收证书，973 例门）；R2441-A 给合并向量=收缩向量"
assert src.count(old3) == 1
src = src.replace(old3, new3, 1)

q = "exact=队首（R2444-A 后）："
i = src.find(q)
assert i >= 0 and src.count(q) == 1
j = src.find("\n", i)
newq = ("exact=队首（R2445-A 后）：① 攻 (DC) 的壳 $k\\ge3$——壳 $0/1/2$ 已闭合（R2445-A，逐型吸收），故残余从 $k=3$ 起；"
        "先对 $k=3$ 重复 R2443-A 的\"单图恒等式 → 闭式 → 逐型吸收\"三步；② 在含三终端的 2-连通块上证 (DC) 两副本比较；③ 算 $\\Delta_{\\rm top}(7)$、证 $\\delta_{\\rm H}=o(n/\\log n)$；"
        "④ GAP-4／GAP-2 与三个未构造构件。禁止再用 $h$-向量非负性、单负块、ULC、低阶幂和加纯约束族、固定划分跨边单调性、coalescent 五类逐项非负、"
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
