# -*- coding: utf-8 -*-
"""R2444 文档更新: T-N 边 t^2 壳的穷举门与紧性 no-go."""
import io
import os
import shutil

DOC = r"d:\Users\15272\Desktop\AI4MATH\随机图去环数.md"
BAK = r"d:\Users\15272\Desktop\AI4MATH\logs\backups\decycling_20261121_pre-R2444.md"
src = io.open(DOC, "r", encoding="utf-8", newline="").read()
n0 = src.count("\n") + (0 if src.endswith("\n") else 1)
b0 = len(src.encode("utf-8"))
os.makedirs(os.path.dirname(BAK), exist_ok=True)
shutil.copy2(DOC, BAK)
assert os.path.exists(BAK)

anchor = "exact=$(\\Delta\\text{行},\\Delta B)=(+10,+2447)$"
assert src.count(anchor) == 1

R = r"""[R2444-A]
object=$T$-$N$ 边上壳 $2$ 的穷举门与"紧吸收"no-go；状态 COMPUTATIONALLY_VERIFIED 加 GAP
exact=(i) 对象：三终端 $u,v,w$、$T$-$N$ 边 $e$（恰一个终端端点），$[t^2]B$ 用 R2443-A(ii) 的六项非负分解减 $\Delta_a\Delta_b$ 读出。
exact=(ii) 穷举门（COMPUTATIONALLY_VERIFIED）：$n=5$ 与 $n=6$ 全部含 $e\in\{(0,3),(1,3),(2,3)\}$ 的标号图、终端 $(0,1,2)$，共 50370 个 $(G,e)$：$[t^2]B\ge0$ 零违例；三类 $e$ 的最小值均为 $0$。脚本 research/r2444/tn_absorption.py 与 decycling_results/finiten/r2444_tn_absorption.json。
exact=(iii) 紧吸收 no-go（COMPUTATIONALALLY_VERIFIED）：同类实例上六项非负部分的和减 $\Delta_a\Delta_b$ 的最小值也为 $0$，故不存在一致正余量的吸收论证；任何 $T$-$N$ 边的壳 $2$ 证明必须是逐型精确配对（哪一项恰好承担哪一份 $\Delta_a\Delta_b$），不能靠松弛或"某一项单独支配"。
exact=(iv) 可证切片：$e=ux$ 时 $\Delta_a\Delta_b=1[xv]1[xw]$ 且 $c_1^v=\mathrm{mult}_{G/e}(u,w)\ge1[xw]$，故 $c_1^{v\,2}\succeq\Delta_a\Delta_b$（单侧吸收成立）；$e=vx$ 时 $uP\succeq\mathrm{mult}_{G-e}(u,x)\mathrm{mult}_{G-e}(x,w)=1[xu]1[xw]=\Delta_a\Delta_b$（同理成立）；仅 $e=wx$ 的 $\Delta_a\Delta_b=\mathrm{mult}(xu)(\mathrm{mult}(xv)+\mathrm{mult}(xu))$ 需要跨项配对。
exact=(v) 适用与残余：全部为有限图精确枚举；$e=wx$ 的壳 $2$、$k\ge3$ 壳与一般 $B\succeq0$ 均未证，$\mathcal K$／$(L)$／P1a 未证。
exact=$(\Delta\text{行},\Delta B)=(+%d,+%d)$"""

src = src.replace(anchor, anchor + "\n" + R % (0, 0), 1)

old = "exact=最新 R = R2443-A。"
assert src.count(old) == 1
src = src.replace(old, "exact=最新 R = R2444-A。", 1)

old2 = """exact=下一动作：① 证 $T$-$N$ 边（$e=ux$ 或 $wx$）的 $[t^2]B\\succeq0$——这是壳 $2$ 上唯一需补偿的位置（R2443-A(iii)(v)）；"""
new2 = """exact=下一动作：① 给 $e=wx$ 的 $[t^2]B\\succeq0$ 的逐型精确配对（R2444-A(iv)：$e=ux$ 与 $e=vx$ 已由单侧吸收证；紧性 0 排除松弛论证）；"""
assert src.count(old2) == 1
src = src.replace(old2, new2, 1)

q = "exact=队首（R2443-A 后）："
i = src.find(q)
assert i >= 0 and src.count(q) == 1
j = src.find("\n", i)
newq = ("exact=队首（R2444-A 后）：① 给 $e=wx$ 的 $[t^2]B\\succeq0$ 的逐型精确配对（$e=ux$／$e=vx$ 已单侧吸收，R2444-A(iv)；紧性 $0$ 排除带余量论证）；"
        "② 推 $k\\ge3$ 壳；③ 在含三终端的 2-连通块上证 (DC) 两副本比较；④ 算 $\\Delta_{\\rm top}(7)$、证 $\\delta_{\\rm H}=o(n/\\log n)$；⑤ GAP-4／GAP-2 与三个未构造构件。"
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
