# -*- coding: utf-8 -*-
"""R2442 文档更新: 追加 R2442-A, 原位更新 §0.0 与 §10.5 队首, 追加 §11.6 一行."""
import io
import os
import shutil
import hashlib

DOC = r"d:\Users\15272\Desktop\AI4MATH\随机图去环数.md"
BAK = r"d:\Users\15272\Desktop\AI4MATH\logs\backups\decycling_20261121_pre-R2442.md"
src = io.open(DOC, "r", encoding="utf-8", newline="").read()
n0 = src.count("\n") + (0 if src.endswith("\n") else 1)
b0 = len(src.encode("utf-8"))
os.makedirs(os.path.dirname(BAK), exist_ok=True)
shutil.copy2(DOC, BAK)
assert os.path.exists(BAK)

anchor = "exact=$(\\Delta\\text{行},\\Delta B)=(+13,+5884)$"
assert src.count(anchor) == 1

R = r"""[R2442-A]
object=(DC) 的 1-和归约、$B$ 的三壳精确公式与首个非平凡壳定位；状态 PROVED 加 COMPUTATIONALLY_VERIFIED
exact=(i) 对象与记号同 R2441-A：$B_G(e)=z(G-e)^{\top}\Phi z(G/e)$，(DC) 为 $B\succeq_{\rm coeff}0$，$Q=T_{\rm c}$。
exact=(ii) 1-和归约（PROVED）：$v$ 为割点、$G=H_1\cup_vH_2$、$E(H_1)\cap E(H_2)=\varnothing$、三终端全在 $H_1$，则 $z_P(G)=z_P(H_1)Z(H_2)$；由 $\Phi$ 双线性，(a) $e\in E(H_1)$ 给 $B_G(e)=Z(H_2)^2B_{H_1}(e)$；(b) $e\in E(H_2)$ 给 $B_G(e)=Z(H_2-e)Z(H_2/e)\cdot2Q(H_1)\succeq_{\rm coeff}0$（用 $Q(H_1)=T_{\rm c}(H_1)\succeq0$，即更少顶点上的 $\mathcal K$）。故 (DC) 只需在"含全部三终端的 2-连通块"上证，(a) 支把义务原样搬入块内、不放大。
exact=(iii) 分离终端的 1-和（新口径）：$v$ 分离 $u,w$ 时 $T_{\rm c}(G)\equiv0$（R2150-A），但 $B_G$ 不必为 0；两三角共享 $v$（$u$、$w$ 分居两侧）的 4 条边上 $B$ 全非负，故 (DC) 在该族成立且不能由 $T_{\rm c}\equiv0$ 推出——(DC) 的定义域不能按 $T_{\rm c}$ 的零点分类缩减。
exact=(iv) 壳结构（PROVED）：$[t^0]B=0$（$t^0$ 唯一森林为空、类 $n$、$\Phi_{nn}=0$）；$[t^1]B=\mathrm{mult}_{uw}(G-e)+\mathrm{mult}_{uw}(G/e)\succeq0$（两乘积项各因子无常数项；单边不能连通三终端故 $[t^1]e=0$，只剩 $u_n(v_c-v_e)$ 与 $v_n(u_c-u_e)$ 的一次项）；$[t^2]B=(a_1^u+c_1^u)(b_1^v+c_1^v)+(b_1^u+c_1^u)(a_1^v+c_1^v)+n_1^uc_1^v+n_1^vc_1^u+(c_2^v-e_2^v)+(c_2^u-e_2^u)$，且 $c_2-e_2$ 可负（$G=K_4-\{03\}$、$e=(0,3)$ 给 $c_2^u-e_2^u=-1$），必须与乘积项跨项补偿。
exact=(v) 定位：故 (DC) 的下两壳恒零或恒非负、顶两壳塌缩（R2165-A），全部内容落在 $2\le k\le 2n-5$ 的中壳，与 $\mathcal K$ 的 (O1)/(O2) 剖面同型；逐壳逐项非负的证书形态不存在，证书必须跨壳。
exact=(vi) 门（COMPUTATIONALLY_VERIFIED）：1-和 4 族共 24 条边上 (ii) 的 (a)(b) 两式逐系数零失配且 $B\succeq0$ 零违例；分离终端族 4 条边 $B\succeq0$；壳公式在 204 条边（$n\le7$ 随机加 $K_4,K_5,K_{3,3}$）上 $t^0,t^1,t^2$ 三式零失配。脚本 research/r2442/onesum_shell.py 与 decycling_results/finiten/r2442_onesum_shell.json。
exact=(vii) 适用与残余：全部为有限图恒等式加有限门；$B\succeq0$ 的一般情形（尤其 2-连通核）未证，故 $\mathcal K$／$(L)$／P1a 未证。
exact=$(\Delta\text{行},\Delta B)=(+%d,+%d)$"""

src = src.replace(anchor, anchor + "\n" + R % (0, 0), 1)

# §0.0 原位替换
old = """exact=最新 R = R2441-A。P1a 未达成；$(U)$、$(L)$ 均未证；$\\mathcal K$ 仍 CONDITIONAL。"""
new = """exact=最新 R = R2442-A。P1a 未达成；$(U)$、$(L)$ 均未证；$\\mathcal K$ 仍 CONDITIONAL。"""
assert src.count(old) == 1
src = src.replace(old, new, 1)

old2 = """exact=下一动作：① 证 (DC) 的两副本比较（唯一剩余交叉项靶，等价于顶点劈裂单调）；② 在 $n\\le30$ 精确谱上定标 $u_\\ell$ 位移分布；③ 用四族路装配把私有见证注入的像计数化，攻 $\\delta_{\\rm H}\\le C$；④ 给 $\\Pr_p[\\mathrm{pf}]$ 在 ER 上的率，闭合 $\\mathcal U_n$ 饱和；⑤ 构造 GAP-99 顶点数插值耦合。"""
new2 = """exact=下一动作：① 在"含三终端的 2-连通块"上证 (DC) 的两副本比较（R2442-A(ii) 已把 1-和归约掉）；② 给 $[t^2]B$ 的跨壳补偿恒等式（唯一已知需补偿的非平凡壳）；③ 在 $n\\le30$ 精确谱上定标 $u_\\ell$ 位移分布；④ 攻 $\\delta_{\\rm H}\\le C$ 与 $\\Pr_p[\\mathrm{pf}]$ 的 ER 率；⑤ 构造 GAP-99 顶点数插值耦合。"""
assert src.count(old2) == 1
src = src.replace(old2, new2, 1)

# §10.5 队首
q = "exact=队首（R2441-A 后）："
i = src.find(q)
assert i >= 0 and src.count(q) == 1
j = src.find("\n", i)
newq = ("exact=队首（R2442-A 后）：① 在含三终端的 2-连通块上证 (DC) $B=z(G-e)^{\\top}\\Phi z(G/e)\\succeq_{\\rm coeff}0$"
        "（两副本比较 $u_n(v_e-v_c)+v_n(u_e-u_c)\\preceq(u_a+u_c)(v_b+v_c)+(u_b+u_c)(v_a+v_c)$；1-和已由 R2442-A(ii) 归约掉，"
        "$[t^2]$ 壳是首个需跨壳补偿的壳 R2442-A(iv)）；② 算 $\\Delta_{\\rm top}(7)$；③ 证 $\\delta_{\\rm H}=o(n/\\log n)$；④ GAP-4／GAP-2；⑤ 三个未构造构件。"
        "禁止再用 $h$-向量非负性、单负块、ULC、低阶幂和加纯约束族、固定划分跨边单调性、coalescent 五类逐项非负、"
        "以及把 R2189-A 的 $s_0$ 当 $s_{\\min}$ 定标（R2428-A(vii)(ix)(x)、R2429-A(v)、R2430-A(vii)、R2441-A(iii)、R2442-A(iv)）。")
src = src[:i] + newq + src[j:]

# §11.6 追加一行
h = "exact=档次：中科院二区偏上，价值在把 (M) 与 (DC) 精确同一化"
i = src.find(h)
assert i >= 0 and src.count(h) == 1
# 找到该 exact= 段落的换行后再追加（该行很长，追加在其后）
j = src.find("\n", i)
REV = (chr(10)+chr(101)+chr(120)+chr(97)+chr(99)+chr(116)+chr(61)+"档次：中科院二区，价值在把 (DC) 从全图收缩到含三终端的 2-连通块并给出 $B$ 的最低两壳闭式，"
"把 (DC) 的剩余内容精确定位在 $2\\le k\\le 2n-5$ 的中壳；不证明 $B\\succeq0$，不推进 $(U)$／$(L)$／P1a。"
"硬伤：H1 (ii) 的分块乘性是 $T_{\\rm c}$ 级已知事实（R2166-A(ii)）在双线性形上的直接搬运，优先权让出；"
"H2 (iv) 的 $t^1$ 闭式依赖单边不连通三终端这一简单图事实，多重图下需按平行边重数改写；"
"H3 (iii) 的分离终端读数只 4 条边，样本极小，只作不能用零点分类缩定义域的定性反例；"
"H4 (v) 的逐壳逐项非负不存在是范围判定，不是不可能定理；H5 门为单实现加两条独立恒等式核对。")
src = src[:j] + REV + src[j:]

n1 = src.count("\n") + (0 if src.endswith("\n") else 1)
b1 = len(src.encode("utf-8"))
dl, db = n1 - n0, b1 - b0
src = src.replace("exact=$(\\Delta\\text{行},\\Delta B)=(+0,+0)$",
                  "exact=$(\\Delta\\text{行},\\Delta B)=(+%d,+%d)$" % (dl, db), 1)
with io.open(DOC, "w", encoding="utf-8", newline="\n") as f:
    f.write(src)

txt = io.open(DOC, "r", encoding="utf-8", newline="").read()
assert "\r" not in txt and "\t" not in txt
assert "\u007c" not in txt
assert txt.count("$") % 2 == 0
print("delta_lines", dl, "delta_bytes", db, "lines", txt.count("\n"),
      "pipes", txt.count("\u007c"), "dollar", txt.count("$") % 2)
