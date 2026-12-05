# -*- coding: utf-8 -*-
"""R2449 文档更新: 森林桶完整分类 + 修正 R2447-A(v) + §11.2 + §0.0 + §10.5."""
import io
import os
import shutil

DOC = r"d:\Users\15272\Desktop\AI4MATH\随机图去环数.md"
BAK = r"d:\Users\15272\Desktop\AI4MATH\logs\backups\decycling_20261121_pre-R2449.md"
src = io.open(DOC, "r", encoding="utf-8", newline="").read()
n0 = src.count("\n") + (0 if src.endswith("\n") else 1)
b0 = len(src.encode("utf-8"))
os.makedirs(os.path.dirname(BAK), exist_ok=True)
shutil.copy2(DOC, BAK)
assert os.path.exists(BAK)

# ---- 1. 修正 R2447-A(v) ----
old_v = r"""exact=(v) 紧点刻画（CONJECTURAL 加证据）：$\alpha$ 为森林时 $\tau_\alpha=2N^{nc}_\alpha$，故 $\mathrm{cl}(\alpha)=e$ 的森林桶 $\tau\equiv0$——(O1) 无余量点的边级实例，也是 R2380-A 森林恒零的两副本影子；1093 图扫描中森林桶 20947 个、非零 9020 个全为 $\mathrm{cl}=c$ 型，与断言一致。"""
new_v = r"""exact=(v) 紧点刻画（已由 R2449-A(i) 全部取代并修正）：森林 $\alpha$ 的 $\tau_\alpha$ 有闭式——$\mathrm{cl}\in\{n,a,b\}$ 给 $0$、$\mathrm{cl}=c$ 给 $2(2^N-2^{N-\vert P_{uw}\vert})$、$\mathrm{cl}=e$ 给 $0$（$q\le1$）或 $2^{q+1}-4$（$q\ge2$）；原「$\mathrm{cl}=e$ 森林桶恒 $0$」只在 $q\le1$ 成立，$q\ge2$ 时为正，故该断言作废（见 §11.2）。"""
assert src.count(old_v) == 1
src = src.replace(old_v, new_v, 1)

# ---- 2. 追加 R2449-A ----
anchor = "exact=$(\\Delta\\text{行},\\Delta B)=(+9,+2722)$"
assert src.count(anchor) == 1
R = r"""[R2449-A]
object=森林多重集桶的完整分类、零集刻画与 R2447-A(v) 的修正；状态 PROVED 加 COMPUTATIONALLY_VERIFIED
exact=(i) 分类（PROVED）：设 $\alpha$ 为森林（$N=\vert\alpha\vert$，全部 $2^N$ 个分裂合法）。则 $\mathrm{cl}(\alpha)\in\{n,a,b\}\Rightarrow\tau_\alpha=0$；$\mathrm{cl}(\alpha)=c\Rightarrow\tau_\alpha=2(2^N-2^{N-\vert P_{uw}\vert})$（$P_{uw}$ 为唯一 $u$–$w$ 路，恒正）；$\mathrm{cl}(\alpha)=e$ 时取 Y-分解（中位点 $m$，三臂长 $p,q,r$ 分别到 $u,v,w$，$q=\mathrm{dist}(m,v)$）：$q=0$ 给 $\tau_\alpha=0$，$q\ge1$ 给 $\tau_\alpha=2^{q+1}-4$。证法：$\tau=2(A-B)$（R2448-A(i)）后对三条路条件「$F$ 不整含某路」作容斥，$q=0$ 与 $q\ge1$ 两情形给出 $A-B=0$ 与 $2^q-2$。
exact=(ii) 一致性检查：(i) 对 $u\leftrightarrow w$ 对称、对 $v$ 不对称（只经 $q$），与 $\Phi$ 的形式（$uv$ 与 $vw$ 入式、$uw$ 不入）逐项吻合；$q=1$ 含星形与所有"中位点邻接 $v$"之树，全部给 $0$，是真正的 (O1) 无余量族。
exact=(iii) 零集刻画（PROVED）：森林桶上 $\tau_\alpha=0\iff\mathrm{cl}(\alpha)\in\{n,a,b\}$ 或（$\mathrm{cl}(\alpha)=e$ 且 $\mathrm{dist}(m,v)\le1$）；其余森林桶 $\tau_\alpha\ge4$。
exact=(iv) 推论：$T_{\rm c}\in\mathbb N[x_e]$ 的森林部分（即一切森林子多重集的桶）无条件成立；剩余内容严格等于**非森林 $\alpha$（并集成环）**那部分，与 R2370-A 的"障碍为 $G$ 的边在 $F$ 上造成环"精确同址，也与 (O3) 编码税同源。
exact=(v) 修正（§11.2 同步）：R2447-A(v) 的「$\mathrm{cl}(\alpha)=e$ 的森林桶 $\tau\equiv0$」为假——$q\ge2$ 时 $\tau=2^{q+1}-4\ge4$；该条原引用的"1093 图扫描中非零森林桶全为 $\mathrm{cl}=c$ 型"是只读了前 4 个见证的抽样误判。
exact=(vi) 门（COMPUTATIONALLY_VERIFIED）：Y-树族 $p,q,r\in\{0..3\}$ 共 63 个构型上三式全部命中（零失配，含 $q=2$ 的 $\tau=4$）；$2^m$ 全子集分裂引擎与公式独立。
exact=(vii) 适用与残余：非森林 $\alpha$ 的 $\tau\ge0$ 未证（即 $\mathcal K$ 与 $T_{\rm c}\in\mathbb N[x_e]$ 未证），故 $(L)$／P1a 未证；(iii) 只刻画零集，不给出正性证书。
exact=$(\Delta\text{行},\Delta B)=(+0,+0)$"""
src = src.replace(anchor, anchor + "\n" + R, 1)

old = "exact=最新 R = R2448-A。"
assert src.count(old) == 1
src = src.replace(old, "exact=最新 R = R2449-A。", 1)

old2 = "exact=下一动作：① 证 $A_\\alpha\\ge B_\\alpha$（R2448-A(i) 已把 $\\mathcal K$ 化为该纯计数比较；(ii) 给良定义 last-crossing 映射，(iii) 把残余精确到「选边触及 $C_u\\cup C_v$ 加单射」）；"
new2 = "exact=下一动作：① 证非森林 $\\alpha$ 的 $A_\\alpha\\ge B_\\alpha$（森林情形已由 R2449-A(i) 完全分类并给出闭式，零集已刻画）；"
assert src.count(old2) == 1
src = src.replace(old2, new2, 1)

old3 = "exact=已证／已否：R2448-A 把桶级目标无权化为"
new3 = "exact=已证／已否：R2449-A 给森林桶的完整闭式分类（$\\mathrm{cl}=e$ 时 $\\tau=2^{q+1}-4$，$q=\\mathrm{dist}(m,v)$）与零集刻画，剩余内容严格等于非森林（成环并集）部分；R2448-A 把桶级目标无权化为"
assert src.count(old3) == 1
src = src.replace(old3, new3, 1)

q = "exact=队首（R2448-A 后）："
i = src.find(q)
assert i >= 0 and src.count(q) == 1
j = src.find("\n", i)
newq = ("exact=队首（R2449-A 后）：① 证非森林 $\\alpha$ 的 $A_\\alpha\\ge B_\\alpha$——森林情形已闭（R2449-A(i)），故残余严格是「并集成环」；"
        "在成环并集上用环收缩把 $\\alpha$ 归约到 $\\alpha$ 的 2-核，再套 R2448-A(ii) 的 last-crossing 映射消除泄漏；"
        "② 算 $\\Delta_{\\rm top}(7)$、证 $\\delta_{\\rm H}=o(n/\\log n)$；③ GAP-4／GAP-2 与三个未构造构件。"
        "禁止再用 $h$-向量非负性、单负块、ULC、低阶幂和加纯约束族、固定划分跨边单调性、coalescent 五类逐项非负、"
        "把 $s_0$ 当 $s_{\\min}$ 定标、按 $T_{\\rm c}$ 零点分类缩减定义域、掩码对桶键（D-377）。")
src = src[:i] + newq + src[j:]

# ---- 3. §11.2 ----
a112 = "exact=旧值→替代（R2445-A）："
i = src.find(a112)
assert i >= 0 and src.count(a112) == 1
SEC = ("exact=旧值→替代（R2449-A）：R2447-A(v) 原写「$\\alpha$ 为森林时 $\\tau_\\alpha=2N^{nc}_\\alpha$，故 $\\mathrm{cl}(\\alpha)=e$ 的森林桶 $\\tau\\equiv0$」；"
       "替代为 R2449-A(i) 的三情形闭式——$\\mathrm{cl}=e$ 时 $q=0$ 给 $0$、$q\\ge1$ 给 $2^{q+1}-4$（$q=\\mathrm{dist}(m,v)$，$m$ 为中位点）。"
       "R2447-A 的其余七条（分解恒等式、结构定理、桥接、普查、路线重估、D-377）不受影响；受影响的只是「零集=全森林 $\\mathrm{cl}=e$」这一读法，"
       "它把 (O1) 无余量族误扩到全部 $\\mathrm{cl}=e$ 森林桶。\n")
src = src[:i] + SEC + src[i:]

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
