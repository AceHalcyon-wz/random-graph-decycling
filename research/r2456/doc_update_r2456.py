# -*- coding: utf-8 -*-
"""R2456: 综合块 — 四比特分解、已闭族清单、单条残余引理与审稿评估."""
import io
import os
import shutil

DOC = r"d:\Users\15272\Desktop\AI4MATH\随机图去环数.md"
BAK = r"d:\Users\15272\Desktop\AI4MATH\logs\backups\decycling_20261121_pre-R2456.md"
src = io.open(DOC, "r", encoding="utf-8", newline="").read()
n0 = src.count("\n") + (0 if src.endswith("\n") else 1)
b0 = len(src.encode("utf-8"))
os.makedirs(os.path.dirname(BAK), exist_ok=True)
shutil.copy2(DOC, BAK)
assert os.path.exists(BAK)

anchor = "exact=$(\\Delta\\text{行},\\Delta B)=(+10,+2404)$"
assert src.count(anchor) == 1
R = r"""[R2456-A]
object=$\tau_\alpha\ge0$ 的四比特化、已闭族清单与单条残余引理；状态 PROVED 加 COMPUTATIONALLY_VERIFIED 加 综合
exact=(i) 四比特化（PROVED）：对 $S=\{F:F,\alpha\setminus F\ \text{皆森林}\}$ 与 $F$ 记 $p=[u\nsim_Fv]$、$p'=[v\nsim_Fw]$、$r=[u\nsim_Fw]$，$q,q',s$ 为补侧同物，则 $\Phi_{\mathrm{cl}F,\mathrm{cl}G}=2(pq'+p'q)-2(pp'r+qq's)$，故 $\tau_\alpha=2\sum_{S}(pq'+p'q-pp'r-qq's)$；逐分裂唯一负型为「一侧 $n$、另一侧 $e$」（各 $-1$），逐分裂最大正型为两侧皆 $\{n,c\}$（$+2$）。这把 $\tau\ge0$ 变为纯 $\{0,1\}$ 计数不等式，无加权、无分式。
exact=(ii) 等价形式（PROVED）：$\tau_\alpha\ge0\iff\#\{\mathrm{sep}(F)\ni uv,\ \mathrm{sep}(G)\ni vw\}+\#\{\mathrm{sep}(G)\ni uv,\ \mathrm{sep}(F)\ni vw\}\ \ge\ \#\{\mathrm{sep}(F)=\{uv,vw,uw\}\}+\#\{\mathrm{sep}(G)=\text{全}\}$；即「$v$ 与 $u,w$ 的分离被两色类分挑」的分裂数不少于「一侧全分离」的分裂数。
exact=(iii) 已闭族（PROVED）：森林（三情形闭式，R2449-A）、单圈（$2(2^a-2)(2^b-2)$，与第三弧无关，R2450-A）、单加倍边（$2\cdot\mathbf1[h=uw]$）、块分解 $\tau=V(\alpha_2)\tau_{\alpha_1}$（R2451-A(i)）、平凡零 $\vert E\vert\ge2n-1$、$K_4$ 之非平凡零（R2453-A）；二和 $52$ 态传递含成圈修正（R2454-A）。
exact=(iv) 新数据（COMPUTATIONALLY_VERIFIED）：$C_m$ 加单耳（耳长 $L$、端点距 $d$）全终端三元组：$C_4$ 耳 $(0,2,2)$ 仅 $6/60$ 非零且全为 $4$；$C_4$ 耳 $(0,1,2)$ 给 $\{4,8\}$；$C_5$ 耳 $(0,2,2)$ 给 $\{4,12,16,20,24\}$（$28/120$ 非零）；$C_6$ 耳 $(0,2,2)$ 给至 $48$（$72/210$ 非零）；$C_4$ 加弦（$L=1$）全 $24$ 元组为 $0$。故加耳使正值族扩大且量级抬升，零族收缩——与 (O1) 只在少数同址构型出现的读法一致。
exact=(v) 残余引理（GAP，唯一）：在 $\vert E\vert\le2n-2$ 的 $\alpha$ 上证 (ii) 的计数不等式。已排除的路线：逐分裂非负（反例 $(n,e)$）、按连通度分类（Petersen 反例，R2455-A(i)）、按终端度数（$C_6$ 加弦反例）、纯 join 卷积（成圈修正，R2454-A(iii)）、$h$-向量与 ULC（§4.2）。
exact=(vi) 审稿评估（§11.6）：学术档次——本链把 $\mathcal K$ 的多元充分目标化为一条无权的 $\{0,1\}$ 计数不等式并给出五族闭式，(i)(ii) 可独立复核；硬伤——(v) 未证、多元目标严格强于 $\mathcal K$（故即使证出也不等价）、五族闭式均为「小结构」而 ER 2-核的典型块是大块（闭式族对率级目标无直接贡献）；升档路径——(1) 证 (v)，(2) 或改攻 $t$-壳级（弱于逐 $\alpha$）并接受跨 $\alpha$ 相消，(3) 或放弃多元路线回 (DC)／$\delta_{\rm H}$。以通过审查为准：本条不足以交付 $\mathcal K$。
exact=(vii) 适用与残余：$\mathcal K$、$(L)$、P1a 均未证；本条只做综合与定位，不含新证明。
exact=$(\Delta\text{行},\Delta B)=(+0,+0)$"""
src = src.replace(anchor, anchor + "\n" + R, 1)

old = "exact=最新 R = R2455-A。"
assert src.count(old) == 1
src = src.replace(old, "exact=最新 R = R2456-A。", 1)

old2 = "exact=下一动作：① 用 R2454-A(ii) 的 $52$ 态传递证 $\\tau_\\alpha\\ge0$"
new2 = "exact=下一动作：① 证 R2456-A(v) 的四比特计数不等式（等价形式已由 (ii) 给出，无权重）；"
assert src.count(old2) == 1
src = src.replace(old2, new2, 1)

q = "exact=队首（R2455-A 后）："
i = src.find(q)
assert i >= 0 and src.count(q) == 1
j = src.find("\n", i)
newq = ("exact=队首（R2456-A 后）：① 证四比特不等式 $\sum_S(pq'+p'q)\ge\sum_S(pp'r+qq's)$：可按 $S$ 上的对合 $(F,G)\mapsto(G,F)$ 取轨道，"
        "对每个轨道核验六个比特的 64 种型，把负型 $(n,e)$ 与正型 $\{n,c\}$ 配对；须给出从 $(n,e)$ 型轨道到 $\{n,c\}$ 型轨道的显式单射（允许改动 $F$ 的边集，只要仍在同一 $\alpha$）。"
        "② 算 $\\Delta_{\\rm top}(7)$、证 $\\delta_{\\rm H}=o(n/\\log n)$；③ GAP-4／GAP-2 与三个未构造构件。"
        "禁止再用逐分裂非负、按连通度／终端度数分类、纯 join 卷积（R2454-A(iii)）、$h$-向量与 ULC。")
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
print("delta_lines", dl, "delta_bytes", db)
