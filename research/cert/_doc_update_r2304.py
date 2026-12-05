# -*- coding: utf-8 -*-
"""R2304 atomic update: Z_theta cancellation, induction remainder, Cao transfer."""
import io
import os
import shutil

DOC = "随机图去环数.md"
IDX = "research/README.md"
BACK = "logs/backups/decycling_pre_r2304.md"
PLACE = "(__DL9__,__DB9__)"

R_I = (
    r"**R2304-A(i)（$Z_\theta$ 的精确相消闭式与归纳余项结构；PROVED-恒等式加符号门）**："
    r"记 $U_i=(1+t)^{\ell_i}$、$T_i=t^{\ell_i}$，则 theta 森林 GF 的四项形式 "
    r"$Z_\theta=\prod_i(U_i-T_i)+\sum_iT_i\prod_{j\ne i}(U_j-T_j)$ 展开后 $\vert S\vert=2$ 的项系数 "
    r"$(-1)^1+(3-2)(-1)^0=0$ 精确相消，得闭式 "
    r"$Z_\theta=U_1U_2U_3-\sum_iU_iT_jT_k+2T_1T_2T_3$（$\vert S\vert=3,1,0$ 的系数依次为 $1,-1,2$）。"
    r"门：`r2304_theta_symbolic.py` 与 `r2304_theta_symbolic.json`，$9$ 个 $(1,1,1)$ 到 $(3,4,5)$ "
    r"与四项闭式及暴力森林枚举逐项残差 $0$。同脚本给归纳余项 "
    r"$R_{a,b,c}(t)=S_\theta(a,b,c+1)-t(1+t)S_\theta(a,b,c)$："
    r"$27$ 个 $(a,b,c)$ 上系数全非负、最低次恰 $a+b-2$ 与 $c$ 无关、每个因式为 "
    r"$t^{a+b-2}$ 乘全正系数多项式（$(1,1,1)$ 给 $2(9t^2+7t+1)$、$(1,2,2)$ 给 "
    r"$2t(41t^5+105t^4+115t^3+67t^2+21t+3)$），构成把 R2302-A(i) 从有限门升为一般"
    r"$(\ell_1,\ell_2,\ell_3)$ 定理的归纳骨架，但 $R$ 的符号公式与系数正性纸面证明仍缺（`GAP`）。"
    r"no-go：`r2303_theta_euler.py` 的 Euler 算子推导 $(Z')^2-Z''Z=(A^2-BZ)/(u^2v^2)$ 为假"
    r"（$D=D_U/u+D_T/v$ 的系数显含 $t$，平方时产生额外项），sympy 残留 $1/(t+1)$ 分母；"
    r"该路线判死、不入证明链。与旧结论关系：把 R2303-A(ii) 的递推候选升级为带统一最低次结构的"
    r"符号证据，并给出 $\vert S\vert=2$ 精确相消这一高阶项相消的显式载体。"
)

R_II = (
    r"**R2304-A(ii)（Cao 2026.10 一手文献的迁移判断；一手全文复核）**：Ying Cao，"
    r"arXiv:2610.36749v1（2026-10-27，math.CO，未审稿，按 §6.3 标 `UNVERIFIED`），"
    r"证 $K_{m,n}$（$m,n\ge2$）上均匀森林测度与连通生成子图测度严格逐对负相关；"
    r"摘要的条件化 $K_{2,2}$ 陈述属**连通子图测度**（Corollary 4.6）而非森林测度，"
    r"主定理为 unit weights（$t=1$）、$t$-生成函数只作系数级比较工具，"
    r"forest 主定理无全局 SOS 分解。一手笔记落地 `reference/cao_2610.36749_method_note.md`。"
    r"三条可迁移思想：① 分量划分双射把边对轨道差写成 $i_{ab,cd}(t)-i_{ab,ad}(t)"
    r"=t^2h_{\pi_{bd}}(t)\succeq0$，把三轨道归约为不相交对；"
    r"② **completing square 配方** $Q_{ef}=N_eN_f-AN_{ef}=(N_e-\theta A)(N_f-\theta A)"
    r"-A\bigl(N_{ef}-\theta(N_e+N_f)+\theta^2A\bigr)$，$\theta$ 只依赖 $(e,f)$ 的局部类型"
    r"（Cao 取 $\theta=(2-2^{1-m}-2^{1-n})^{-1}$ 并用加权 Möbius 反演证第二括号为负）；"
    r"③ 符号配对消去 $\sum_{\sigma\in S_k}\mathrm{sgn}(\sigma)2^{\mathrm{fix}(\sigma)}=k+1$。"
    r"判读：配方给出把有限 fan 证书从平均版提升到**逐对**的具体工具，"
    r"把 R2303-A(iii) 的「平均到逐对」缺口化为「按局部类型搜有理 $\theta$ 使第二括号"
    r"逐系数 $\le0$」的有限证书问题；比 Wagner 型 SOS 灵活（$\theta$ 无需平方和坐标），"
    r"与 Liu arXiv:2611.00100v2 的 $R+\frac1K\sum\operatorname{Av}(W_\nu B_\nu)$ 同型。"
    r"不可迁移：$K_{m,n}$ 的完全二部对称性、$f_{p,q}$ 显式闭式、$\theta$ 的具体取值、"
    r"连通子图测度。"
)

R_III = (
    r"**R2304-A(iii)（战略增量；路线判决）**：R2303-A 队首的「平均到逐对」缺口由 "
    r"R2304-A(ii) 的配方具体化为有限有理证书搜索：在 ER 2-核的每个局部类型上搜 $\theta\in\mathbb Q$ "
    r"使 $N_{ef}-\theta(N_e+N_f)+\theta^2A\preceq_{\rm coeff}0$，"
    r"并验 $(N_e-\theta A)(N_f-\theta A)\succeq_{\rm coeff}0$；"
    r"两项同时成立即给该类型的逐对系数证书。并行保留 R2304-A(i) 的一般 theta 归纳证明与"
    r"R2302-A(iii) 的有限 fan 覆盖。适用条件：局部类型须有限化（度剖面截断 Poisson 加局部球"
    r"深度截断），否则 $\theta$ 族无限；该有限化与 fan 覆盖是同一 GAP 的两种表述。P1a 仍需 $(U)$。"
)

LIT = (
    r"Cao arXiv:2610.36749v1（2026-10-27）：$K_{m,n}$ 上均匀森林与连通生成子图测度的严格逐对"
    r"负相关；方法为分量划分双射的系数级轨道比较、带符号有向图枚举的 cycle expansion 与符号配对"
    r"消去、递推双侧比较、completing square 加加权 Möbius 反演。unit weights、仅 $K_{m,n}$、"
    r"条件化陈述属连通子图测度；未审稿预印本标 `UNVERIFIED`，一手复核见 "
    r"`reference/cao_2610.36749_method_note.md`。"
)

QUEUE = (
    r"当前队首（2026-11-06，R2304-A 后）：① 在 ER 2-核局部类型上搜 "
    r"$\theta\in\mathbb Q$ 使 completing square 配方 $Q_{ef}=(N_e-\theta A)(N_f-\theta A)"
    r"-A(N_{ef}-\theta(N_e+N_f)+\theta^2A)$ 的两个括号分别系数正与非正，先在 theta 与圈块上"
    r"用精确有理算术验证；② 给 R2304-A(i) 的 $R_{a,b,c}$ 符号公式并证系数非负，把 theta 一般"
    r"长度升为定理；③ 构造 ER 2-核局部类型的有限化或紧性有限化，并并行推进 $\bar\pi$ 与 "
    r"$\mathcal D$ 的有效估计、$(U)$ 顶层计数比。三项两轮无实质推进则全部筹码移到 "
    r"$\delta_{\rm H}\le C$ 的结构证明。历史分层路线保留如下，不再作为主攻。"
)

REVIEW = (
    r"R2304 弧审稿结论（顶刊审稿人对抗审查，增量）。档次：$Z_\theta$ 精确相消闭式、归纳余项的"
    r"统一最低次结构与 Cao/Liu 两份 2026.10–11 一手文献的迁移判断，属方法论与证据级增量，"
    r"不含 P1a 定理，期刊档次不变（二区）；若配方证书在 ER 局部类型上闭合，才推进 $(L)$ 的"
    r"逐对 Kahn。硬伤清单：① R2304-A(i) 的 $27$ 例余项与 R2303-A 的 $474$ 对门都是有限证据，"
    r"$R$ 的符号公式与一般长度正性证明仍缺，不得写成「theta 一般长度已证」；"
    r"② Cao 定理是 unit weights 且只覆盖 $K_{m,n}$，其 $\theta$ 的具体值不可迁移；"
    r"配方恒等式本身是初等代数、无条件成立，但「存在 $\theta$ 使两个括号分别定号」是未证猜想，"
    r"且第一项 $(N_e-\theta A)(N_f-\theta A)$ 的系数正性在 $\theta\notin[0,1]$ 时无保证；"
    r"③ 局部类型无限，$\theta$ 族与 fan 覆盖的有限化是同一实质 GAP，不得把「有限证书问题」"
    r"写成「有限问题已解」；④ 两份一手文献均为未审稿预印本，标 `UNVERIFIED`，"
    r"一手笔记只作方法复核、不作结论引用；⑤ R2304-A(i) 的 Euler no-go 必须如实保留，"
    r"禁止把失败推导改写为成果。升档路径：① 先在圈、theta、$K_{m,n}$ 三类上用精确有理"
    r"算术搜 $\theta$ 配方证书并给可复核 witness；② 给 $R_{a,b,c}$ 符号公式；"
    r"③ 局部类型有限化后把证书按局部弱收敛提升到 ER whp。改进以通过本审查为准。"
)

README_ADD = (
    r"- `cert/r2304_theta_symbolic.py` — R2304-A：$Z_\theta=U_1U_2U_3-\sum U_iT_jT_k"
    r"+2T_1T_2T_3$ 精确相消闭式、$27$ 例归纳余项与 Euler no-go；"
    r"`reference/cao_2610.36749_method_note.md` 为 Cao 未审稿预印本一手全文复核笔记。"
)

NEW_LATEST = (
    r"最新 R = R2304-A。**逐对工具落地**：R2304-A(i) 给 $Z_\theta$ 的 $\vert S\vert=2$ 项精确相消"
    r"闭式 $Z_\theta=U_1U_2U_3-\sum_iU_iT_jT_k+2T_1T_2T_3$（$9$ 例双引擎残差 $0$）"
    r"与归纳余项 $R_{a,b,c}\succeq_{\rm coeff}0$ 的统一最低次 $a+b-2$（$27$ 例）；"
    r"R2304-A(ii) 据 Cao arXiv:2610.36749v1 把「平均到逐对」缺口化为 completing square "
    r"配方 $Q_{ef}=(N_e-\theta A)(N_f-\theta A)-A(N_{ef}-\theta(N_e+N_f)+\theta^2A)$ "
    r"的有限有理 $\theta$ 证书搜索。R2303-A 的逐对门与 R2302-A 的 fan 格式由此接上具体算法。"
)

NEW_NET = (
    r"净结论：全部路线失败有统一根源——层混合方差项、跨项相消的 $\mathbb F_2$ 守恒律与"
    r"值级/系数级量词错配未被方法承担；R2302-A(ii) 把「组合桶而非凸锥 fan」定位为证书不闭的"
    r"坐标原因，R2304-A(i) 的精确相消与 R2304-A(ii) 的配方给出两个新的显式证书载体。"
    r"R2300-A(i) 的全协方差分解（$602$ 边对精确）、Gupta $\Delta(n)$ 的 $-\operatorname{Var}(m)$、"
    r"R2301-A(iii) 的值级正但受限 SOS 不可表示、R2301-A(vi)/R2303-A(i) 的 Turán 型相消与"
    r"逐对系数门、R2304-A(i) 的 $\vert S\vert=2$ 相消是同一对象的多个面。"
    r"$(L)$ 侧保留熵恒等式 $\log N_K=[\log\binom nK+K\log\bar\pi]-\mathcal D$、"
    r"方差超可加性与全 $L$ 显号证书；$(U)$ 仍未动。"
)

NEW_NEXT = (
    r"下一动作（唯一化，R2304-A(iii)）：① 在圈、theta、$K_{m,n}$ 上用精确有理算术搜 "
    r"$\theta$ 使配方两括号分别定号，给可复核 witness；② 给 $R_{a,b,c}$ 符号公式并证系数非负；"
    r"③ 构造 ER 2-核局部类型有限化并并行推进 $\bar\pi$ 与 $\mathcal D$ 的有效估计、"
    r"$(U)$ 顶层计数比。两轮无实质推进则把筹码移到 $\delta_{\rm H}\le C$。"
    r"并行靶不变：$3$-连通核 $Q(v)\succeq0$、fluid–Bethe 偏差 $0.041\theta_{RS}$。"
)


def one(lines, prefix):
    hits = [(i, l) for i, l in enumerate(lines) if l.startswith(prefix)]
    assert len(hits) == 1, (prefix, len(hits))
    return hits[0][0], hits[0][1]


def main():
    raw = open(DOC, "rb").read()
    assert not raw.startswith(b"\xef\xbb\xbf") and b"\r" not in raw and b"\t" not in raw
    shutil.copy2(DOC, BACK)
    lines = raw.decode("utf-8").split("\n")
    nb, baseb = len(lines), len(raw)

    for pre, new in (("最新 R = R2303-A。", NEW_LATEST),
                     ("净结论：全部路线失败有统一根源", NEW_NET),
                     ("下一动作（唯一化，R2303-A(ii)）：", NEW_NEXT)):
        i, _ = one(lines, pre)
        lines[i] = new

    # one R block after the R2303 diff line
    i, _ = one(lines, "(Δ行 +8, ΔB +5690)")
    lines.insert(i + 1, "")
    for k, blk in enumerate((R_I, R_II, R_III)):
        lines.insert(i + 2 + k, blk)
    lines.insert(i + 5, PLACE)
    diff_idx = i + 5

    # literature line in 11.1
    i, _ = one(lines, "Gupta arXiv:2609.26134")
    lines.insert(i + 1, LIT)
    # queue
    i, _ = one(lines, "当前队首（2026-11-06，R2303-A 后）：")
    lines[i] = QUEUE
    # review
    i, _ = one(lines, "R2303 弧审稿结论（顶刊审稿人对抗审查，增量）。")
    lines.insert(i + 1, REVIEW)

    marker = PLACE
    final = None
    for _ in range(6):
        cand = "\n".join(lines).encode("utf-8")
        s = "(Δ行 %+d, ΔB %+d)" % (len(lines) - nb, len(cand) - baseb)
        di, cur = one(lines, marker)
        if cur == s:
            final = s
            break
        lines[di] = s
        marker = s
        final = s
    assert final is not None
    text = "\n".join(lines)
    data = text.encode("utf-8")
    assert "|" not in text and "\r" not in text and "\t" not in text
    assert data.decode("utf-8") == text
    odd = [(k + 1, l.count("$") % 2) for k, l in enumerate(lines) if l.count("$") % 2]
    assert not odd, odd[:5]
    assert len([l for l in lines if l.startswith("**R2304-A(")]) == 3
    assert PLACE not in text
    with io.open(DOC, "w", encoding="utf-8", newline="\n") as fh:
        fh.write(text)

    rl = open(IDX, "rb").read().decode("utf-8").split("\n")
    assert not any(x.startswith("- `cert/r2304_theta_symbolic.py`") for x in rl)
    pos = len(rl) - 1
    while pos > 0 and rl[pos - 1] == "":
        pos -= 1
    rl.insert(pos, README_ADD)
    with io.open(IDX, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("\n".join(rl))
    print("DIFF", final, "lines", nb, "->", len(lines),
          "bytes", baseb, "->", len(data))


if __name__ == "__main__":
    main()
