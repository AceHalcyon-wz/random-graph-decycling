# -*- coding: utf-8 -*-
"""R2303 atomic document update: pairwise theta gate, induction, novelty fix."""
import io
import os
import shutil

DOC = "随机图去环数.md"
IDX = "research/README.md"
BACK = "logs/backups/decycling_pre_r2303.md"
PLACE = "(__DL8__,__DB8__)"

R_I = (
    r"**R2303-A(i)（theta 块的逐对系数级 Kahn 门；COMPUTATIONALLY_VERIFIED）**：对 "
    r"$\theta(\ell_1,\ell_2,\ell_3)$ 的**每一对**不同边 $(e,f)$，用暴力森林枚举算 "
    r"$\Delta_{ef}(t)=Z_{G/e}Z_{G/f}-Z_GZ_{G/ef}$ 的 $t$-多项式并逐系数定号。"
    r"门：`r2302_theta_pairwise.py` 与 `r2302_theta_pairwise.json`，$19$ 个 "
    r"$1\le\ell_1\le\ell_2\le\ell_3\le4$（总长 $\le11$）theta 块共 $474$ 个边对，"
    r"系数负的对 $0$、含负对的块 $0$、最负系数 $0$。配合 R1712 的「相关性只在块内」"
    r"（$Z_G=\prod_{\rm 块}Z_B$、跨块 $Q_{ef}\equiv0$）与 R2301-A(vi) 的 1-和归纳，"
    r"得块为边、圈或 theta 的图的 1-和闭包上逐对系数级 Kahn 在该门内成立。"
    r"判读：theta 是 2-连通非仙人掌块，超出 R1713 已证的 SP 与 cactus 领域；"
    r"R2161-A 的 theta 负单项门对象是三终端相邻对 $T_{\rm c}$ 在 $(q,Q,D)$ 细分基，"
    r"与本条的四终端不相交对在 $t$ 单变量基不同对象、不同基，不构成矛盾。"
    r"诚实项：这是有限门而非一般 $(\ell_1,\ell_2,\ell_3)$ 定理，仍为平均版之外的"
    r"逐对系数级、非值级、非 ER。"
)

R_II = (
    r"**R2303-A(ii)（平均版证书的精确归纳递推候选；COMPUTATIONALLY_VERIFIED）**："
    r"用 R2302-A(i) 的一般符号闭式 $S_\theta(a,b,c)$，检验加长最长路径的递推 "
    r"$S(a,b,c+1)=\lambda(t)S(a,b,c)+R(t)$（$\lambda=t^j(1+t)^k$、$R$ 系数非负）。"
    r"门：`r2302_theta_induction.py` 与 `r2302_theta_induction.json`，$15$ 个 "
    r"$(j,k)\in\{0,1,2\}\times\{0..4\}$ 候选中恰三个通过全部测试组："
    r"$\lambda=t$、$\lambda=t(1+t)$、$\lambda=t^2$；因 $t(1+t)\succeq_{\rm coeff}t$ 与 "
    r"$t(1+t)\succeq_{\rm coeff}t^2$（在 $S\succeq_{\rm coeff}0$ 时），$\lambda=t(1+t)$ 是最强"
    r"递推；另 $62$ 个宽网格（$a\le4$、$b\le a+2$、$c\le8$）上 $S_\theta$ 系数全非负、零反例。"
    r"判读：给出把 R2302-A(i) 从有限门升为一般 $(\ell_1,\ell_2,\ell_3)$ 定理的归纳骨架"
    r"（基例 $\min\ell_i=1$ 加最长路径归纳），但 $R_{a,b,c}(t)$ 的符号公式与其系数正性的"
    r"纸面证明仍缺，标 `GAP`；递推的成立本身也只是有限门。"
)

R_III = (
    r"**R2303-A(iii)（独有性与口径修正；文献复核）**：R1713 已由 R1712 分块加 R1711 单环"
    r"证明 SP 图与 cactus 上 $(L\text{-avg})$ 无条件成立并注明「这两族逐对已闭合」，"
    r"故 R2301-A(vi) 的仙人掌族平均版结论不属新定理，其增量应收窄为全 $L$ 的显式全正系数"
    r"符号证书 $R_L=L(L-1)t^{L-2}(1+t)^{L-2}$、加权三矩口径、theta 块推广与 R2303-A(ii) "
    r"的归纳递推；R1711 给的是概率比闭式与 Newton 亏损，不是系数证书。"
    r"口径对齐：R1710-A 的矩化恒等式对象为有序**不相交**边对 $\perp$，"
    r"R2301-A(v) 的三矩恒等式对象为有序**全部不同**边对 $\ne$（含共顶点对），"
    r"两者由 $Q_{ef}=-A^2(p_{ef}-p_ep_f)$ 与 $\sum_{e\sim f}^{\rm ord}p_{ef}=\mathbf E[D]"
    r"-2\mathbf E[m]$ 互相推出；在 $C_4$ 无权计数上逐项复核一致（$\mathbf E[m]=28/15$、"
    r"$\operatorname{Var}(m)=176/225$、$\sum_ep_e^2=196/225$）。"
    r"R2302-A(ii) 的 Liu 迁移判断与本条共同把「组合桶而非凸锥 fan」定位为证书不闭的坐标原因。"
)

R_IV = (
    r"**R2303-A(iv)（一手文献引用卫生；文档级）**：`reference/liu_2611.00100_method_note.md` "
    r"落地，逐项记录 arXiv:2611.00100v2（Tianle Liu，2026-10-26/v2 11-03）的作者、标题、"
    r"arXiv 编号、v1/v2 日期、未审稿状态、AI 使用声明、三个 secondary cones、"
    r"$P=R+\frac1K\sum\operatorname{Av}_H(W_\nu B_\nu)$ 证书结构、$2002$ 个单项式系数比较"
    r"与最小正系数，以及可迁移/不可迁移清单。按 §6.3 该文标 `UNVERIFIED`"
    r"（预印本、证书由作者自负）；R2302-A 的索引行不再指向不存在的文件。"
)

RETRACT = (
    r"独有性修正（R2303-A(iii)）：R2301-A(vi) 的「仙人掌族平均版 Kahn 无条件定理」不属新结论"
    r"（R1713 已由 R1712/R1711 覆盖 SP 与 cactus），增量收窄为显式全正系数证书、加权三矩口径、"
    r"theta 块推广与 R2303-A(ii) 的归纳递推；R2302-A(i) 与 R2303-A(i) 的 theta 块是 2-连通"
    r"非仙人掌，超出 R1713 已证领域，不受本修正影响。"
)

QUEUE = (
    r"当前队首（2026-11-06，R2303-A 后）：① 给 R2303-A(ii) 的 $R_{a,b,c}(t)$ 符号公式并证"
    r"其系数非负，或对逐对 $\Delta_{ef}$ 建立同型递推，把 theta 一般长度升为定理；"
    r"② 把 R2303-A(i) 的逐对系数门从 theta 推广到一般 2-点割可分块（含 $K_4$ 型 3-连通核），"
    r"按 R2302-A(ii) 的 Liu 格式构造有限 fan 覆盖或证明紧性有限化；"
    r"③ 并行推进 $\bar\pi$ 与 $\mathcal D$ 的有效估计、$(U)$ 顶层计数比。"
    r"三项两轮无实质推进则全部筹码移到 $\delta_{\rm H}\le C$ 的结构证明。"
    r"历史分层路线保留如下，不再作为主攻。"
)

REVIEW = (
    r"R2303 弧审稿结论（顶刊审稿人对抗审查，增量）。档次：theta 逐对系数门加精确归纳递推"
    r"候选加独有性修正，属方法论与证据级增量，不含 P1a 定理，期刊档次不变（二区）；"
    r"若 R2303-A(ii) 的符号递推闭合，则得到一般 theta 块的无条件定理，可升为可发表短讯。"
    r"硬伤清单：① R2303-A(i) 的 $474$ 对是有限门，不得写成「theta 块逐对 Kahn 已证」；"
    r"配合 R1712 的 1-和闭包结论也只在门内成立，且 1-和归纳本身是严格代数（R2301-A(vi)），"
    r"门只负责每块。② R2303-A(ii) 的三个 $\lambda$ 与 $62$ 例宽网格仍是 `COMPUTATIONALLY_VERIFIED`，"
    r"$R_{a,b,c}$ 的符号公式与正性证明缺失，不得把「递推候选」写成定理。③ theta 块仍是 "
    r"2-可分的特例，远非 ER 2-核 3-连通核；平均版到逐对、逐对到 ER whp 仍是两道独立 GAP。"
    r"④ R2303-A(iii) 明确 R1713 已覆盖 cactus，若手稿把 R2301-A(vi) 写成新定理将被否；"
    r"须按本条收窄 novelty。⑤ Liu 文为未审稿预印本、标 `UNVERIFIED`，一手笔记只作方法"
    r"复核，不作结论引用。升档路径：① $R_{a,b,c}$ 符号证明；② 一般 2-点割可分块的"
    r"逐对系数证书与有限 fan 覆盖；③ 从块证书经局部弱收敛提升到 ER whp。"
    r"改进以通过本审查为准，不以「与证书一致」为准。"
)

README_ADD = (
    r"- `cert/r2302_theta_pairwise.py` / `r2302_theta_induction.py` — R2303-A：theta "
    r"$19$ 块 $474$ 边对逐对系数零负、平均版 $S_\theta$ 的 $t(1+t)$ 型精确归纳递推候选；"
    r"`reference/liu_2611.00100_method_note.md` 为 Liu v2 一手全文复核笔记。"
)

NEW_LATEST = (
    r"最新 R = R2303-A。**靶心收窄**：R2302-A 把证明格式定为有限凸锥 fan 加逐 cell 显式"
    r"系数证书后，R2303-A(i) 在 $19$ 个 theta 块 $474$ 个边对上给出逐对系数级 Kahn 零负门"
    r"（超出 R1713 的 SP/cactus 领域），R2303-A(ii) 找到平均版 $S_\theta$ 的 "
    r"$\lambda=t(1+t)$ 型精确归纳递推候选（$15$ 选 $3$、$62$ 例宽网格全正），"
    r"R2303-A(iii) 把 R2301-A(vi) 的独有性收窄为显式系数证书与 theta 推广（cactus 结论已由 R1713 覆盖）。"
)

NEW_NET = (
    r"净结论：全部路线失败有统一根源——层混合方差项、跨项相消的 $\mathbb F_2$ 守恒律与"
    r"值级/系数级量词错配未被方法承担；R2302-A(ii) 把「组合桶而非凸锥 fan」定位为证书不闭的"
    r"坐标原因，R2303-A(ii) 的 $t(1+t)$ 递推给出从有限门到一般 theta 的归纳骨架。"
    r"R2300-A(i) 的全协方差分解（$602$ 边对精确）、Gupta $\Delta(n)$ 的 $-\operatorname{Var}(m)$、"
    r"R2301-A(iii) 的值级正但受限 SOS 不可表示、R2301-A(vi)/R2303-A(i) 的 Turán 型精确相消"
    r"与逐对系数门是同一对象的五个面。$(L)$ 侧保留熵恒等式 $\log N_K=[\log\binom nK"
    r"+K\log\bar\pi]-\mathcal D$、方差超可加性与全 $L$ 显号证书；$(U)$ 仍未动。"
)

NEW_NEXT = (
    r"下一动作（唯一化，R2303-A(ii)）：① 给 $R_{a,b,c}(t)$ 符号公式并证系数非负，或对逐对 "
    r"$\Delta_{ef}$ 建同型递推，把 theta 一般长度升为定理；② 把逐对系数门推广到一般 2-点割"
    r"可分块，按 Liu 格式构造有限 fan 覆盖或证明紧性有限化；③ 并行推进 $\bar\pi$ 与 "
    r"$\mathcal D$ 的有效估计、$(U)$ 顶层计数比。两轮无实质推进则把筹码移到 $\delta_{\rm H}\le C$。"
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

    for pre, new in (("最新 R = R2302-A。", NEW_LATEST),
                     ("净结论：全部路线失败有统一根源", NEW_NET),
                     ("下一动作（唯一化，R2302-A(iii)）：", NEW_NEXT)):
        i, _ = one(lines, pre)
        lines[i] = new

    # in-situ novelty correction on R2301-A(vi)
    i, l = one(lines, "**R2301-A(vi)（圈块 Turán 型全正证书")
    lines[i] = l + "R2303-A(iii) 已把本条的 cactus 结论归位为 R1713 的已证领域，增量收窄为显式系数证书、加权三矩口径与 theta 推广。"

    # append ONE R block after the R2302 diff line
    i, _ = one(lines, "(Δ行 +7, ΔB +5589)")
    lines.insert(i + 1, "")
    for k, blk in enumerate((R_I, R_II, R_III, R_IV)):
        lines.insert(i + 2 + k, blk)
    lines.insert(i + 6, PLACE)
    diff_idx = i + 6

    # 10.5 queue
    i, _ = one(lines, "当前队首（2026-11-06，R2302-A 后）：")
    lines[i] = QUEUE
    # 11.2 correction
    i, _ = one(lines, "独有性修正（R2303-A(iii)）：") if any(
        x.startswith("独有性修正（R2303-A(iii)）：") for x in lines) else (None, None)
    if i is None:
        i, _ = one(lines, "撤回（R2301-A(iv)）：")
        lines.insert(i + 1, RETRACT)
    # 11.6 review
    i, _ = one(lines, "R2302 弧审稿结论（顶刊审稿人对抗审查，增量）。")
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
    assert len([l for l in lines if l.startswith("**R2303-A(")]) == 4
    assert PLACE not in text
    with io.open(DOC, "w", encoding="utf-8", newline="\n") as fh:
        fh.write(text)

    rl = open(IDX, "rb").read().decode("utf-8").split("\n")
    assert not any(x.startswith("- `cert/r2302_theta_pairwise.py`") for x in rl)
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
