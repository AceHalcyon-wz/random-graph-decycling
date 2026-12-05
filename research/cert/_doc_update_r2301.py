# -*- coding: utf-8 -*-
"""R2301 atomic document update: value/coefficient separation + target correction."""
import io
import os
import shutil

DOC = "随机图去环数.md"
IDX = "research/README.md"
BACK = "logs/backups/decycling_pre_r2301.md"
PLACE = "(__DL6__,__DB6__)"

R_I = (
    r"**R2301-A(i)（$Q_3$ 障碍不否证 Kahn：值级与受限 SOS 的分离；COMPUTATIONALLY_VERIFIED）**："
    r"$Q_3$ 不交边对 $(e,f)=(0,5)$ 的 $\Delta$ 共 $7167$ 项含 $750$ 个负单项；在 $20000$ 个 "
    r"log-正态正权采样点上用 log-sum-exp 做正负和符号分离（避免两大巨量相消、系数全为整数），"
    r"$\Delta\ge0$ 零负实例，最小相对余量 $0.1205$（$\log$ 正负和之差最小 $0.2422$）；"
    r"对照 $K_4,K_5,K_{3,3},W_5$ 首对余量 $0.0136,0.0092,0.0676,0.0531$。"
    r"判读：R2300-A(vii) 的 $\mathbb F_2$ 奇偶障碍是 Wagner 原始 $\pm1$ 符号形式的，不是 Kahn "
    r"值级的；该障碍边对反而远离紧点。门：`r2301_kahn_value.py` 与 `r2301_kahn_value.json`，"
    r"$5$ 图乘 $20000$ 点、$\sigma=3$、seed 由边对确定。"
)

R_II = (
    r"**R2301-A(ii)（障碍不是分组范围；COMPUTATIONALLY_VERIFIED 加 no-go）**：按 Erickson "
    r"Definition 2.1 的另一种读法，允许 $A\cup\{e,f\}$ 有两个独立圈、只要求含 $S\cup\{e,f\}$ 的圈唯一，"
    r"用 BFS 枚举全部简单圈构造 v2 分组：$K_4$ 与 R2300 的 v1 一致（$7$ 组 $8$ 自旋、GF(2) 相容），"
    r"但 $K_5,K_{3,3},Q_3$ 的 (C1) 整数性分别失败 $234/370/6502$ 例、(C2) 仍不相容。"
    r"判读：放宽分组破坏对角项与 $\Delta$ 的逐项匹配，故 $\mathbb F_2$ 障碍不是漏掉 rank-2 成员造成的；"
    r"v1 的分组更接近 Wagner 原式。门：`r2301_wagner_v2.py` 与 `r2301_wagner_v2.json`，$4$ 图，"
    r"双分组实现（DSU 路径与 BFS 秩法）已由 R2300 对撞。"
)

R_III = (
    r"**R2301-A(iii)（弱 Wagner SOS 的三重不可行与残差定量；COMPUTATIONALLY_VERIFIED）**：把 $\pm1$ "
    r"放宽为任意实系数 $q_{S,A}$，则 $\Delta=\sum_Sy_S\big(\sum_Aq_Ay_{A-S}\big)^2+R$、"
    r"$R\succeq_{\rm coeff}0$ 等价于按 $S$ 分组的 PSD Gram 可行性。(a) 对角占优 Gram（PSD 的充分条件）"
    r"精确 LP：$1120$ 个对角变量、$10368$ 个非对角、$29023$ 条约束，有理化守门，HiGHS 判不可行；"
    r"(b) 一般实系数分组平方用解析梯度 L-BFGS-B 六起点最小化精确多项式残差，相对残差稳定在 "
    r"$5.521\times10^{-5}$（loss $5.266$、$\Vert\Delta\Vert_2=308.83$），六起点一致、"
    r"$q\in[-1.078,1.078]$，零残差不可达。判读：$Q_3$ $(0,5)$ 是「值级正（余量 $12\%$）但受限分组 "
    r"SOS 锥内不可表示」的分离实例，即 Hilbert 17th 型（非负多项式不必是 SOS）在本课题的具体出现。"
    r"门：`r2301_weak_wagner_lp.py`/JSON、`r2301_wagner_sdp.py`/JSON。诚实项：(a) 只否定对角占优 Gram、"
    r"(b) 是数值局部优化，均不否定一般 PSD Gram 的存在性，更不构成 Wagner 猜想的反例。"
)

R_IV = (
    r"**R2301-A(iv)（靶心纠正与值级矩框架；路线判决）**：R2300-A(vi) 把 $(L)$ 主靶定为「证 Wagner "
    r"符号存在性」是靶心错误：Wagner 型 SOS 是 $\Delta\ge0$ 的充分非必要条件，(iii) 给出分离实例、"
    r"(i) 给出值级仍成立，§11.2 同轮撤回该重定标。量词对齐：$(L)$ 是 $\mathbb G(n,c/n)$ 上 whp 的"
    r"值级陈述，Kahn $k=2$ 是全图全 fugacity 的值级陈述，Wagner SOS 是系数级平方和陈述；"
    r"全部系数级障碍（R2281-A 自由环 Farkas、R2281-D 锥不可行、R2300-A(vii) GF(2)）都源于把充分证书"
    r"误当必要对象。新框架（Gupta 三段式迁到 ER）：① 用 R2300-A(i) 的一般图矩恒等式把 "
    r"$\sum_{\rm disjoint}Q_{ef}=A^2(\mathbf E[D]-\mathbf E[m]-\operatorname{Var}(m))"
    r"-\sum_eN_e^2-2\sum_{\rm 共顶点}N_eN_f$ 写成显号方差项；② 在 ER 2-核配置模型（度剖面截断 "
    r"Poisson）上用局部树化渐近算 $\mathbf E[m],\mathbf E[D],\operatorname{Var}(m)$ 与 $N_e$ 二阶矩的 "
    r"$\frac1n\log$ 率有效双侧界；③ 有限 $n$ 用精确谱门覆盖。该框架绕过全部系数级与符号级障碍，"
    r"直接对准 $(L)$ 的量词且不依赖 $K_n$ 对称性。与旧结论关系：把 R2300-A(ii) 的迁移判断具体化为"
    r"值级矩不等式路线，撤回 R2300-A(vi) 的 SOS 主靶，R2300-A(iii) 的熵/散度归约保留为并行靶；"
    r"第②步尚未执行，本条是判据而非 $(L)$ 的结论。"
)

KILL = (
    r"补充判死（R2301-A）：禁止把 Wagner 型分组平方和（或其 $\pm1$ 符号、GF(2) 相容性、对角占优 "
    r"Gram）当作 $(L)$ 的必要对象或主靶；R2301-A(i)/(iii) 已给出值级正而受限 SOS 不可表示的分离。"
    r"亦禁止把 v2 的 rank-2 分组当作 R2300-A(vii) 障碍的修正（R2301-A(ii) 判否）。"
)

RETRACT = (
    r"撤回（R2301-A(iv)）：R2300-A(vi) 的「$(L)$ 的 Kahn 侧主靶改为证明 Wagner 符号存在性或给出递归"
    r"规则」作废，改判为值级矩不等式路线（ER 2-核配置模型的 $\mathbf E[D]$、$\operatorname{Var}(m)$ 与 "
    r"$N_e$ 二阶矩有效双侧估计）；R2300-A(vii) 的 $\mathbb F_2$ 障碍不受影响，但仅属 Wagner 原始 "
    r"$\pm1$ 形式，不是 Kahn 值级的障碍。"
)

QUEUE = (
    r"当前队首（2026-11-05，R2301-A 靶心纠正后）：① 在 ER 2-核配置模型上用局部树化与度剖面截断 "
    r"Poisson 给出 $\mathbf E[m],\mathbf E[D],\operatorname{Var}(m)$ 与 $\sum_eN_e^2$、"
    r"$\sum_{\rm 共顶点}N_eN_f$ 的 $\frac1n\log$ 率有效双侧界，使 R2301-A(iv) 的 "
    r"$\sum_{\rm disjoint}Q_{ef}$ 显号方差项为正；② 用集中性把平均版提升到逐对 whp；"
    r"③ 并行推进 R2300-A(iii) 的 $\bar\pi$ 与 $\mathcal D$ 估计、$(U)$ 顶层计数比。"
    r"三项两轮无实质推进则全部筹码移到 $\delta_{\rm H}\le C$ 的结构证明。历史分层路线保留如下，不再作为主攻。"
)

REVIEW = (
    r"R2301 弧审稿结论（顶刊审稿人对抗审查，增量）。档次：靶心纠正加值级/系数级分离的精确刻画，属方法论"
    r"级增量，不含 P1a 定理，期刊档次不变（二区）；若 R2301-A(iv) 第②步给出有效双侧率，才推进 $(L)$。"
    r"硬伤清单：① R2301-A(i) 的 $20000$ 点是采样证据而非严格值级证明，log-sum-exp 只避免数值相消，"
    r"不得升格为全权非负；② R2301-A(ii) 的 v2 分组是 Erickson Definition 2.1 的另一种读法而非原文定论，"
    r"$\mathcal A(S)$ 口径仍须按 §6.3 定向重扫 Wagner 原文；③ R2301-A(iii)(a) 只否定对角占优 Gram、"
    r"(b) 是六起点局部优化，均不能推出一般 PSD Gram 不存在，不得写成 Wagner 猜想的反例；"
    r"④ R2301-A(iv) 的第②步（ER 2-核矩的有效渐近估计）尚未执行，是判据而非结论，且「平均版为正」"
    r"不蕴涵逐对为正，集中性提升仍是独立 GAP；⑤ 值级与系数级分离在多变量多项式理论中已知，"
    r"novelty 只在本课题的具体出现与定量分离，不得宣称新数学定理。升档路径：① 执行第②步，"
    r"用项目 `degcond.py` 与定理 G 机器算 ER 2-核的 $\mathbf E[D]$、$\operatorname{Var}(m)$ 与 $N_e$ "
    r"二阶矩的率并给 $\sum Q_{ef}>0$ 的有效下界；② 把 Çiçeksiz–Ravichandran Cor 3.3 的 "
    r"crossing–covariance 分解在 ER 上用局部弱收敛算率；③ 用集中性把平均版提升到逐对 whp。"
    r"改进以通过本审查为准，不以「与证书一致」为准。"
)

README_ADD = (
    r"- `cert/r2301_*.py` — R2301：$Q_3$ 障碍边对的 Kahn 值级门、rank-2 分组 no-go、弱 Wagner "
    r"对角占优 Gram LP 与一般实系数分组平方残差、靶心纠正（脚本与同名 JSON 在 `research/cert/`）。"
)

NEW_LATEST = (
    r"最新 R = R2301-A。**靶心纠正**：R2300-A(vi) 把 $(L)$ 主靶定为「证 Wagner 符号存在性」已撤回；"
    r"R2301-A(i) 在 $Q_3$ 障碍边对上给出 $20000$ 个正权点零负实例、最小相对余量 $0.1205$，"
    r"R2301-A(iii) 给出该对值级正而受限分组 SOS 锥（$\pm1$ 符号、对角占优 Gram、一般实系数六起点优化）"
    r"均不可表示的分离。故 Wagner 型 SOS 是充分非必要的充分证书，全部系数级障碍是把充分证书误当必要对象。"
    r"主靶改为值级矩不等式路线（ER 2-核配置模型）。"
)

NEW_NET = (
    r"净结论：全部路线失败有统一根源——层混合方差项、跨项相消的 $\mathbb F_2$ 守恒律与值级/系数级"
    r"量词错配未被方法承担。R2300-A(i) 的全协方差分解（$602$ 边对精确）、Gupta $\Delta(n)$ 的 "
    r"$-\operatorname{Var}(m)$、R2301-A(iii) 的值级正但受限 SOS 不可表示是同一对象的三个面。"
    r"$(L)$ 侧保留熵恒等式 $\log N_K=[\log\binom nK+K\log\bar\pi]-\mathcal D$ 与新框架的显号方差项 "
    r"$\sum_{\rm disjoint}Q_{ef}=A^2(\mathbf E[D]-\mathbf E[m]-\operatorname{Var}(m))-\sum_eN_e^2"
    r"-2\sum_{\rm 共顶点}N_eN_f$（一般图精确恒等式）；$(U)$ 仍未动。"
)

NEW_NEXT = (
    r"下一动作（唯一化，R2301-A(iv)）：① 在 ER 2-核配置模型上用局部树化与度剖面截断 Poisson 给 "
    r"$\mathbf E[m],\mathbf E[D],\operatorname{Var}(m)$ 与 $N_e$ 二阶矩的 $\frac1n\log$ 率有效双侧界，"
    r"使 $\sum_{\rm disjoint}Q_{ef}$ 的显号方差项为正；② 用集中性把平均版提升到逐对 whp；"
    r"③ 并行推进 $\bar\pi$ 与 $\mathcal D$ 的有效估计、$(U)$ 顶层计数比。两轮无实质推进则把筹码移到 "
    r"$\delta_{\rm H}\le C$。并行靶不变：$3$-连通核 $Q(v)\succeq0$、fluid–Bethe 偏差 $0.041\theta_{RS}$。"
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

    for pre, new in (("最新 R = R2300-A（含 (vii) 修订）。", NEW_LATEST),
                     ("净结论：全部路线失败/违例有统一根源", NEW_NET),
                     ("下一行动作（唯一化，R2300-A(vii)）：", NEW_NEXT),
                     ("下一动作（唯一化，R2300-A(vii)）：", NEW_NEXT)):
        hits = [(i, l) for i, l in enumerate(lines) if l.startswith(pre)]
        if hits:
            assert len(hits) == 1
            lines[hits[0][0]] = new

    # R2300-A(vi) in-situ downgrade pointer
    i, l = one(lines, "**R2300-A(vi)（战略重定标）")
    lines[i] = l + "R2301-A(iv) 已把本条的 SOS 主靶撤回，改判值级矩不等式路线。"

    # ONE R block at end of 2.1
    i, _ = one(lines, "自由能缺口恒等式（无条件）")
    lines.insert(i + 1, "")
    for k, blk in enumerate((R_I, R_II, R_III, R_IV)):
        lines.insert(i + 2 + k, blk)
    lines.insert(i + 6, PLACE)

    # 10.2 KILL
    i, _ = one(lines, "补充判死（R2300-A）：")
    lines.insert(i + 1, KILL)
    # 10.5 queue
    i, _ = one(lines, "当前队首（2026-11-05，R2300-A(vii) 修订后）：")
    lines[i] = QUEUE
    # 11.2 retraction
    i, _ = one(lines, "撤回（R2300-A(iv)）：")
    lines.insert(i + 1, RETRACT)
    # 11.6 review
    i, _ = one(lines, "R2300 二次审查（对抗，增量）：")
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
    assert len([l for l in lines if l.startswith("**R2301-A(")]) == 4
    assert PLACE not in text
    with io.open(DOC, "w", encoding="utf-8", newline="\n") as fh:
        fh.write(text)

    rl = open(IDX, "rb").read().decode("utf-8").split("\n")
    assert not any(x.startswith("- `cert/r2301_*.py`") for x in rl)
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
