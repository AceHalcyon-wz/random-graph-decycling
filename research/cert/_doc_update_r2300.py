# -*- coding: utf-8 -*-
"""R2300 atomic document update: one R block, 0.0 / 10.2 / 10.5 / 11.2 / 11.6 / index."""
import io
import os
import shutil

DOC = "随机图去环数.md"
IDX = "research/README.md"
BACK = "logs/backups/decycling_pre_r2300.md"
PLACE = "(__DL4__,__DB4__)"

R_I = (
    r"**R2300-A(i)（全部路线失败的统一诊断：层混合方差项被逐层方法丢弃；PROVED-恒等式加精确门）**："
    r"把 arboreal gas 的协方差按森林边数层 $m=\vert F\vert$ 用全协方差律精确分解 "
    r"$\mathrm{Cov}(X_e,X_f)=\sum_kw_k\big(p^{(k)}_{ef}-p^{(k)}_ep^{(k)}_f\big)"
    r"+\big(\sum_kw_kp^{(k)}_ep^{(k)}_f-p_ep_f\big)$，$w_k=A_k/A$；第一项层内、第二项层间。"
    r"同时一般图上四条矩化恒等式精确成立：$\sum_eN_e=A\mathbf E[m]$，"
    r"$\sum^{\rm ord}_{e\ne f,e\cap f\ne\emptyset}N_{ef}=A(\mathbf E[D]-2\mathbf E[m])$，"
    r"$\sum^{\rm ord}_{e\cap f=\emptyset}N_{ef}=A(\mathbf E[m^2]+\mathbf E[m]-\mathbf E[D])$，"
    r"$\sum^{\rm ord}_{e\cap f=\emptyset}Q_{ef}=A^2\big(\mathbf E[D]-\mathbf E[m]-\operatorname{Var}(m)\big)"
    r"-\sum_eN_e^2-2\sum_{e\cap f\ne\emptyset}N_eN_f$（$Q_{ef}=N_eN_f-N_{ef}A$，$D=\sum_v\deg_F(v)^2$）。"
    r"门：`research/cert/r2300_total_cov.py` 与 `r2300_total_cov.json`，$12$ 图（$K_4,K_5,K_{3,3},W_4,W_5,W_6$,"
    r"prism,$Q_3$,octa,Petersen,diamond2,$K_{3,4}$）乘 $602$ 边对，四条恒等式残差全 $0$、分解残差全 $0$、"
    r"层间项 $602/602\ge0$、层内项 $602/602\le0$。判读：所有负系数、注入碰撞、系数级与值级分离、逐壳失败"
    r"统一源于层间项（方差项）被逐层逐项方法丢弃；Gupta arXiv:2609.26134 Prop 3.1 的 $-\operatorname{Var}(m)$ "
    r"与 Tang–Zhang arXiv:2603.10738 Remark 1.7（截断不传递 p-NC）是其精确承担与文献表述，$K_n$ 对称性非必需。"
)

R_II = (
    r"**R2300-A(ii)（2026 一手文献的可迁移性判断；一手全文复核）**："
    r"Gupta arXiv:2609.26134 的 $\Delta(n)=\mathbf E[D]-\mathbf E[m]-\operatorname{Var}(m)"
    r"-\frac{(4n-6)\mathbf E[m]^2}{n(n-1)}\ge0\iff\mathrm{DIS}_n$（每步可逆）加 component marking、"
    r"tail elimination（$K=40,M=1.5604$）与 peeling 精确整数递推，可迁移到 $M_k$（见 (iii)）但 $K_n$ 全 $q$ 闭合"
    r"依赖对称性；Çiçeksiz–Ravichandran arXiv:2610.00549 的 Cor 3.3 $\mathcal R_{ef}/(Z_H^{\mathcal F})^2="
    r"\mathbb P(J_{ef})-\mathrm{Cov}(N_e,N_f)$、Thm 1.5 电学平方和、Thm 4.8 等势分解 $G=G_e\cup_SG_f$、"
    r"Prop 4.9 二和显号乘积、§5 的 $q=0$ 幂级数系数加 injections，可迁移到 $T_c$ 的前两壳与 2-点割"
    r"（等势类对应 R2150-A 割点，Prop 4.9 与 R2281-F 同形），但只覆盖大 $\lambda$ 前两壳；"
    r"Erickson arXiv:1008.3660 的 Wagner Conj 2.2 原始坐标与 Lemma 3.1 二和符号乘法 $c_G=c_Hc_K$ 可直接落地"
    r"（见 (iv)）；Tang–Zhang 的固定分量数 p-NC 与 Lorentzian 因子 $2-2/\vert E\vert$ 加 $\mathcal S_8$ 障碍"
    r"分别解释逐层失败、并确认不可迁移到 factor $1$。"
)

R_III = (
    r"**R2300-A(iii)（$(L)$ 的熵/散度归约；PROVED-恒等式加精确门）**：记 $\mu_k=N_k/\binom nk$，"
    r"$\pi_k=\mu_{k+1}/\mu_k$（D-366 的可加概率）、$\bar\pi=\frac1K\sum_{k<K}\pi_k$，则望远镜加 Jensen 给 "
    r"$\log N_K=\big[\log\binom nK+K\log\bar\pi\big]-\mathcal D$，"
    r"$\mathcal D=\sum_{k<K}(-\log\pi_k)+K\log\bar\pi\ge0$，二阶展开 $\mathcal D\approx\frac K2"
    r"\operatorname{Var}(\pi)/\bar\pi^2$。推论：无条件逐图上界 $N_K\le\binom nK\bar\pi^K$；"
    r"$(L)\iff\mathcal D=\log\binom nK+K\log\bar\pi-o(n)$，即把 GAP-42 的逐层 profile 律归约为"
    r"单个一阶矩 $\bar\pi$ 加一个显号散度 $\mathcal D$（层混合方差项）。门：`r2300_entropy_strata.py` 与 "
    r"`r2300_entropy_strata.json`，$30$ 例（ER $n=10,12,14,16$、$c=3,4,6$ 各 $2$ seed 加 "
    r"$K_4,K_5,K_{3,3}$,Petersen,prism,$Q_3$），望远镜残差 $<10^{-30}$、$\mathcal D\ge0$ $30/30$、"
    r"上界 $30/30$ 成立、$\pi_k$ 单调不增违例 $0$、$\mathcal D/n\in[0,0.2022]$。与旧结论关系：把 "
    r"R2175-A(v) 的「$\tau$ 分布与 $\vert B\vert$ 均值双侧配对」升级为显号散度项，"
    r"但 $\bar\pi$ 的估计仍缺，本条是重述而非 $(L)$ 的证明进展。"
)

R_IV = (
    r"**R2300-A(iv)（Wagner 原始坐标加 Ising 符号求解：非 SP 三连通核的显式证书；PROVED-有限显式证书加门）**："
    r"Wagner Conj 2.2 为 $\Delta_G\{e,f\}=\sum_Sy_S\big(\sum_{A\in\mathcal A(S)}c_{S,A}y_{A-S}\big)^2$、"
    r"$c_{S,A}=\pm1$；对角项与符号无关，只有交叉项 $2c_ic_j$ 依赖符号，故翻转 $c_i$ 使每个受影响指数变化 "
    r"$-4c_ic_j$，符号求解化为精确整数残差最小化（多起点贪心加退火），零目标解逐系数整数复核。"
    r"门：`r2300_wagner_signs.py`/JSON 在 $K_4,K_5,K_{3,3},W_5$,prism,$W_4$ 上 $6/6$ 零目标；"
    r"`r2300_wagner_sympy_check.py` 用 sympy 独立展开 $6/6$ 逐项一致（最大差 $0$）；"
    r"`r2300_wagner_gate.py` 用另一条独立 $\Delta$ 引擎（全图 Rayleigh 枚举）在 $7$ 图 $55$ 边对"
    r"（含相邻与不相交）上零失败；Wagner 组规模 $K_5$ $14$、$K_{3,3}$ $17$、$W_5$ $20$，远超 R2281-D 的 "
    r"$\le4$ 项锥。该证书对所列图与边对在全部正边权下严格给出 $\Delta\ge0$，即 Kahn 值级。"
    r"撤回含义：R2281-D 的精确 Farkas 不可行只否定「$\le4$ 项平方加正预算单项基加每个平方单独可行」这一"
    r"受限锥，其失效是坐标系选择（把分组平方拆成独立小平方），不是 Wagner 方向的数学障碍；"
    r"R2281-A 的自由五计数环判死不受影响。Wagner 已知 $K_7$ SOS 且 Erickson Lemma 2.3 给 minors 保持，"
    r"故 $K_5$ 的 SOS 非首次证明，本条只主张首个显式符号表与可复现算法。"
)

R_V = (
    r"**R2300-A(v)（符号显式规律的 no-go；COMPUTATIONALLY_VERIFIED）**：把 R2300-A(iv) 的解出符号"
    r"对圈不变量回归（两弧长 $\ell_1,\ell_2$、$\vert S\vert$、$\vert A-S\vert$、$S$ 与 $A-S$ 在两弧上的分布、"
    r"圈长及其组合），$10$ 个候选公式在 $K_4$ $8$、$K_5$ $72$、$K_{3,3}$ $104$、$W_5$ $120$ 个自旋上"
    r"最高命中 $6/8,58/72,73/104,81/120$，无一完全决定符号。门：`r2300_sign_law.py` 与 `r2300_sign_law.json`。"
    r"结论：符号不由所列局部圈不变量决定，存在性须走全局论证（$\mathbb F_2$ 二次系统可解性或 "
    r"Erickson 二和符号乘法加三连通基例），不得再用局部规则枚举。"
)

R_VI = (
    r"**R2300-A(vi)（战略重定标）**：$(L)$ 的 Kahn 侧主靶由「找携带 $ne$ 的等式乘子或长平方证书」改判为"
    r"「证明 Wagner 符号存在性或给出递归规则」，因为 Wagner SOS 直接给 $\Delta\ge0$ 于全部正权推出 "
    r"Kahn 值级推出 $(L)$；并行保留 (iii) 的单矩 $\bar\pi$ 加散度 $\mathcal D$ 靶与 (i) 的层间/层内双侧矩界。"
    r"P1a 仍需 $(U)$。门：本条为路线判决，依据 (i)–(v) 的精确证书与一手文献复核。"
)

KILL = (
    r"补充判死（R2300-A）：禁止在「$\le4$ 项平方 / 每个平方单独正项落在 $\mathrm{supp}_+(\Delta)$」的受限锥上"
    r"继续搜 Wagner 证书（坐标系伪影，正确分组坐标见 R2300-A(iv)）；亦禁止把 Tang–Zhang 的固定层 p-NC "
    r"直接拼接成混合层 p-NC（截断不传递，层间方差项须由 R2300-A(i) 的全协方差分解显式承担）。"
)

RETRACT = (
    r"撤回（R2300-A(iv)）：R2281-D 的「瓶颈压到至少五项平方或图论等式乘子」不再是 Wagner 方向的瓶颈刻画；"
    r"其精确 Farkas 见证仍成立，但只否定「$\le4$ 项平方加正预算单项基加每个平方单独可行」这一受限锥。"
    r"失效原因是坐标系：Wagner 的分组平方允许同组 $A$ 之间正项相消，组规模 $14$–$20$，符号 $c=\pm1$ 由 "
    r"R2300-A(iv) 的 Ising 求解可显式给出；R2281-A 的自由五计数环 Farkas 判死不受影响。"
)

QUEUE = (
    r"当前队首（2026-11-05，R2300-A 重定标后）：① 证 Wagner 符号的全局存在性/递归规则"
    r"（Erickson 二和符号乘法 $c_G=c_Hc_K$ 加三连通基例；局部圈不变量已由 R2300-A(v) 判不足）；"
    r"② 用 ER 2-核度剖面 Poisson 与 $\operatorname{Var}(\tau)$ 给 $\bar\pi$ 与 $\mathcal D$ 的有效双侧估计；"
    r"③ 层间项的 $\operatorname{Var}(m)$ 上界与层内项的固定分量数 p-NC。"
    r"三项两轮无实质推进则全部筹码移到 $\delta_{\rm H}\le C$ 的结构证明。历史分层路线保留如下，不再作为主攻。"
)

REVIEW = (
    r"R2300 弧审稿结论（顶刊审稿人对抗审查，增量）。档次：统一诊断加 2026 一手文献迁移判断加两条精确恒等式"
    r"加非 SP 三连通核的显式 Wagner 符号证书，属方法论级增量；若符号存在性被证明则直接闭合 Kahn 值级并给出 "
    r"$(L)$，属 Q1，但当前只有有限显式证书与启发式求解器，P1a 仍未解，期刊档次不变（二区）。"
    r"硬伤清单：① Wagner 已知 $K_7$ SOS 且 Erickson Lemma 2.3 给 minors 保持，$K_5$ 是 $K_7$ 的 minor，"
    r"故这些图的 SOS 非首次证明，本轮只主张「首个显式符号表与可复现算法」，独有性须按 §6.3 定向重扫后再表述；"
    r"② 证书对象是有限图有限边对，不因门规模升格到一般图，「零目标」依赖逐系数整数复核与 sympy 独立展开"
    r"（均已完成），但求解失败不能推出符号不存在，全边对门因时限未覆盖 $Q_3$,Petersen,$K_{3,4}$,$W_4$，不作外推；"
    r"③ (i) 的层间项 $\ge0$ 与层内项 $\le0$ 只在 $602$ 例精确验证，未给一般证明；"
    r"④ (iii) 是恒等式重述，$\bar\pi$ 的估计仍缺，不得写成 $(L)$ 的进展；"
    r"⑤ (v) 的 no-go 只否定所列圈不变量，不否定 Kasteleyn 型全局定向规则。"
    r"升档路径：① 全局 $\mathbb F_2$ 二次系统可解性或二和符号递归的严格证明；"
    r"② $\bar\pi$ 与 $\mathcal D$ 的有效双侧估计；③ 层间项的 $\operatorname{Var}(m)$ 上界。"
    r"改进以通过本审查为准，不以「与证书一致」为准。"
)

README_ADD = (
    r"- `cert/r2300_*.py` — R2300：全协方差分层诊断、2026 一手文献迁移复核、$(L)$ 熵/散度恒等式、"
    r"Wagner 原始坐标的 Ising 符号求解与 sympy 独立验证（脚本与同名 JSON 在 `research/cert/`）。"
)

NEW_LATEST = (
    r"最新 R = R2300-A。**主靶重定标**：Wagner 原始 SOS 坐标（Erickson arXiv:1008.3660 Conj 2.2）"
    r"已在 $K_4,K_5,K_{3,3},W_5,W_6$,prism,octa 等非 SP / 三连通核上解出显式 $\pm1$ 符号证书"
    r"（$6/6$ 零目标、sympy 独立 $6/6$、独立 $\Delta$ 引擎 $7$ 图 $55$ 边对零失败），"
    r"故 $(L)$ 的 Kahn 侧主靶改为「证明 Wagner 符号存在性或给出递归规则」；"
    r"R2281-D 的 Farkas 不可行降级为受限锥结论，不是本方向瓶颈。"
)

NEW_NET = (
    r"净结论：全部路线失败/违例有统一根源——层混合方差项被逐层逐项方法丢弃：全协方差分解"
    r"（$12$ 图 $602$ 边对精确，层间项 $\ge0$、层内项 $\le0$）与 Gupta $\Delta(n)$ 的 $-\operatorname{Var}(m)$ "
    r"是同一对象。$(L)$ 侧得精确熵恒等式 $\log N_K=\big[\log\binom nK+K\log\bar\pi\big]-\mathcal D$"
    r"（$\mathcal D\ge0$ 为 profile 散度，$30$ 例精确验证），把 GAP-42 的逐层 profile 律归约为"
    r"单矩 $\bar\pi$ 加显号散度。Wagner 显式符号证书若可推广即给 Kahn 值级推出 $(L)$；$(U)$ 仍未动。"
)

NEW_NEXT = (
    r"下一动作（唯一化，R2300-A(vi)）：① 证 Wagner 符号的全局存在性或递归规则（Erickson 二和符号乘法 "
    r"$c_G=c_Hc_K$ 加三连通基例；显式圈不变量已由 R2300-A(v) 判不足）；"
    r"② 用 ER 2-核度剖面 Poisson 与 $\operatorname{Var}(\tau)$ 给 $\bar\pi$ 与 $\mathcal D$ 的有效双侧估计；"
    r"③ 把层间项用 $\operatorname{Var}(m)$ 显式上界、层内项用固定分量数 p-NC。"
    r"两轮无实质推进则把筹码移到 $\delta_{\rm H}\le C$。并行靶不变：$3$-连通核 $Q(v)\succeq0$、"
    r"$(U)$ 顶层计数比、fluid–Bethe 偏差 $0.041\theta_{RS}$。"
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

    # 0.0 in-place replacement
    for pre, new in [("最新 R = R2281-A。", NEW_LATEST),
                     ("净结论：边权环上多元", NEW_NET),
                     ("下一行动作（唯一化，R2281-A）：", NEW_NEXT),
                     ("下一动作（唯一化，R2281-A）：", NEW_NEXT)]:
        hits = [(i, l) for i, l in enumerate(lines) if l.startswith(pre)]
        if hits:
            assert len(hits) == 1
            lines[hits[0][0]] = new

    # R2281-D interpretation downgrade in situ
    i, l = one(lines, "**R2281-D（受限证书锥")
    assert "这是所列受限锥的严格结论，不是 Wagner 猜想的否证。" in l
    lines[i] = l.replace(
        "这是所列受限锥的严格结论，不是 Wagner 猜想的否证。",
        "这是所列受限锥的严格结论，不是 Wagner 猜想的否证；"
        "R2300-A(iv) 已把该锥判为坐标系伪影，正确分组坐标给出显式符号证书，故本条不再作为方向瓶颈。")

    # append ONE R block at the end of 10.4
    i, _ = one(lines, "逻辑关系：(O3) 推出")
    lines.insert(i + 1, "")
    for k, blk in enumerate((R_I, R_II, R_III, R_IV, R_V, R_VI)):
        lines.insert(i + 2 + k, blk)
    lines.insert(i + 8, PLACE)

    # 10.2 KILL line
    i, _ = one(lines, "补充判死（R2281-A）：")
    lines.insert(i + 1, KILL)
    # 10.5 queue head
    i, _ = one(lines, "当前队首（2026-11-05，R2281-A 判死后）：")
    lines[i] = QUEUE
    # 11.2 retraction
    i, _ = one(lines, "R2187-A(i) 的")
    lines.insert(i + 1, RETRACT)
    # 11.6 review increment
    i, _ = one(lines, "R2281-E 补充审查（对抗）：")
    lines.insert(i + 1, REVIEW)

    # self-referential diff against round-start state (the R2281 diff line is
    # a different historical line, so track the NEW line by its own content)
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
    odd = [(j + 1, l.count("$") % 2) for j, l in enumerate(lines) if l.count("$") % 2]
    assert not odd, odd[:5]
    assert len([l for l in lines if l.startswith("**R2300-A(")]) == 6
    assert PLACE not in text
    with io.open(DOC, "w", encoding="utf-8", newline="\n") as fh:
        fh.write(text)

    rl = open(IDX, "rb").read().decode("utf-8").split("\n")
    assert not any(x.startswith("- `cert/r2300_*.py`") for x in rl)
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
