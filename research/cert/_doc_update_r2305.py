# -*- coding: utf-8 -*-
"""R2305 atomic update: completing-square identity, two theta no-gos, fix."""
import io
import os
import shutil

DOC = "随机图去环数.md"
IDX = "research/README.md"
BACK = "logs/backups/decycling_pre_r2305.md"
PLACE = "(__DL10__,__DB10__)"

R_I = (
    r"**R2305-A(i)（completing square 恒等式与两类 $\theta$ 的系数级 no-go；PROVED-恒等式加精确门）**："
    r"对任意 $\theta$，配方恒等式 $Q_{ef}=N_eN_f-AN_{ef}=(N_e-\theta A)(N_f-\theta A)"
    r"-A\,P_2$、$P_2=N_{ef}-\theta(N_e+N_f)+\theta^2A$ 严格成立（sympy 对一般符号 $\theta$ "
    r"展开残差 $0$；$A=\sum_Ft^{\vert F\vert}$、$N_e=\sum_{F\ni e}t^{\vert F\vert-1}$、"
    r"$N_{ef}=\sum_{F\ni e,f}t^{\vert F\vert-2}$）。若 $N_e=N_f$（平方项值级非负）、"
    r"$A\succeq_{\rm coeff}0$ 且 $P_2\preceq_{\rm coeff}0$，则 $Q_{ef}\ge0$ 值级，"
    r"这正是 Liu 型 $R+\sum W_\nu B_\nu$ 证书。"
    r"门：`r2305_completing_square.py`/JSON 在 $33$ 例（圈 $L=3..8$、theta $8$ 组、"
    r"$K_{m,n}$ $5$ 组）上搜常数有理 $\theta\in[-3,3]$（分母 $1..16$ 网格）使 "
    r"$P_2$ 系数全 $\le0$，命中 $0$；`r2305_theta_poly.py`/JSON 在 $27$ 例上搜线性 "
    r"$\theta=\alpha+\beta t$（$\alpha,\beta\in[-2,2]$ 步长 $1/4$），命中 $0$；"
    r"同时报 $N_e=N_f$ 对称性诊断。判读：这是**对所列证书格式**（整体 GF、系数级 "
    r"$P_2\le0$、常数或线性 $\theta$）的 no-go，不否证配方恒等式，也不否证 Kahn。"
)

R_II = (
    r"**R2305-A(ii)（机制诊断与可判定修复方向；文献复核）**：Cao arXiv:2610.36749v1 的配方"
    r"成功依赖三要素：① **条件化**（固定 $H=G-W$ 后的连通扩张计数 $j^H$，非整体 GF）；"
    r"② **值级** $P_2=j_{ef}^H-2\theta j_e^H+\theta^2j^H<0$（$t=1$），非系数级；"
    r"③ $\theta=(2-2^{1-m}-2^{1-n})^{-1}$ 作用在条件化计数上。R2305-A(i) 用整体 GF、"
    r"系数级 $\le0$、常数或线性 $\theta$，三者均更强或不同口径，故失败是**口径错配**而非"
    r"方法无效。三条可判定修复：① 把配方提升到 Liu 格式 $Q=R+\sum_\nu W_\nu B_\nu$，"
    r"允许 $P_2$ 的少数正系数由加权平方或 Schur 核补偿，转为**加权 SOS LP**；"
    r"② 按局部类型条件化后搜 $\theta$（Cao 原版迁移）；③ 值级 $t=1$ 配方须规避"
    r"$\theta=N_e(1)/A(1)$ 的重言式（此时 $P_2(1)=-Q(1)/A(1)$，循环引用）。"
    r"与旧结论关系：把 R2304-A(ii) 的「有限有理 $\theta$ 证书搜索」靶心从常数 $\theta$ "
    r"移到条件化加加权证书，并解释 §11.6 R2304 硬伤②的具体失败机制。"
)

R_III = (
    r"**R2305-A(iii)（ER 2-核局部类型有限化；框架陈述）**：$\mathbb G(n,c/n)$ 的 2-核度剖面为"
    r"截断 Poisson（§3.1），Poisson 尾给 $\mathbb E[\#\{\deg>K\}]\le n\exp(-K\log(K/c)+O(K))$；"
    r"取 $K=\Theta(\log n/\log\log n)$ 则 whp 无高度顶点，局部球类型数 $\le e^{o(n)}$（亚指数），"
    r"故对 $\frac1n\log$ 率而言 fan 由固定截断 $K$ 的有限型覆盖、尾误差 $O(e^{-K\log K})$。"
    r"判读：把 R2302-A(iii)/R2304-A(iii) 的「3-连通核类型无限」GAP 降为「类型数亚指数、"
    r"率误差可控」，配合 R1712 分块局部化与集中性给出从逐图值级到 ER whp 的路径；"
    r"但**未给率误差的严格界**，且 $\theta$ 族随类型增长仍需按类型分组搜证书，"
    r"是框架而非定理。P1a 仍需 $(U)$。"
)

KILL = (
    r"补充判死（R2305-A）：禁止在「整体 GF 加系数级 $P_2\le0$ 加常数或线性 $\theta$」口径下"
    r"继续搜配方证书（R2305-A(i) 在 $33$ 与 $27$ 例上零命中）；亦禁止把值级 "
    r"$\theta=N_e(1)/A(1)$ 的配方当证书（R2305-A(ii) 的重言式陷阱）。"
)

QUEUE = (
    r"当前队首（2026-11-06，R2305-A 后）：① 在圈与 theta 上做 Liu 型加权 SOS LP，"
    r"给 $Q=R+\sum W_\nu B_\nu$ 的显式有理 witness（允许 $P_2$ 少数正系数被补偿）；"
    r"② 按局部类型条件化后搜 $\theta$（Cao 原版迁移），先在 $K_{m,n}$ 上复核 "
    r"$\theta=(2-2^{1-m}-2^{1-n})^{-1}$ 的配方；③ 给 R2305-A(iii) 局部类型有限化的率误差"
    r"严格界，并并行推进 $\bar\pi$ 与 $\mathcal D$ 的有效估计、$(U)$ 顶层计数比。"
    r"三项两轮无实质推进则全部筹码移到 $\delta_{\rm H}\le C$ 的结构证明。"
    r"历史分层路线保留如下，不再作为主攻。"
)

REVIEW = (
    r"R2305 弧审稿结论（顶刊审稿人对抗审查，增量）。档次：配方恒等式、两条精确 no-go 与"
    r"局部类型有限化框架，属方法论与瓶颈刻画级增量，不含 P1a 定理，期刊档次不变（二区）；"
    r"若加权 SOS LP 给出显式 witness 才推进 $(L)$ 的逐对 Kahn。"
    r"硬伤清单：① 两条 no-go 只在有限 $\theta$ 网格与 $33$/$27$ 例上，不得写成"
    r"「配方证书不存在」；② 恒等式是初等代数（已符号验），但「存在 $\theta$ 使 "
    r"$P_2\preceq_{\rm coeff}0$」只是充分条件，其失败不蕴含 $Q_{ef}\ge0$ 失败；"
    r"③ 条件化迁移尚未在本课题执行，值级 $t=1$ 的重言式陷阱已识别但未给规避后的"
    r"非循环证书；④ R2305-A(iii) 只给 whp 定性与启发式尾估计，未给率误差严格界，"
    r"不得写成「fan 覆盖已解」；⑤ Cao/Liu 两份一手文献均为未审稿预印本，"
    r"标 `UNVERIFIED`，一手笔记只作方法复核、不作结论引用。"
    r"升档路径：① 加权 SOS LP 显式 witness；② 条件化 $\theta$ 证书；"
    r"③ 局部类型有限化的率误差严格界与逐对到 ER whp 的集中性。改进以通过本审查为准。"
)

README_ADD = (
    r"- `cert/r2305_completing_square.py` / `r2305_theta_poly.py` — R2305-A：配方恒等式 "
    r"$Q=(N_e-\theta A)(N_f-\theta A)-AP_2$ 的符号验证、常数与线性 $\theta$ 系数级 "
    r"$33$/$27$ 例零命中 no-go、条件化与加权 SOS 修复方向。"
)

NEW_LATEST = (
    r"最新 R = R2305-A。**配方靶心纠正**：R2304-A(ii) 的 completing square 恒等式 "
    r"$Q_{ef}=(N_e-\theta A)(N_f-\theta A)-AP_2$ 对任意 $\theta$ 严格成立（sympy 残差 $0$），"
    r"但 R2305-A(i) 在 $33$ 例常数有理 $\theta$ 与 $27$ 例线性 $\theta$ 上给出系数级 "
    r"$P_2\preceq0$ 的零命中 no-go；R2305-A(ii) 把失败归因于 Cao 的条件化加值级口径，"
    r"并把靶心移到 Liu 型加权 SOS LP 与条件化 $\theta$；R2305-A(iii) 给 ER 2-核局部类型"
    r"亚指数有限化框架，把 fan 覆盖 GAP 降为率误差可控。"
)

NEW_NET = (
    r"净结论：全部路线失败有统一根源——层混合方差项、跨项相消的 $\mathbb F_2$ 守恒律与"
    r"值级/系数级量词错配未被方法承担；R2302-A(ii) 定位「组合桶而非凸锥 fan」，"
    r"R2305-A(ii) 进一步定位「整体 GF 加系数级而非条件化加值级」。"
    r"R2300-A(i) 的全协方差分解、Gupta $\Delta(n)$ 的 $-\operatorname{Var}(m)$、"
    r"R2301-A(iii) 的值级正但受限 SOS 不可表示、R2301-A(vi)/R2303-A(i) 的 Turán 型相消与"
    r"逐对系数门、R2304-A(i) 的 $\vert S\vert=2$ 相消、R2305-A(i) 的配方 no-go 是同一"
    r"对象的多个面。$(L)$ 侧保留熵恒等式、方差超可加性与全 $L$ 显号证书；$(U)$ 仍未动。"
)

NEW_NEXT = (
    r"下一动作（唯一化，R2305-A(ii)）：① 在圈与 theta 上做 Liu 型加权 SOS LP，"
    r"给 $Q=R+\sum W_\nu B_\nu$ 显式有理 witness；② 按局部类型条件化后搜 $\theta$，"
    r"先在 $K_{m,n}$ 上复核 Cao 的 $\theta$ 配方；③ 给局部类型有限化的率误差严格界，"
    r"并并行推进 $\bar\pi$ 与 $\mathcal D$ 的有效估计、$(U)$ 顶层计数比。"
    r"两轮无实质推进则把筹码移到 $\delta_{\rm H}\le C$。并行靶不变："
    r"$3$-连通核 $Q(v)\succeq0$、fluid–Bethe 偏差 $0.041\theta_{RS}$。"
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

    for pre, new in (("最新 R = R2304-A。", NEW_LATEST),
                     ("净结论：全部路线失败有统一根源", NEW_NET),
                     ("下一动作（唯一化，R2304-A(iii)）：", NEW_NEXT)):
        i, _ = one(lines, pre)
        lines[i] = new

    i, _ = one(lines, "(Δ行 +7, ΔB +5941)")
    lines.insert(i + 1, "")
    for k, blk in enumerate((R_I, R_II, R_III)):
        lines.insert(i + 2 + k, blk)
    lines.insert(i + 5, PLACE)
    diff_idx = i + 5

    i, _ = one(lines, "补充判死（R2302-A）：")
    lines.insert(i + 1, KILL)
    i, _ = one(lines, "当前队首（2026-11-06，R2304-A 后）：")
    lines[i] = QUEUE
    i, _ = one(lines, "R2304 弧审稿结论（顶刊审稿人对抗审查，增量）。")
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
    assert len([l for l in lines if l.startswith("**R2305-A(")]) == 3
    assert PLACE not in text
    with io.open(DOC, "w", encoding="utf-8", newline="\n") as fh:
        fh.write(text)

    rl = open(IDX, "rb").read().decode("utf-8").split("\n")
    assert not any(x.startswith("- `cert/r2305_completing_square.py`") for x in rl)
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
