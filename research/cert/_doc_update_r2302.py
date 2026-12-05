# -*- coding: utf-8 -*-
"""R2302 atomic document update: theta closed form + Liu 2026.11 transfer."""
import io
import os
import shutil

DOC = "随机图去环数.md"
IDX = "research/README.md"
BACK = "logs/backups/decycling_pre_r2302.md"
PLACE = "(__DL7__,__DB7__)"

R_I = (
    r"**R2302-A(i)（theta 块的一般符号证书；PROVED-闭式加精确门）**：设 $\theta(\ell_1,\ell_2,\ell_3)$ 为 "
    r"$s,t$ 由三条内部不交路径连接的图，$A_i=t^{\ell_i}$、$B_i=(1+t)^{\ell_i}-t^{\ell_i}$（路径 $i$ "
    r"连通或不连通 $s,t$ 的森林 GF），则 $Z_\theta=B_1B_2B_3+\sum_iA_i\prod_{j\ne i}B_j$（至多一条路径连通，"
    r"否则成环）。对路径 $i$ 的任一边 $e$，$Z_{G/e}=t^{\ell_i-1}B_jB_k+\big[(1+t)^{\ell_i-1}"
    r"-t^{\ell_i-1}\big]W_i$、$W_i=B_jB_k+A_jB_k+B_jA_k$，与 $e$ 在路径上的位置无关（全取与不全取两类"
    r"分别要求其余路径零条或至多一条连通）。由 R2301-A(v)/(vi) 的加权三矩恒等式得 "
    r"$S_\theta(t):=\sum_{e\ne f}^{\rm ord}Q_{ef}(t)=(Z_\theta')^2-Z_\theta''Z_\theta"
    r"-\sum_i\ell_i\big(Z_{G/e}^{(i)}\big)^2$，是对任意 $(\ell_1,\ell_2,\ell_3)$ 成立的纯符号闭式、无需枚举。"
    r"门：`r2302_theta_closed.py` 与 `r2302_theta_closed.json`，$12$ 个 $(1,1,1)$ 到 $(2,4,4)$ 与暴力"
    r"森林枚举逐项残差 $0$；$31$ 个 $1\le\ell_1\le\ell_2\le\ell_3\le5$（总长 $\le12$）上 $S_\theta$ "
    r"系数全非负、零负例（`r2302_theta_turan.py`/JSON 另给 $9$ 例因式分解，最低次幂为两条最短路径长之和减 $2$）。"
    r"与旧结论关系：把 R2301-A(vi) 的圈块 Turán 证书推广到首类 2-连通非圈块，并给出 R2281-F 的 2-点割 "
    r"transport 在平均版三矩量上的显式形式；仍为平均版、非逐对，一般长度的系数正性未证。"
)

R_II = (
    r"**R2302-A(ii)（2026.11 一手文献的迁移判断；一手全文复核）**：Tianle Liu arXiv:2611.00100v2"
    r"（2026-10-26 提交、11-03 修订）证 $D_4$ 唯一最优四维格量化器：Voronoi 第二约化给三个 "
    r"full-dimensional secondary cones，闭包覆盖全部正定形式；每锥上二阶矩为齐次五次多项式，六个 "
    r"$P\ge0$ 用 $P=R+\frac1K\sum_\nu\operatorname{Av}_{H}(W_\nu B_\nu)$ 给证书（$R$ 非负系数、"
    r"$W_\nu$ 正系数整数多项式、$B_\nu=p_\nu^2$ 或 Schur cubic $\mathcal S_3$、$H$ 有限对称群、"
    r"$K$ 整数缩放），验证只需 $\binom{14}{5}=2002$ 个五次单项式的有限精确有理系数比较（零与正计数闭合、"
    r"最小正系数如 $1/10000$），搜索与验证分离、无外部系数文件、无浮点、边界由连续性覆盖。"
    r"**可迁移的是证明格式**：连续不等式到有限 fan（闭包覆盖）到每 cell 分段多项式到显式系数证书加群平均"
    r"到一变量包络与端点比较；本课题的 fan 候选是块割树与 2-点割分解（R1724-A/B、R2281-F 已给分段多项式"
    r"公式），R2301-A(vi) 的圈块归纳与 R2302-A(i) 的 theta 块正是该模板在图结构空间的实例。"
    r"不可迁移的是 $D_4$ 的 Gram 矩阵、Delaunay 三角剖分与 AM-GM 行列式界（本课题无此类不变量）。"
    r"判读：项目此前把分桶做成组合桶（类格、Hall 桶）而非凸锥 fan，故证书不闭；应先按几何 fan 切分参数空间"
    r"再逐 cell 给系数证书。该文为未审稿预印本、证书由作者自负，按 §6.3 标 `UNVERIFIED`"
    r"（作者/标题/年份/arXiv 编号已核）。与旧结论关系：把 R2300-A(ii) 的迁移判断扩展到 2026.11 一手文献，"
    r"并把 R2301-A(iv) 的 ER 2-核矩估计路线与 fan-证书路线并列，不推翻 R2301-A(iv)。"
)

R_III = (
    r"**R2302-A(iii)（战略增量与缺口；路线判决）**：R2301-A(iv) 第①步的「ER 2-核三矩率渐近估计」可替换为"
    r"更强格式：在 ER 2-核的块割树 fan 上写分段多项式 $Z$（R2281-F 的 $(Z^c)^k(Z^d)^{2-k}P_k$），"
    r"对每 cell 给 $R+\frac1K\sum\operatorname{Av}(W_\nu B_\nu)$ 型系数证书，用一变量包络闭合，"
    r"把渐近矩估计改为有限显式证书。执行缺口是 ER 2-核的**有限 fan 覆盖定理**：3-连通核的组合类型无限，"
    r"需给出有限化（局部类型紧性）或证明无限 fan 可由有限个证书模对称性覆盖，标 `GAP`；"
    r"此缺口与 R2301-A(iv) 第②步的平均到逐对提升相互独立。P1a 仍需 $(U)$。"
)

KILL = (
    r"补充判死（R2302-A）：禁止把「组合桶」（类格、Hall 桶、$(1,5)$ 类格）当作 Liu 型 fan 的替代；"
    r"R2302-A(ii) 给出正确格式（有限凸锥 fan 加逐 cell 显式系数证书）。亦禁止把 theta 网格上的系数正性"
    r"当作一般 $(\ell_1,\ell_2,\ell_3)$ 的定理（R2302-A(i) 仅为闭式加有限门）。"
)

QUEUE = (
    r"当前队首（2026-11-06，R2302-A 后）：① 给 $S_\theta\succeq_{\rm coeff}0$ 对一般 "
    r"$(\ell_1,\ell_2,\ell_3)$ 的符号证明（Turán 型恒等式加 $Z_{G/e}$ 精确相消），把 R2302-A(i) 从"
    r"有限门升为定理；② 构造 ER 2-核块割树的有限 fan 覆盖，或证明无限 fan 可由有限证书模对称性覆盖；"
    r"③ 把 fan-证书从平均版提升到逐对 Kahn，并并行推进 $\bar\pi$ 与 $\mathcal D$ 的有效估计、"
    r"$(U)$ 顶层计数比。三项两轮无实质推进则全部筹码移到 $\delta_{\rm H}\le C$ 的结构证明。"
    r"历史分层路线保留如下，不再作为主攻。"
)

REVIEW = (
    r"R2302 弧审稿结论（顶刊审稿人对抗审查，增量）。档次：theta 一般符号闭式加 2026.11 一手文献迁移判断，"
    r"属方法论级增量，不含 P1a 定理，期刊档次不变（二区）；若 R2302-A(iii) 的有限 fan 覆盖被证明，"
    r"才可能把 $(L)$ 的 Kahn 侧压成有限证书问题。硬伤清单：① R2302-A(i) 的一般长度系数正性只在 $31$ 例"
    r"网格验证，是 `COMPUTATIONALLY_VERIFIED` 而非定理，不得写成「theta 块平均版 Kahn 已证」；闭式本身"
    r"由三矩恒等式与 $Z_{G/e}$ 分类严格给出，$12$ 例 brute 对撞只作交叉验证。② R2302-A(ii) 的迁移是"
    r"格式类比：本课题缺 Voronoi 第二约化那样的有限 fan 分类（3-连通核组合类型无限），fan 覆盖是实质 GAP，"
    r"不得把「证明格式可迁移」写成「结论可迁移」。③ Schur cubic 与群平均是否适用于 arboreal gas 的块多项式"
    r"未验证，$\mathcal S_3$ 的非负性依赖变量排序假设，须逐 cell 核。④ 平均版仍不蕴涵逐对 Kahn，"
    r"theta 块远非 ER 2-核，不得写成 $(L)$ 的进展。⑤ Liu 论文为未审稿预印本，其六个证书由作者自负，"
    r"引用须标 `UNVERIFIED` 并按 §6.3 核原文表格。升档路径：① 一般 $(\ell_1,\ell_2,\ell_3)$ 的 "
    r"$S_\theta$ 符号证明；② ER 2-核有限 fan 覆盖或紧性有限化；③ 从平均版按局部弱收敛的度类型分解到逐对。"
    r"改进以通过本审查为准，不以「与证书一致」为准。"
)

README_ADD = (
    r"- `cert/r2302_theta_turan.py` / `r2302_theta_closed.py` — R2302-A：theta 块一般符号闭式 "
    r"$S_\theta=(Z')^2-Z''Z-\sum_i\ell_iZ_{G/e}^2$、$31$ 例网格与 $12$ 例 brute 对撞；"
    r"`reference/` 另存 Liu arXiv:2611.00100v2 一手全文复核笔记。"
)

NEW_LATEST = (
    r"最新 R = R2302-A。**靶心格式升级**：R2301-A 把主靶从 Wagner SOS 纠正为值级矩不等式后，"
    r"R2302-A(ii) 据 Liu arXiv:2611.00100v2（2026.11）把证明格式定为「有限凸锥 fan 加逐 cell 显式"
    r"系数证书」；R2302-A(i) 给出 theta 块（首类 2-连通非圈块）的一般符号闭式 "
    r"$S_\theta=(Z_\theta')^2-Z_\theta''Z_\theta-\sum_i\ell_i(Z_{G/e}^{(i)})^2$，"
    r"$12$ 例 brute 逐项残差 $0$、$31$ 例长度网格系数全非负。R2301-A(vi) 的圈块归纳由此扩展到圈加 theta 块。"
)

NEW_NET = (
    r"净结论：全部路线失败有统一根源——层混合方差项、跨项相消的 $\mathbb F_2$ 守恒律与值级/系数级量词错配"
    r"未被方法承担；R2302-A(ii) 进一步把「组合桶而非凸锥 fan」定位为证书不闭的坐标原因。"
    r"R2300-A(i) 的全协方差分解（$602$ 边对精确）、Gupta $\Delta(n)$ 的 $-\operatorname{Var}(m)$、"
    r"R2301-A(iii) 的值级正但受限 SOS 不可表示、R2302-A(i) 的 Turán 型精确相消是同一对象的四个面。"
    r"$(L)$ 侧保留熵恒等式 $\log N_K=[\log\binom nK+K\log\bar\pi]-\mathcal D$、方差超可加性"
    r"$\sum_{e\ne f}Q_{ef}=A^2(\sum_e\mathrm{Var}(X_e)-\operatorname{Var}(m))$ 与全 $L$ 显号证书 "
    r"$R_L=L(L-1)t^{L-2}(1+t)^{L-2}$；$(U)$ 仍未动。"
)

NEW_NEXT = (
    r"下一动作（唯一化，R2302-A(iii)）：① 给 $S_\theta\succeq_{\rm coeff}0$ 对一般 $(\ell_1,\ell_2,\ell_3)$ "
    r"的符号证明；② 构造 ER 2-核块割树的有限 fan 覆盖或紧性有限化，并对每 cell 搜 "
    r"$R+\frac1K\sum\operatorname{Av}(W_\nu B_\nu)$ 型系数证书；③ 把 fan-证书从平均版提升到逐对 Kahn。"
    r"两轮无实质推进则把筹码移到 $\delta_{\rm H}\le C$。并行靶不变：$3$-连通核 $Q(v)\succeq0$、"
    r"$\bar\pi$ 与 $\mathcal D$ 的有效估计、$(U)$ 顶层计数比、fluid–Bethe 偏差 $0.041\theta_{RS}$。"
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

    for pre, new in (("最新 R = R2301-A。", NEW_LATEST),
                     ("净结论：全部路线失败有统一根源", NEW_NET),
                     ("下一动作（唯一化，R2301-A(iv)）：", NEW_NEXT)):
        i, _ = one(lines, pre)
        lines[i] = new

    # append ONE R block after the R2301 diff line (end of 2.1)
    i, _ = one(lines, "(Δ行 +2, ΔB +2950)")
    lines.insert(i + 1, "")
    for k, blk in enumerate((R_I, R_II, R_III)):
        lines.insert(i + 2 + k, blk)
    lines.insert(i + 5, PLACE)
    diff_idx = i + 5

    # 10.2 KILL
    i, _ = one(lines, "补充判死（R2301-A）：")
    lines.insert(i + 1, KILL)
    # 10.5 queue
    i, _ = one(lines, "当前队首（2026-11-05，R2301-A 靶心纠正后）：")
    lines[i] = QUEUE
    # 11.6 review
    i, _ = one(lines, "R2301 三次审查（增量）：")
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
    assert len([l for l in lines if l.startswith("**R2302-A(")]) == 3
    assert PLACE not in text
    with io.open(DOC, "w", encoding="utf-8", newline="\n") as fh:
        fh.write(text)

    rl = open(IDX, "rb").read().decode("utf-8").split("\n")
    assert not any(x.startswith("- `cert/r2302_theta_turan.py`") for x in rl)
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
