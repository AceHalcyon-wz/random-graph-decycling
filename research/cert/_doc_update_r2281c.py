# -*- coding: utf-8 -*-
"""R2281 final in-round revision: R2281-F (2-point-cut transport), 4-term cone, sync."""
import io
import os
import shutil

DOC = "随机图去环数.md"
IDX = "research/README.md"
BASE = "logs/backups/decycling_pre_r2281.md"
BACK = "logs/backups/decycling_pre_r2281c.md"
PLACE = "(__DL3__,__DB3__)"

R_F = (
    r"**R2281-F（一般 2-点割的有效边权 transport 与证书迁移；PROVED-恒等式加精确门）**："
    r"设 $H_1$ 为四终端图、$e_0=(s,t)\in E(H_1)$，$M$ 为内部无终端的 $s$–$t$ 网络，"
    r"$H$ 为把 $e_0$ 换成 $M$ 所得图；记 $Z_M^{c}$ 与 $Z_M^{d}$ 为 $M$ 的无环子集中使 "
    r"$s,t$ 连通与不连通的生成多项式（系数全正）。则逐类 "
    r"$Z_P(H)=Z_M^{d}\,Z_P(H_1)(x_{e_0}=Z_M^{c}/Z_M^{d})$，且 "
    r"$N_H=\sum_{k=0}^{2}(Z_M^{c})^k(Z_M^{d})^{2-k}P_k$，其中 $P_k$ 是 $N_{H_1}$ 中 "
    r"$x_{e_0}^k$ 的系数。机制：$H$ 的森林 $F$ 投影为 $(F_0,F_M)$，$F_0$ 为 $H_1$ 的森林，"
    r"$e_0\in F_0\iff s,t$ 在 $F_M$ 中连通；$M$ 内部的分量至多含 $s$ 或 $t$ 之一，"
    r"悬挂部分不改变终端连通划分且不生环。推论：$Z_M^{c},Z_M^{d}>0$ 于正权，故 "
    r"$N_{H_1}\ge0$ 推出 $N_H\ge0$，即全权多元不相交对负相关在任意 2-点割替换下保持；"
    r"R2281-E 的串联链是 $M$ 为路径的特例。证书迁移：若 $N_{H_1}=\sum_i\mu_iQ_i^2+R$ 中"
    r"平方乘子 $\mu_i$ 不含 $x_{e_0}$、$Q_i$ 对 $x_{e_0}$ 多仿射、$R$ 系数非负且对 "
    r"$x_{e_0}$ 次数 $\le2$，则 $(Z_M^{d})^2Q_i(Z_M^{c}/Z_M^{d})^2=\tilde Q_i^2$ 与 "
    r"$(Z_M^{d})^2R(\cdot)$ 给出 $H$ 的显式全权证书；R2281-C 的 $K_4$ 证书满足这些条件，"
    r"故其 2-点割闭包（远大于细分族）全部有显式证书。门：`research/cert/r2290_2sum_gate.py` "
    r"与 `r2290_2sum_gate.json`（$4$ 个实例：$K_{2,2}$ 的 $4$-圈、$3$-链、$\theta$ 网络替换"
    r"与 $K_5$ 不交对的非终端界面点 $4$-圈替换；$115$ 到 $7268$ 项逐系数双引擎对撞 $4/4$），"
    r"`r2290_2sum_transport.py` 单实例独立复现。与旧结论关系：恒等式形态与 §4.7 的 2-点割"
    r"有效边权 $D(\mathrm N)=(Z_M^{\rm d})^2D(H+\{st;c_M\})$ 同源，增量在对象由相邻对 $D$ "
    r"的系数级 Level-3 换为不相交对 $N$ 的全权多元值级、并给出证书迁移；仍不解决 P1a，"
    r"只把 $(L)$ 侧 2-点割归约变为无条件。"
)

D_OLD = (
    r"这是所列受限锥的严格结论，不是 Wagner 猜想的否证。"
)
D_NEW = (
    r"四项锥 `r2290_fourterm.py` 与 `r2290_fourterm.json`（$K_5$ $7448$、$K_{3,3}$ $3724$ 候选，"
    r"含 $6517/3395$ 个四项候选）同样不可行且各有精确 Farkas 向量 $b^{\top}y=-2$，"
    r"把缺口压到至少五项平方或图论等式乘子。这是所列受限锥的严格结论，不是 Wagner 猜想的否证。"
)

NET_OLD = (
    r"扩张为非 SP 无穷族（$7/7$ 链长剖面证书与 $5/5$ 一般基图恒等式）。"
)
NET_NEW = (
    r"扩张为非 SP 无穷族（$7/7$ 链长剖面证书与 $5/5$ 一般基图恒等式），"
    r"并经一般 2-点割有效边权 transport（$4/4$ 实例）扩张为 $K_4$ 的 2-点割闭包。"
)

NEXT_OLD = (
    r"③（R2281-E 已完成）把 $K_4$ 证书经 $x_e=A_e/B_e$ 扩张为细分 $K_{2,2}$ 无穷族并证明一般基图的"
    r"串联链 transport 恒等式；下一步转一般 2-点割与 3-连通核的证书迁移。"
)
NEXT_NEW = (
    r"③（R2281-E/F 已完成）串联链与一般 2-点割的 transport 恒等式及证书迁移已闭合；"
    r"下一步专攻 3-连通核：找携带 $ne$ 的图论等式乘子或 $\ge5$ 项平方证书。"
)

QUEUE_OLD = (
    r"细分 $K_{2,2}$ 无穷族证书已由 R2281-E 闭合，下一步转一般 2-点割与 3-连通核的证书迁移。"
)
QUEUE_NEW = (
    r"串联链与一般 2-点割 transport 已由 R2281-E/F 闭合，主攻收窄到 3-连通核的等式乘子与长平方证书。"
)

REVIEW_OLD = (
    r"才可能触及 3-连通核；R2281-D 的三项锥 Farkas 把缺口进一步压到「四项以上平方或图论等式乘子」。"
)
REVIEW_NEW = (
    r"R2281-F 补充审查：2-点割恒等式与 §4.7 有效边权同形，$4/4$ 双引擎逐系数对撞成立，"
    r"但硬伤为 ① 界面网络内部无终端的限制未去掉，终端落在 $M$ 内部时需 E-20 的联合分区界面，"
    r"本条不适用；② 证书迁移要求乘子不含被替换边，一般 Wagner 证书不自动迁移；"
    r"③ 仍未触及 3-连通核与 $(L)$ 的计数界，对 P1a 只是归约链加固；"
    r"④ 四项锥 Farkas 把受限证书缺口压到 $\ge5$ 项平方，但锥仍非完备（基取正预算单项、"
    r"乘子 $\delta\in\{0,1\}^m$），不得写成 Wagner 猜想失败。"
    r"升档：去掉界面无终端限制或找到携带 $ne$ 的等式乘子，才可进入 3-连通核。"
)

README_ADD = (
    r"- `cert/r2290_2sum_gate.py` / `r2290_2sum_transport.py` — R2281-F：一般 2-点割有效边权 "
    r"transport 与证书迁移（$4/4$ 实例）；`cert/r2290_fourterm.py` — R2281-D：四项平方锥精确 Farkas。"
)


def one(lines, prefix):
    hits = [(i, l) for i, l in enumerate(lines) if l.startswith(prefix)]
    assert len(hits) == 1, (prefix, len(hits))
    return hits[0][0], hits[0][1]


def sub(text, old, new):
    assert text.count(old) == 1, (old[:50], text.count(old))
    return text.replace(old, new, 1)


def main():
    raw = open(DOC, "rb").read()
    base = open(BASE, "rb").read()
    assert not raw.startswith(b"\xef\xbb\xbf") and b"\r" not in raw and b"\t" not in raw
    shutil.copy2(DOC, BACK)
    lines = raw.decode("utf-8").split("\n")
    nb = len(base.decode("utf-8").split("\n"))

    for pre, old, new in [
        ("净结论：边权环上多元", NET_OLD, NET_NEW),
        ("下一动作（唯一化，R2281-A）：", NEXT_OLD, NEXT_NEW),
        ("当前队首（2026-11-05，R2281-A 判死后）：", QUEUE_OLD, QUEUE_NEW),
        ("**R2281-D（受限证书锥", D_OLD, D_NEW),
        ("R2281-E 补充审查（对抗）：", REVIEW_OLD, REVIEW_NEW),
    ]:
        i, l = one(lines, pre)
        lines[i] = sub(l, old, new)

    i, _ = one(lines, "**R2281-E（串联细分下的全权")
    lines.insert(i + 1, R_F)
    di, _ = one(lines, "(Δ行 ")
    lines[di] = PLACE

    for _ in range(6):
        cand = "\n".join(lines).encode("utf-8")
        s = "(Δ行 %+d, ΔB %+d)" % (len(lines) - nb, len(cand) - len(base))
        di, _ = one(lines, "(Δ行 ") if not any(
            x.startswith(PLACE) for x in lines) else one(lines, PLACE)
        if lines[di] == s:
            break
        lines[di] = s
    di, _ = one(lines, "(Δ行 ")
    cand = "\n".join(lines).encode("utf-8")
    final = "(Δ行 %+d, ΔB %+d)" % (len(lines) - nb, len(cand) - len(base))
    lines[di] = final
    cand = "\n".join(lines).encode("utf-8")
    final = "(Δ行 %+d, ΔB %+d)" % (len(lines) - nb, len(cand) - len(base))
    lines[di] = final
    text = "\n".join(lines)
    data = text.encode("utf-8")

    assert "|" not in text and "\r" not in text and "\t" not in text
    assert data.decode("utf-8") == text
    odd = [(i + 1, l.count("$") % 2) for i, l in enumerate(lines) if l.count("$") % 2]
    assert not odd, odd[:5]
    assert len([l for l in lines if l.startswith("**R2281-")]) == 6
    assert PLACE not in text
    with io.open(DOC, "w", encoding="utf-8", newline="\n") as fh:
        fh.write(text)

    rl = open(IDX, "rb").read().decode("utf-8").split("\n")
    assert not any(x.startswith("- `cert/r2290_2sum_gate.py`") for x in rl)
    pos = len(rl) - 1
    while pos > 0 and rl[pos - 1] == "":
        pos -= 1
    rl.insert(pos, README_ADD)
    with io.open(IDX, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("\n".join(rl))
    print("DIFF", final, "lines", nb, "->", len(lines),
          "bytes", len(base), "->", len(data))


if __name__ == "__main__":
    main()
