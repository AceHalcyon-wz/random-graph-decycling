# -*- coding: utf-8 -*-
"""R2281 in-round revision: add R2281-E, sharpen R2281-D, sync 0.0 / 10.5 / 11.6 / index."""
import io
import os
import shutil

DOC = "随机图去环数.md"
IDX = "research/README.md"
BASE = "logs/backups/decycling_pre_r2281.md"
BACK = "logs/backups/decycling_pre_r2281b.md"
PLACE = "(__DL2__,__DB2__)"

R_E = (
    r"**R2281-E（串联细分下的全权 transport 恒等式与非 SP 无穷族显式证书；PROVED-恒等式加精确门）**："
    r"设 $H_0$ 为任意四终端图、$H$ 为把每条边 $e$ 换成长度 $\ell_e$ 串联链（边权 $w_{e,j}$）所得图，"
    r"记 $A_e=\prod_j w_{e,j}$、$B_e=\prod_j(1+w_{e,j})-A_e$；则逐类 "
    r"$Z_P(H)=\big(\prod_e B_e\big)Z_P(H_0)(x_e=A_e/B_e)$，且 $N$ 对 $Z_P$ 二次齐次、"
    r"$N_{H_0}$ 对每 $x_e$ 次数 $\le2$，故 $N_H=\sum_\alpha c_\alpha\prod_e A_e^{\alpha_e}B_e^{2-\alpha_e}$ "
    r"为整系数恒等式。机制：链全取才连通两端，非全取子集构成至多一端挂在主图上的悬挂树，"
    r"既不改变终端连通划分也不产生环。推论：对 $\mathbf w>0$ 有 $A_e,B_e>0$，故 $N_{H_0}\ge0$ 于全部正权"
    r"推出 $N_H\ge0$，即全权多元 arboreal gas 不相交对负相关在任意串联细分下保持；"
    r"这把 §4.7 的 2-点割有效边权与 §9.11 的链重整化从谱模层提升到整个 Rayleigh 差层。"
    r"门：`research/cert/r2290_transport_general.py` 与 `r2290_transport_general.json`"
    r"（$K_5$ 不交对基图 $5$ 个链长剖面、$229$ 到 $18219$ 项逐系数双引擎对撞 $5/5$），"
    r"`r2290_subdivision_cert.py` 与 `r2290_subdivision_cert.json`（$K_{2,2}$ 基图 $7$ 个链长剖面 $7/7$）。"
    r"正面证书：把 R2281-C 的 $K_4$ 证书经 $x_e=A_e/B_e$ 迁移得 "
    r"$N_H=(A_1A_4B_2B_3-A_2A_3B_1B_4)^2+A_2A_3B_1^2B_4^2(B_2B_3+A_2B_3+A_3B_2)"
    r"+A_1A_4B_2^2B_3^2(B_1B_4+A_1B_4+A_4B_1)$，右端一个平方加两个系数全非负多项式"
    r"（$R_2,R_3$ 最小系数 $1$、零负项），$7/7$ 剖面逐项相等；sympy 独立复核 $\ell_e=(2,1,1,1)$ "
    r"给 $35$ 项且 $R_2,R_3$ 系数全 $\ge1$。该族含 $K_4$ minor，在 Erickson 的 series-parallel SOS "
    r"覆盖之外，为本项目首个非 SP 无穷族的全权显式证书。与旧结论关系：不解决 P1a，"
    r"只把 $(L)$ 侧链段的无条件归约与证书构造从均匀权推广到全权多元；一般 2-点割仍需 R1725-D 的条件归约。"
)

D_TAIL_OLD = (
    r"瓶颈精确化：任何证书必须含至少三项平方或携带图论等式的乘子；这不是 Wagner 猜想的否证。"
)
D_TAIL_NEW = (
    r"补：`r2290_trinomial.py` 与 `r2290_trinomial.json` 在 $\le3$ 项平方加单项乘子锥"
    r"（$K_5$ $931$、$K_{3,3}$ $329$、$W_5$ $532$ 候选）上同样不可行，各有精确 Farkas 向量 "
    r"$b^{\top}y=-2$。瓶颈精确化：任何证书必须含至少四项平方、或取更大的基（对角项允许落在 "
    r"$N$ 的负系数指数）、或携带图论等式的乘子；这是所列受限锥的严格结论，不是 Wagner 猜想的否证。"
)

NET_OLD_TAIL = (
    r"$K_4$ 不相交对已得首张全权显式证书 $(x_1x_4-x_2x_3)^2+x_2x_3(1+x_2+x_3)+x_1x_4(1+x_1+x_4)$。"
    r"受限锥（带乘子二项平方、类计数线性组合平方、对角占优 Gram）在 $K_5/K_{3,3}/W_5/W_6$ 上有精确有理 Farkas 不可行证书。"
)
NET_NEW_TAIL = (
    r"$K_4$ 不相交对已得首张全权显式证书 $(x_1x_4-x_2x_3)^2+x_2x_3(1+x_2+x_3)+x_1x_4(1+x_1+x_4)$，"
    r"并经串联链 transport 恒等式 $N_H=\sum_\alpha c_\alpha\prod_e A_e^{\alpha_e}B_e^{2-\alpha_e}$ "
    r"扩张为非 SP 无穷族（$7/7$ 链长剖面证书与 $5/5$ 一般基图恒等式）。"
    r"受限锥（$\le3$ 项平方、类计数线性组合平方、对角占优 Gram）在 $K_5/K_{3,3}/W_5/W_6$ 上有精确有理 Farkas 不可行证书。"
)

NEXT_OLD = (
    r"③ 把 $K_4$ 证书扩张为细分 $K_{2,2}$ 无穷族。两轮无实质推进则全部筹码移到 $\delta_{\rm H}\le C$ 的结构证明（$\tau$ 判据）。"
)
NEXT_NEW = (
    r"③（R2281-E 已完成）把 $K_4$ 证书经 $x_e=A_e/B_e$ 扩张为细分 $K_{2,2}$ 无穷族并证明一般基图的"
    r"串联链 transport 恒等式；下一步转一般 2-点割与 3-连通核的证书迁移。"
    r"两轮无实质推进则全部筹码移到 $\delta_{\rm H}\le C$ 的结构证明（$\tau$ 判据）。"
)

QUEUE_OLD = (
    r"并行推进把 R2281-C 的 $K_4$ 证书扩张成细分 $K_{2,2}$ 无穷族。若两轮无实质推进，全部筹码移到 "
)
QUEUE_NEW = (
    r"细分 $K_{2,2}$ 无穷族证书已由 R2281-E 闭合，下一步转一般 2-点割与 3-连通核的证书迁移。"
    r"若两轮无实质推进，全部筹码移到 "
)

REVIEW_ADD = (
    r"R2281-E 补充审查（对抗）：恒等式 $Z_P(H)=\big(\prod_e B_e\big)Z_P(H_0)(A/B)$ 是逐森林双射，"
    r"双引擎 $5/5$ 与 $7/7$ 逐系数对撞成立，不属空腔或物理预测；硬伤为 ① 只覆盖串联链（度 $2$ 顶点），"
    r"一般 2-点割仍依赖 R1725-D，不得写成「3-连通核无条件归约」；② 证书迁移要求乘子为 $1$ 且 $Q$ 多仿射，"
    r"一般 Wagner 证书不自动迁移；③ 「非 SP 无穷族」只指含 $K_4$ minor，未证明该族覆盖 ER 典型 3-连通核，"
    r"对 $(L)$ 只提供链段归约而非计数界；④ 独有性仅限本项目内，投稿前须按 §6.3 对 Wagner SOS 与有效边权"
    r"两条文献线定向重扫。升档增量：只有把 transport 与 R2190-A 的 2-和证书合并、覆盖全部 2-点割，"
    r"才可能触及 3-连通核；R2281-D 的三项锥 Farkas 把缺口进一步压到「四项以上平方或图论等式乘子」。"
)

README_ADD = (
    r"- `cert/r2290_subdivision_cert.py` / `r2290_transport_general.py` — R2281-E：串联链有效边权 "
    r"transport 恒等式与非 SP 无穷族显式证书；`cert/r2290_trinomial.py` — R2281-D：$\le3$ 项平方锥的精确 Farkas 不可行。"
)


def one_line(lines, prefix):
    hits = [(i, l) for i, l in enumerate(lines) if l.startswith(prefix)]
    assert len(hits) == 1, (prefix, len(hits))
    return hits[0][0], hits[0][1]


def sub_once(text, old, new):
    assert text.count(old) == 1, (old[:60], text.count(old))
    return text.replace(old, new, 1)


def main():
    raw = open(DOC, "rb").read()
    base = open(BASE, "rb").read()
    assert not raw.startswith(b"\xef\xbb\xbf") and b"\r" not in raw and b"\t" not in raw
    shutil.copy2(DOC, BACK)
    lines = raw.decode("utf-8").split("\n")
    base_lines = base.decode("utf-8").split("\n")

    # 1) in-place edits of existing lines
    i, l = one_line(lines, "净结论：边权环上多元")
    lines[i] = sub_once(l, NET_OLD_TAIL, NET_NEW_TAIL)
    i, l = one_line(lines, "下一动作（唯一化，R2281-A）：")
    lines[i] = sub_once(l, NEXT_OLD, NEXT_NEW)
    i, l = one_line(lines, "当前队首（2026-11-05，R2281-A 判死后）：")
    lines[i] = sub_once(l, QUEUE_OLD, QUEUE_NEW)
    i, l = one_line(lines, "**R2281-D（受限证书锥")
    lines[i] = sub_once(l, D_TAIL_OLD, D_TAIL_NEW)

    # 2) append R2281-E into the same R block (after R2281-D, before diff line)
    i, l = one_line(lines, "**R2281-D（受限证书锥")
    lines.insert(i + 1, R_E)
    di, dl = one_line(lines, "(Δ行 ")
    lines[di] = PLACE

    # 3) review increment
    i, l = one_line(lines, "R2281 弧审稿结论（顶刊审稿人对抗审查，只写增量）。")
    lines.insert(i + 1, REVIEW_ADD)

    # self-referential diff against the ROUND-START baseline
    for _ in range(6):
        cand = "\n".join(lines).encode("utf-8")
        dline = len(lines) - len(base_lines)
        dbyte = len(cand) - len(base)
        s = "(Δ行 %+d, ΔB %+d)" % (dline, dbyte)
        di, _ = one_line(lines, "(__DL2__,__DB2__)") if any(
            x.startswith("(__DL2__,__DB2__)") for x in lines) else (None, None)
        if di is None:
            di, cur = one_line(lines, "(Δ行 ")
            if cur == s:
                break
            lines[di] = s
        else:
            if lines[di] == s:
                break
            lines[di] = s
    # finalise
    di, cur = one_line(lines, "(Δ行 ")
    cand = "\n".join(lines).encode("utf-8")
    final = "(Δ行 %+d, ΔB %+d)" % (len(lines) - len(base_lines), len(cand) - len(base))
    lines[di] = final
    cand = "\n".join(lines).encode("utf-8")
    final = "(Δ行 %+d, ΔB %+d)" % (len(lines) - len(base_lines), len(cand) - len(base))
    lines[di] = final
    text = "\n".join(lines)
    data = text.encode("utf-8")

    # four checks
    assert "|" not in text and "\r" not in text and "\t" not in text
    assert data.decode("utf-8") == text
    odd = [(i + 1, l.count("$") % 2) for i, l in enumerate(lines) if l.count("$") % 2]
    assert not odd, odd[:5]
    assert len([l for l in lines if l.startswith("**R2281-")]) == 5
    assert text.count("(__DL2__,__DB2__)") == 0
    with io.open(DOC, "w", encoding="utf-8", newline="\n") as fh:
        fh.write(text)

    rl = open(IDX, "rb").read().decode("utf-8").split("\n")
    assert not any(x.startswith("- `cert/r2290_subdivision_cert.py`") for x in rl)
    pos = len(rl) - 1
    while pos > 0 and rl[pos - 1] == "":
        pos -= 1
    rl.insert(pos, README_ADD)
    with io.open(IDX, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("\n".join(rl))

    print("DIFF", final)
    print("lines %d -> %d" % (len(base_lines), len(lines)))
    print("bytes %d -> %d" % (len(base), len(data)))


if __name__ == "__main__":
    main()
