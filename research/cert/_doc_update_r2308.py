# -*- coding: utf-8 -*-
"""R2308 atomic update: transversal-core reformulation of the solution space,
N_K <= 2^tau sufficient condition for (L), and the annealed-rate gates."""
import io
import json
import os
import shutil

DOC = "随机图去环数.md"
IDX = "research/README.md"
BACK = "logs/backups/decycling_pre_r2308.md"
PLACE = "(__DL13__,__DB13__)"
HERE = os.path.dirname(os.path.abspath(__file__))

TR = json.load(open(os.path.join(HERE, "r2308_triple_rate.json"), encoding="utf-8"))["summary"]
FL = json.load(open(os.path.join(HERE, "r2308_flex.json"), encoding="utf-8"))["summary"]

t_by = TR["by_n"]
f_by = FL["by_n"]
t_n = ["12", "14", "16", "18", "20", "22", "24"]
f_n = ["12", "16", "20", "24", "28", "32"]
rateN = ", ".join(str(t_by[k]["rate_logNK_over_n"]) for k in t_n)
rateT = ", ".join(str(t_by[k]["rate_logT_over_n"]) for k in t_n)
fmean = ", ".join(str(f_by[k]["mean_tau"]) for k in f_n)
fratio = ", ".join(str(f_by[k]["mean_tau_over_n"]) for k in f_n)

R_I = (
    r"**R2308-A(i)（解空间的横截超图重写与 $N_K\le2^\tau$；PROVED-两行加精确门）**："
    r"记 $\mathcal H$ 为极小自行车点集族（$W$ 满足 $e(W)>\vert W\vert$ 且按点集极小），"
    r"则 $G[V\setminus B]$ 为伪森林 $\iff$ $B$ 击中 $\mathcal H$ 的每条超边"
    r"（Hakimi 的 $(1,1)$-稀疏判据）；故最小去环集恰为 $\mathcal H$ 的**最小横截集**，"
    r"$\mathrm{PF}_K$ 与最小横截集族一一对应。记 "
    r"$\mathrm{core}=\bigcap B$、$\mathrm{supp}=\bigcup B$、"
    r"$\tau=\vert\mathrm{supp}\setminus\mathrm{core}\vert$（柔性点数）。"
    r"任一最小横截集满足 $\mathrm{core}\subseteq B\subseteq\mathrm{supp}$，"
    r"故由 $B\setminus\mathrm{core}$ 唯一确定，得无条件 "
    r"$N_K\le2^\tau$、$\delta_{\rm H}\le\tau$，从而 "
    r"$\tau=o(n)\ \text{whp}\Rightarrow N_K=e^{o(n)}\Rightarrow(L)$。"
    r"这是一条与 Kahn、层剖面、自由能及 R2240-A 的 $\delta_{\rm H}=o(n/\log n)$ 均"
    r"独立的新充分条件；R2307-A(i) 的穿跨引理正是 Berge 私有边引理"
    r"（每个最小横截集中的点有超边 $W$ 使 $W\cap B=\{v\}$）"
    r"在自行车 clutter 上的特例，故该引理的一般形式属横截理论标准事实，"
    r"本条增量是把解空间识别为 $\mathcal H$ 的 blocker 并给出计数充分条件。"
    r"门：`r2308_flex.py`/JSON，$" + str(FL["cases"]) + r"$ 个 ER 图（$n=12..32$、$c=3,4$）"
    r"上 $N_K\le2^\tau$ 与 $\delta_{\rm H}\le\tau$ 各 "
    + str(FL["cases"]) + r"/" + str(FL["cases"]) + r" 成立"
    r"（$\mathrm{bound\_holds}$ 与 $\mathrm{delta\_le\_tau}$ 全真）；"
    r"平均 $\tau$ 依次 $" + fmean + r"$，平均 $\tau/n$ 依次 $" + fratio + r"$，"
    r"线性斜率 $" + str(FL["trend_tau_over_n_slope"]) + r"$。"
)

R_II = (
    r"**R2308-A(ii)（穿跨三元组与解空间计数的退火率门；COMPUTATIONALLY_VERIFIED）**："
    r"`r2308_triple_rate.py`/JSON 在 $" + str(TR["cases"]) + r"$ 个 ER 图"
    r"（$n=12..24$、$c=3,4$、每 $n$ 取 $16$ seed）上精确算 $N_K$ 与 "
    r"$T=\sum_{B,B'}\vert B\triangle B'\vert/2$（即 R2307-A(iii) 的三元组下界原子数），"
    r"给 $\frac1n\log\mathbb E[N_K]$ 依次 $" + rateN + r"$、"
    r"$\frac1n\log\mathbb E[T]$ 依次 $" + rateT + r"$，"
    r"两条率关于 $n$ 的最小二乘斜率为 $" + str(TR["trend_rate_NK_slope"]) + r"$ 与 "
    r"$" + str(TR["trend_rate_T_slope"]) + r"$，均为负，判定 ``rates decreasing''。"
    r"最大 $N_K$ 在 $n=22$ 达 $256$、最大 $T$ 达 $104\,365$，"
    r"但 $\frac1n\log$ 率不随 $n$ 上升。判读：R2307-A(iii) 的条件计数路线在有限 "
    r"$n$ 上不被退火率否决，且 $N_K$ 的退火率本身向 $0$ 下降，"
    r"与 $(L)$ 的针尖现象一致；$n\le24$ 不是渐近定理，"
    r"且率由样本均值估计，须标 `COMPUTATIONALLY_VERIFIED`。"
)

R_III = (
    r"**R2308-A(iii)（$(L)$ 的新最小充分靶与残余缺口；GAP）**：把 §10.5 的主靶"
    r"从 $\delta_{\rm H}\le C$ 收窄为 $\tau=o(n)$ whp：由 (i) 这是更直接的"
    r"计数充分条件，且把解空间大小问题整体搬进自行车 clutter 的 blocker 结构。"
    r"残余缺口的精确形式：给 $\mathbb E[\tau]$ 的上界 $o(n)$，"
    r"等价地给「存在私有自行车 $W_v$ 且 $v$ 同时属于某最小横截集、不属于另一最小横截集」"
    r"的点数上界；两个伪森林约束使该期望不能写成裸图 $c^{k}/n$ 一阶矩"
    r"（$k=\Theta(n)$ 的自行车指数多）。可用工具：R2308-A(ii) 的解空间计数、"
    r"$\lambda$-倾斜望远镜（R2192-A）、Berge 的 $b(b(\mathcal H))=\mathcal H$ 对偶。"
    r"P1a 仍需 $(U)$。"
)

KILL = (
    r"补充判死（R2308-A）：禁止把 $\tau=o(n)$ 当作已证（只有有限门）；"
    r"禁止把 $N_K\le2^\tau$ 从最小横截集推广到极大伪森林（R2173-A(iii) 已否决其首矩）；"
    r"禁止用裸图自行车总数的一阶矩界 $\tau$（R2307-A 已判空）；"
    r"禁止把 Berge 私有边引理表述成本课题新定理（属横截理论标准事实）。"
)

QUEUE = (
    r"当前队首（2026-11-06，R2308-A 后）：① 给 $\mathbb E[\tau]=o(n)$ 的严格上界，"
    r"靶为自行车 clutter blocker 的柔性点数，由 R2308-A(i) 直给 $(L)$；"
    r"② 并行把 R2308-A(ii) 的退火率负斜率解析化为对全体 $n$ 的率不等式；"
    r"③ 低优先：Cao 条件化 $\theta$、局部类型有限化率误差、$\bar\pi$ 与 $\mathcal D$、"
    r"$(U)$ 顶层计数比与 F24 余项。单项两轮无实质推进则把全部筹码压到 "
    r"$(U)$ 的 F24。历史分层路线保留如下，不再作为主攻。"
)

REVIEW = (
    r"R2308 弧审稿结论（顶刊审稿人对抗审查，增量）。档次：把最大伪森林解空间识别为"
    r"极小自行车 clutter 的最小横截集并给 $N_K\le2^\tau$ 的 $(L)$ 充分条件，"
    r"是解空间结构级增量，比 R2307-A 的直径引理更接近目标，但仍不含 P1a 定理，"
    r"期刊档次不变（二区）；只有 $\tau=o(n)$ whp 闭合才升档。硬伤清单："
    r"① (i) 的 $N_K\le2^\tau$ 与私有边引理是两行初等事实、且后者属横截理论标准结论，"
    r"不得写成新定理；② (ii) 的 $112$ 图、$n\le24$ 与样本均值率都属有限证据，"
    r"负斜率外推不构成渐近上界，须标 `COMPUTATIONALLY_VERIFIED`；"
    r"③ (ii) 的 $T$ 只是三元组原子下界、未计每条穿跨自行车的多重见证，"
    r"真实三元组数更大，故「率下降」不自动给出 R2307-A(iii) 的上界；"
    r"④ (i) 的 $\tau=o(n)$ 只经 $N_K\le2^\tau$ 给 $(L)$，"
    r"不覆盖 $N_K=e^{o(n)}$ 的全部可能机制，属充分非必要；"
    r"⑤ 自行车 clutter 一般非 $2$-均匀、非平衡，Kőnig–Egerváry 与 "
    r"Dulmage–Mendelsohn 结构不得直接套用。升档路径：① 用 blocker 对偶给 "
    r"$\mathbb E[\tau]$ 的条件上界；② 把退火率负斜率解析化；"
    r"③ 二者均失败则转 $(U)$ 的 F24 余项定号。改进以通过本审查为准。"
)

README_ADD = (
    r"- `cert/r2308_triple_rate.py` / `r2308_flex.py` — R2308-A：最小去环集作为"
    r"自行车 clutter 最小横截集，$\mathrm{core}/\mathrm{supp}/\tau$ 精确计算、"
    r"$N_K\le2^\tau$ 与 $\delta_{\rm H}\le\tau$ 全例成立、"
    r"$\frac1n\log\mathbb E[N_K]$ 与 $\frac1n\log\mathbb E[T]$ 的退火率负斜率门。"
)

NEW_LATEST = (
    r"最新 R = R2308-A。**解空间改写为横截超图**：R2308-A(i) 证最小去环集恰为极小"
    r"自行车 clutter 的最小横截集，记 $\tau$ 为柔性点数，则无条件 "
    r"$N_K\le2^\tau$、$\delta_{\rm H}\le\tau$，故 $\tau=o(n)$ whp 直给 $(L)$，"
    r"是与 Kahn 与 R2240-A 均独立的新充分条件；R2307-A(i) 归位为 Berge 私有边引理"
    r"的特例。R2308-A(ii) 在 $112$ 个 ER 图上给 $\frac1n\log\mathbb E[N_K]$ 由 "
    r"$0.1686$ 降到 $0.1235$、$\frac1n\log\mathbb E[T]$ 由 $0.3966$ 降到 "
    r"$0.2974$，两条率斜率皆负；R2308-A(iii) 把主靶收窄为 $\mathbb E[\tau]=o(n)$，标 `GAP`。"
)

NEW_NET = (
    r"净结论：R2306-A 关闭证书弧、R2307-A 给交替区自行车穿跨引理后，"
    r"R2308-A 把 $(L)$ 整体归约为「自行车 clutter 的 blocker 柔性顶点数 $\tau=o(n)$」："
    r"这是纯组合、无自由能、无 Kahn 的单标量陈述，且 $N_K\le2^\tau$ 为其"
    r"无条件计数桥梁。Kahn 值级 $\lambda=1$ 仍公开、$(U)$ 仍未动，P1a 未达成。"
)

NEW_NEXT = (
    r"下一动作（唯一化，R2308-A(iii)）：① 用 blocker 对偶 "
    r"$b(b(\mathcal H))=\mathcal H$ 与私有自行车给 $\mathbb E[\tau]$ 的条件上界 "
    r"$o(n)$，由 R2308-A(i) 直得 $(L)$；② 把 R2308-A(ii) 的退火率负斜率解析化为"
    r"对全体 $n$ 的率不等式；③ 低优先保留 Cao 条件化 $\theta$、"
    r"局部类型有限化率误差、$\bar\pi$ 与 $\mathcal D$、$(U)$ 顶层计数比。"
    r"两轮无实质推进转 $(U)$ 的 F24 余项定号。"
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

    for pre, new in (("最新 R = R2307-A。", NEW_LATEST),
                     ("净结论：R2306-A 关闭证书弧后", NEW_NET),
                     ("下一动作（唯一化，R2307-A(iii)）：", NEW_NEXT)):
        i, _ = one(lines, pre)
        lines[i] = new

    i, _ = one(lines, "(Δ行 +6, ΔB +5402)")
    lines.insert(i + 1, "")
    for k, blk in enumerate((R_I, R_II, R_III)):
        lines.insert(i + 2 + k, blk)
    lines.insert(i + 5, PLACE)

    i, _ = one(lines, "补充判死（R2307-A）：")
    lines.insert(i + 1, KILL)
    i, _ = one(lines, "当前队首（2026-11-06，R2307-A 后）：")
    lines[i] = QUEUE
    i, _ = one(lines, "R2307 弧审稿结论（顶刊审稿人对抗审查，增量）。")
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
    assert not odd, odd[:8]
    assert len([l for l in lines if l.startswith("**R2308-A(")]) == 3
    assert PLACE not in text
    with io.open(DOC, "w", encoding="utf-8", newline="\n") as fh:
        fh.write(text)

    rl = open(IDX, "rb").read().decode("utf-8").split("\n")
    assert not any(x.startswith("- `cert/r2308_triple_rate.py`") for x in rl)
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
