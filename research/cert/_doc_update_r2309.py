# -*- coding: utf-8 -*-
"""R2309 atomic update: transversal-clutter reformulation of the solution
space, two exact gates, and two decisive no-gos (tau linear, no flip
component decomposition), with the resulting route verdict."""
import io
import json
import os
import shutil

DOC = "随机图去环数.md"
IDX = "research/README.md"
BACK = "logs/backups/decycling_pre_r2309.md"
PLACE = "(__DL14__,__DB14__)"
HERE = os.path.dirname(os.path.abspath(__file__))

TR = json.load(open(os.path.join(HERE, "r2308_triple_rate.json"), encoding="utf-8"))["summary"]
FL = json.load(open(os.path.join(HERE, "r2308_flex.json"), encoding="utf-8"))["summary"]
FP = json.load(open(os.path.join(HERE, "r2309_flip.json"), encoding="utf-8"))["summary"]

t_n = ["12", "14", "16", "18", "20", "22", "24"]
f_n = ["12", "16", "20", "24", "28", "32"]
rateN = ", ".join(str(TR["by_n"][k]["rate_logNK_over_n"]) for k in t_n)
rateT = ", ".join(str(TR["by_n"][k]["rate_logT_over_n"]) for k in t_n)
fmean = ", ".join(str(FL["by_n"][k]["mean_tau"]) for k in f_n)
fratio = ", ".join(str(FL["by_n"][k]["mean_tau_over_n"]) for k in f_n)

R_I = (
    r"**R2309-A(i)（解空间的横截超图重写与 $N_K\le2^\tau$；PROVED-两行加精确门）**："
    r"记 $\mathcal H$ 为极小自行车点集族（$W$ 满足 $e(W)>\vert W\vert$ 且按点集极小），"
    r"由 Hakimi 的 $(1,1)$-稀疏判据，$G[V\setminus B]$ 为伪森林 $\iff$ $B$ 击中 "
    r"$\mathcal H$ 的每条超边，故最小去环集恰为 $\mathcal H$ 的**最小横截集**。"
    r"记 $\mathrm{core}=\bigcap B$、$\mathrm{supp}=\bigcup B$、"
    r"$\tau=\vert\mathrm{supp}\setminus\mathrm{core}\vert$（柔性点数），"
    r"任一最小横截集由 $B\setminus\mathrm{core}$ 唯一确定，得无条件 "
    r"$N_K\le2^\tau$、$\delta_{\rm H}\le\tau$，故 $\tau=o(n)$ whp 可直给 $(L)$。"
    r"R2307-A(i) 的穿跨引理是 Berge 私有边引理"
    r"（每个最小横截集的点有超边 $W$ 使 $W\cap B=\{v\}$）在本 clutter 上的特例，"
    r"其一般形式属横截理论标准事实，本条增量是解空间识别与计数桥梁。"
    r"门：`r2308_flex.py`/JSON，$" + str(FL["cases"]) + r"$ 个 ER 图"
    r"（$n=12..32$、$c=3,4$）上 $N_K\le2^\tau$ 与 $\delta_{\rm H}\le\tau$ 各 "
    + str(FL["cases"]) + r"/" + str(FL["cases"]) + r" 成立。"
)

R_II = (
    r"**R2309-A(ii)（退火率门与 $\tau=o(n)$ 的否决；COMPUTATIONALLY_VERIFIED 加 no-go）**："
    r"`r2308_triple_rate.py`/JSON 在 $" + str(TR["cases"]) + r"$ 个 ER 图"
    r"（$n=12..24$、每 $n$ 取 $16$ seed）上精确算 $N_K$ 与 "
    r"$T=\sum_{B,B'}\vert B\triangle B'\vert/2$，给 $\frac1n\log\mathbb E[N_K]$ 依次 "
    r"$" + rateN + r"$、$\frac1n\log\mathbb E[T]$ 依次 $" + rateT + r"$，"
    r"斜率 $" + str(TR["trend_rate_NK_slope"]) + r"$ 与 "
    r"$" + str(TR["trend_rate_T_slope"]) + r"$ 皆负，最大 $N_K=256$、"
    r"最大 $T=104\,365$ 但率不随 $n$ 上升。"
    r"然而 `r2308_flex.py`/JSON 的平均 $\tau$ 依次 $" + fmean + r"$、"
    r"平均 $\tau/n$ 依次 $" + fratio + r"$，斜率 "
    r"$" + str(FL["trend_tau_over_n_slope"]) + r"$ 为**正**，"
    r"故 $\tau=\Theta(n)$ 在门内不可排除、$\tau=o(n)$ 不被有限 $n$ 证据支持，"
    r"$N_K\le2^\tau$ 同时很松（$n=24$ 平均 $N_K=29.33$ 而平均 $\tau=11.17$）。"
    r"判读：(i) 的充分条件在 ER 上惰性，不能作 $(L)$ 主靶；"
    r"率的负斜率只说明计数针尖，不说明柔性点数小。"
)

R_III = (
    r"**R2309-A(iii)（翻转分量分解的否决；COMPUTATIONALLY_VERIFIED 加 no-go）**："
    r"在柔性点集上定义单次交换图 $\Gamma_1$（$v\sim w$ 当某对最小横截集满足 "
    r"$B\triangle B'=\{v,w\}$）与共现图 $\Gamma_2$（$v\sim w$ 当二者同属某 "
    r"$B\triangle B'$），分量数记 $\chi_1,\chi_2$。若解空间按 $\Gamma_2$ 分量"
    r"直积分解，则 $N_K=\prod_i n_i$ 且 $\chi_2=o(n)$ 可救 (ii)。"
    r"门：`r2309_flip.py`/JSON，$" + str(FP["cases"]) + r"$ 个 ER 图"
    r"（$n=12..24$、每 $n$ 取 $10$ seed）上 $\chi_2\in\{0,1\}$ 在 "
    r"$70/70$ 出现（最大 $1$），故 $N_K=\prod_i n_i$ 是**单分量恒等式、"
    r"属重言式**，$N_K\le2^{\chi_2}$ 在 $43/70$ 失败；$\chi_1\le6$ 且"
    r"按 $\Gamma_1$ 的直积分解不成立（$\mathrm{factorization1\_all}$ 为假），"
    r"$\chi_2/n$ 斜率 $" + str(FP["trend_chi2_over_n_slope"]) + r"$。"
    r"判读：解空间是**一个连通簇**，靠四点以上高阶翻转连通，"
    r"不存在独立翻转分量的乘积结构；Dulmage–Mendelsohn 型分解整类路线关闭。"
)

R_IV = (
    r"**R2309-A(iv)（路线判决；GAP）**：解空间组合学连吃两条否决——"
    r"$\tau=\Theta(n)$ 使 $2^\tau$ 界惰性、$\chi_2\le1$ 使直积分解重言。"
    r"剩余可判定靶只剩两条：① 直接给 $\max_i n_i$（单分量内不同迹数）"
    r"的亚指数界，等价 $N_K=e^{o(n)}$ 本身，须用 $\lambda$-倾斜望远镜"
    r"（R2192-A）或层熵恒等式而非解空间分解；② 按 §10.5 触发条件把主筹码"
    r"压到 $(U)$ 的 F24 余项定号。$\delta_{\rm H}\le C$ 与 $\tau=o(n)$ "
    r"降为并行诊断，不再占主攻。P1a 仍未达成，$(U)$ 仍未动。"
)

KILL = (
    r"补充判死（R2309-A）：禁止把 $\tau=o(n)$ 当 $(L)$ 主靶"
    r"（R2309-A(ii) 的正斜率）；禁止用 $N_K\le2^\tau$ 或 $N_K\le2^{\chi_2}$ "
    r"作计数桥梁（前者松、后者 $43/70$ 假）；禁止假设解空间有独立翻转分量"
    r"直积分解（$\chi_2\le1$ $70/70$）；禁止把 Berge 私有边引理或 "
    r"$b(b(\mathcal H))=\mathcal H$ 表述为本课题新定理；"
    r"禁止把 $n\le32$ 的有限率外推当渐近定理。"
)

QUEUE = (
    r"当前队首（2026-11-06，R2309-A 后）：① 主筹码压到 $(U)$ 的 F24 "
    r"Bethe 插值余项定号，按 §6.4 的斜率半边与 R2182-A 的单序列夹逼"
    r"给一条逐图不等式；② 并行给 $\max_i n_i$ 的亚指数界，"
    r"工具限 $\lambda$-倾斜望远镜与层熵恒等式，不得再用解空间分解；"
    r"③ 低优先：Cao 条件化 $\theta$、局部类型有限化率误差、"
    r"$\bar\pi$ 与 $\mathcal D$、$\delta_{\rm H}$ 与 $\tau$ 的诊断门。"
    r"单项两轮无实质推进则全部筹码压到 $(U)$ 的 F24。"
    r"历史分层路线保留如下，不再作为主攻。"
)

REVIEW = (
    r"R2309 弧审稿结论（顶刊审稿人对抗审查，增量）。档次：解空间的横截超图"
    r"识别加两条可复核否决（$\tau$ 线性、无翻转分量分解），属结构性负结果，"
    r"比连续三轮的有限门更有判决力，但仍不含 P1a 定理，期刊档次不变（二区）。"
    r"硬伤清单：① (i) 的 $N_K\le2^\tau$ 与私有边引理是初等事实且后者属"
    r"横截理论标准结论，不得写成新定理；② (ii) 的 $108$ 与 $112$ 图、"
    r"$n\le32$、样本均值率斜率都是有限证据，正负斜率均不构成渐近定理；"
    r"③ (ii) 的 $T$ 只是三元组原子下界、未计多重见证，率下降不自动给上界；"
    r"④ (iii) 的 $\chi_2\le1$ 使分解恒等式重言，该实验的正确读法是"
    r"「无分解」而非「分解成立」，须显式写出以免被反向误引；"
    r"⑤ 自行车 clutter 非 $2$-均匀、非平衡，Kőnig–Egerváry 与 "
    r"Dulmage–Mendelsohn 不得直接套用；⑥ (iv) 的路线判决是管理决策，"
    r"不是数学定理。升档路径：① $(U)$ 的 F24 余项定号；"
    r"② $\max_i n_i$ 的亚指数界经倾斜望远镜；③ 二者均失败则回到 "
    r"$(L)$ 的层熵律。改进以通过本审查为准。"
)

README_ADD = (
    r"- `cert/r2308_triple_rate.py` / `r2308_flex.py` / `r2309_flip.py` — "
    r"R2309-A：最小去环集作为自行车 clutter 最小横截集，"
    r"$\mathrm{core}/\mathrm{supp}/\tau$ 精确门、$N_K\le2^\tau$ 与 "
    r"$\delta_{\rm H}\le\tau$ 全例成立、退火率负斜率与 $\tau/n$ 正斜率、"
    r"$\chi_2\le1$ 的翻转分量否决。"
)

NEW_LATEST = (
    r"最新 R = R2309-A。**解空间组合学收口**：R2309-A(i) 把最小去环集识别为"
    r"极小自行车 clutter 的最小横截集并给无条件 $N_K\le2^\tau$、"
    r"$\delta_{\rm H}\le\tau$；R2309-A(ii) 在 $112$ 图上给两条退火率负斜率"
    r"（$N_K$ 由 $0.1686$ 到 $0.1235$、$T$ 由 $0.3966$ 到 $0.2974$）"
    r"却在 $108$ 图上给 $\tau/n$ 正斜率 $0.002559$，否决 $\tau=o(n)$；"
    r"R2309-A(iii) 在 $70$ 图上给 $\chi_2\le1$ 全例、$N_K\le2^{\chi_2}$ "
    r"$43/70$ 失败，否决翻转分量直积分解；R2309-A(iv) 依 §10.5 把主筹码"
    r"压到 $(U)$ 的 F24 余项定号，$\delta_{\rm H}$ 与 $\tau$ 降为并行诊断。"
)

NEW_NET = (
    r"净结论：R2306-A 关闭证书弧、R2307-A 给交替区穿跨引理、R2308/R2309-A "
    r"把解空间写成 clutter blocker 后，两条自然充分条件（$\tau=o(n)$、"
    r"直积分解）均被精确门否决；解空间是一个连通簇、靠高阶翻转连通，"
    r"其计数针尖必须直接由层熵律或 $(U)$ 插值承担。"
    r"Kahn 值级 $\lambda=1$ 仍公开、$(U)$ 仍未动，P1a 未达成。"
)

NEW_NEXT = (
    r"下一动作（唯一化，R2309-A(iv)）：① 主攻 $(U)$ 的 F24 Bethe 插值余项"
    r"定号，按 §6.4 斜率半边与 R2182-A 单序列夹逼给逐图不等式；"
    r"② 并行给 $\max_i n_i$ 的亚指数界，工具限 $\lambda$-倾斜望远镜与"
    r"层熵恒等式，禁止再用解空间分解；③ 低优先保留 Cao 条件化 $\theta$、"
    r"局部类型有限化率误差、$\bar\pi$ 与 $\mathcal D$、$\delta_{\rm H}$ 与 "
    r"$\tau$ 的诊断门。两轮无实质推进则全部筹码压到 $(U)$ 的 F24。"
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
    for k, blk in enumerate((R_I, R_II, R_III, R_IV)):
        lines.insert(i + 2 + k, blk)
    lines.insert(i + 6, PLACE)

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
    assert len([l for l in lines if l.startswith("**R2309-A(")]) == 4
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
