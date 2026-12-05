# -*- coding: utf-8 -*-
"""R2306 atomic update: certificate-cone vacuity, single-negative-term form,
global gate, Kahn knowledge bottleneck, maximal-pseudoforest no-go."""
import io
import shutil

DOC = "随机图去环数.md"
IDX = "research/README.md"
BACK = "logs/backups/decycling_pre_r2306.md"
PLACE = "(__DL11__,__DB11__)"

R_I = (
    r"**R2306-A(i)（均匀权单变量 Liu 型证书锥的空性；PROVED-恒等式加精确 no-go）**："
    r"`r2306_schur_cert.py` 在 $K_5$ 不交边对 $(0,7)$ 上给 $\Delta(t)=100t^5+84t^4+24t^3+2t^2$，"
    r"负系数 $0$，故 $\Delta-\sum_\nu\lambda_\nu\mathcal S_3(t^{a_\nu},t^{b_\nu},t^{c_\nu})\succeq_{\rm coeff}0$ "
    r"在 $\lambda_\nu\equiv0$、$R=\Delta$ 处已平凡可行；$\mathrm{cmax}=4,5,6,7$ 四个 LP"
    r"（候选 $30,50,77,112$）全部 $\mathrm{n\_used}=0$、$\mathrm{remainder\_min}=0$。"
    r"推论：R2305-A(ii) 的第 ① 项若在均匀权单变量特化加系数级锥上执行，"
    r"所得 $Q=R+\sum W_\nu B_\nu$ 恒为 $Q=R$ 的重言式，该动作判死；"
    r"非平凡证书必须移到多元边权环或 (ii) 的单负项分解。"
    r"门：`r2306_schur_cert.py`/JSON，$4$ 个 LP，$cmax\le7$。"
)

R_II = (
    r"**R2306-A(ii)（五类单负项精确分解与交叉类承重；PROVED-恒等式加精确门）**："
    r"设 $H=G-\{e,f\}$，按 $e,f$ 各自可加性把 $H$ 的森林 GF 分为 $A_{11},A_{10},A_{01},A_{00}$，"
    r"$X$ 为两者各自可加但联合不可加的交叉类，$D=Z_{H_{ef}}=A_{11}-X$ 为联合可加类。"
    r"则 $\Delta_{ef}^G(t)=Z_{H_e}Z_{H_f}-Z_HZ_{H_{ef}}=A_{10}A_{01}+X(Z_H-A_{00})-D A_{00}$："
    r"由 $Z_G=Z_H+tZ_{H_e}+tZ_{H_f}+t^2D$、$Z_e=Z_{H_e}+tD$、$Z_f=Z_{H_f}+tD$、$Z_{ef}=D$，"
    r"$t$ 与 $t^2$ 项精确相消，再代入 $Z_{H_e}=A_{11}+A_{10}$、$Z_{H_f}=A_{11}+A_{01}$、"
    r"$Z_H=A_{11}+A_{10}+A_{01}+A_{00}$ 展开即得。首个等号是 arXiv:2610.00549 Lemma 3.1 的"
    r"均匀权版本，与 R1959-A 的 $[Z_{G-e}Z_{G-f}-Z_GZ_{G-e-f}]/t^2$ 同形，属再发现；"
    r"增量是逐次系数的单负项形式：五项中仅 $-D A_{00}$ 带负号，故 "
    r"$\Delta\succeq_{\rm coeff}0\iff A_{10}A_{01}+X(Z_H-A_{00})\succeq_{\rm coeff}D A_{00}$，"
    r"是一条按次数分级的双森林单射。门：`r2306_class_identity.py`/JSON，"
    r"$10$ 具名图 $276$ 个边对，全森林枚举、删—缩、五类公式三引擎逐系数恒等 $276/276$，"
    r"$X\ne0$ 在 $276/276$，$D A_{00}$ 有正系数 $258/276$，$A_{10}A_{01}$ 单独支配 $18/276$，"
    r"全正项支配 $276/276$；`r2306_crossing_bottleneck.py`/JSON 在 $62$ 例上给 "
    r"$X(Z_H-A_{00})$ 单独支配 $49/62$、两项须合用 $13/62$、交叉类为零 $0/62$。"
    r"判读：只用单一可加类的双森林注入（R2069/R2140 五格桶 Hall）不能承担 $D A_{00}$，"
    r"这把 R2281-A 自由五计数环的 $ne$ 瓶颈缩小为一条具体乘积。"
)

R_III = (
    r"**R2306-A(iii)（均匀权系数级 Rayleigh 的全局精确门与平行边口径；COMPUTATIONALLY_VERIFIED 加 no-go）**："
    r"`r2306_rayleigh_exhaustive.py`/JSON 用精确整数删—缩引擎在 $34\,121$ 个图、"
    r"$924\,749$ 个边对上给 $\Delta_{ef}(t)\succeq_{\rm coeff}0$ 零违例，"
    r"含 $n=6$ 全部 $32\,752$ 个简单图 $860\,160$ 对、$n\le5$ 全部 $1\,070$ 图 $11\,760$ 对、"
    r"$1\,012$ 个带一条平行边的 $5$ 点多重图 $16\,575$ 对、$n=7..16$ 随机图与 $7$ 个具名稠密图；"
    r"$124\,930$ 个正有理点值级评估零负。`r2306_univariate_rayleigh.py`/JSON 另给 "
    r"$400$ 个随机图 $40\,480$ 对与 $242\,880$ 个正有理点零负，双引擎交叉核验 $36/36$ 逐项一致。"
    r"平行边口径 no-go：删—缩引擎对平行 $e,f$ 误取 $Z_{H_{ef}}\ne0$，"
    r"未修正时 $1\,012/1\,012$ 图全部伪出负系数（最负 $-5240$）与 $140$ 个负值级评估；"
    r"正确口径是 $Z_{ef}\equiv0$ 使 $\Delta=Z_eZ_f\succeq_{\rm coeff}0$（D-322 复现），"
    r"已在 `pmin` 中显式分支并重跑清零。门的对象与定义域按 §0.4(d) 逐块声明。"
)

R_IV = (
    r"**R2306-A(iv)（Kahn 知识瓶颈的一手定标与证书弧路线判决；文献复核加路线判决）**："
    r"arXiv:2610.00549v1 一手全文复核：Conjecture 1.2 为 "
    r"$\mathcal R_{ef}(Z_G^{\mathcal F})(\lambda\mathbf 1)\ge0$ 对一切有限图、一切 $\lambda>0$ "
    r"与一切不同边对，引言明确「即使 $\lambda=1$ 的均匀森林测度猜想也未在一般图上解决」；"
    r"Grimmett–Winkler 只验证 $n\le8$ 全简单图与 $n=9$、$m\le18$ 的值级 p-NC，"
    r"Lorentzian 只给 $Z\partial_{ef}Z\le2(1-1/\vert E\vert)\partial_eZ\partial_fZ$ 的"
    r"松弛因子 $2$，$\mathcal S_8$ 拟阵无负相关而 Feder–Mihail 平衡拟阵定理不解释该猜想。"
    r"故 (iii) 的系数级陈述对一切图成立将**直接推出这一公开猜想**，任何有限门都不改变"
    r"`BLOCKED-BY-OPEN-CONJECTURE(Kahn)` 状态；R2281–R2305 的证书弧作为 P1a 主攻线关闭，"
    r"其 no-go 仍有效但不再作为收窄窗口的筹码。与 R2270-A/R2300-A(ii) 的迁移判断一致，"
    r"增量是把知识瓶颈定标到「值级 $\lambda=1$ 亦开、松弛因子恰 $2$」并给出可执行判决。"
)

R_V = (
    r"**R2306-A(v)（极大伪森林首矩充分条件的否决；PROVED-两行恒等式加精确 no-go）**："
    r"伪森林族对顶点遗传，故 $A$ 全局极大（无非空 $R\subseteq V\setminus A$ 使 $A\cup R$ 仍伪森林）"
    r"当且仅当无可加单点 $g(A)=0$：若 $A\cup R$ 伪森林且 $v\in R$，则 $A\cup\{v\}$ 是其诱导子图，"
    r"仍伪森林。又最大层 $K$ 上每个 $A\in\mathcal A_K$ 必极大，故 $N_K^{**}=N_K$ 精确相等，"
    r"R2173-A(iii) 的充分条件 $\sum_k\mathbb E[N_k^{**}]=e^{o(n)}$ 因蕴含 "
    r"$\mathbb E[N_K]=e^{o(n)}$ 而是 $(L)$ 的退火型严格加强。"
    r"门：`r2306_maximal_pf.py`/JSON，$120$ 个 ER 图（$n=10..18$、$c=3,6$）上 "
    r"$N_K^{**}=N_K$ 与延拓恒等式 $\sum_{A\in\mathcal A_k}g(A)=(k+1)N_{k+1}$ 各 $120/120$；"
    r"$c=3$ 每 $n$ 取 $30$ seed 给 $\mathbb E[\sum_kM_k]=15.9,42.83,85.6$（$n=10,12,14$），"
    r"率 $\frac1n\log$ 为 $0.2766,0.3131,0.3178>0$ 且不降，$n=10..18$ 单图率上界 $0.4198$，"
    r"极大集占全部伪森林比例 $0.0709\to0.0076$ 递减但绝对数仍指数增长。"
    r"判读：该 Kahn-free 首矩充分条件在 ER 上失败（`COMPUTATIONALLY_VERIFIED`，有限 $n$，非定理）；"
    r"机制是极大伪森林虽占比递减却仍指数多，非 $(L)$ 的否证。"
)

KILL = (
    r"补充判死（R2306-A）：禁止在均匀权单变量特化加系数级锥上继续搜 Liu/Schur 型加权 SOS "
    r"证书（R2306-A(i) 的平凡可行）；禁止把删—缩引擎直接用于平行 $e,f$（R2306-A(iii) 的 "
    r"$1\,012$ 例伪反例）；禁止把有限系数级门当 Kahn 猜想的近似证明（R2306-A(iv)）；"
    r"禁止用 R2173-A(iii) 的极大首矩条件作 $(L)$ 的退火路线（R2306-A(v)）。"
)

QUEUE = (
    r"当前队首（2026-11-06，R2306-A 后）：① 形式判死——均匀权单变量系数锥上的 Liu/Schur "
    r"证书（R2306-A(i)）；② 主筹码前移到 $\delta_{\rm H}\le C$ 的 whp 结构证明"
    r"（R2240-A/R2271-A，与 $\mathcal K$ 独立），先给 $\delta_{\rm H}(G)=\delta_{\rm H}(C_2)$ "
    r"的精确门与最小去环集的局部交换结构；③ 并行低优先：Cao 条件化 $\theta$ 在 $K_{m,n}$ "
    r"的复核、R2305-A(iii) 局部类型有限化的率误差严格界、$\bar\pi$ 与 $\mathcal D$ 的有效估计、"
    r"$(U)$ 顶层计数比。R2306-A(ii) 的单负项 $D A_{00}$ 作为独立靶保留在多元坐标环，"
    r"不再占主攻。三项两轮无实质推进则把全部筹码压到 $(U)$ 的 F24 余项定号。"
    r"历史分层路线保留如下，不再作为主攻。"
)

REVIEW = (
    r"R2306 弧审稿结论（顶刊审稿人对抗审查，增量）。档次：证书锥空性判死、单负项分级形式、"
    r"$924\,749$ 对精确门、Kahn 知识瓶颈一手定标与两条 Kahn-free 入口的否决，属方法论与"
    r"瓶颈刻画级增量，不含 P1a 定理，期刊档次不变（二区）；只有 $\delta_{\rm H}\le C$ 的"
    r"whp 结构定理才能升档。硬伤清单：① R2306-A(ii) 的首个等号是 arXiv:2610.00549 "
    r"Lemma 3.1 与 R1959-A 的再发现，增量只在单负项与门，不得写成新定理；"
    r"② (iii) 的 $924\,749$ 对、$367\,810$ 个正有理点是有限精确门，系数级全图陈述严格"
    r"强于公开猜想，门再大也不改变 `BLOCKED`；③ (v) 的否决只在 $n\le18$ 的 $120$ 例与 "
    r"$30$ seed 首矩平均上，率 $0.2766\to0.3178$ 属有限外推，须标 "
    r"`COMPUTATIONALLY_VERIFIED` 且不得写成「极大首矩条件已被否证」；④ (i) 的空性只对"
    r"均匀权单变量系数锥成立，不否定 Liu 型证书在多元或条件化坐标上的价值；"
    r"⑤ (iv) 的路线判决是管理决策而非数学定理，$\delta_{\rm H}\le C$ 本身只有 "
    r"$n_c\le66$ 的 $40$ 例；⑥ 平行边修正属工程 bug，不入证明链，须以显式分支加回归门"
    r"固化。升档路径：① 给 $X(Z_H-A_{00})\succeq D A_{00}$ 的次数分级单射并先在 SP 与 "
    r"cactus 上闭合；② 把 $\delta_{\rm H}\le C$ 证成 whp 结构定理；③ 把 (v) 的首矩指数率"
    r"解析化给全体 $n$ 的严格下界；④ 三项均失败则转 $(U)$ 的 F24 余项定号。"
    r"改进以通过本审查为准。"
)

README_ADD = (
    r"- `cert/r2306_schur_cert.py` / `r2306_univariate_rayleigh.py` / "
    r"`r2306_rayleigh_exhaustive.py` / `r2306_class_identity.py` / "
    r"`r2306_crossing_bottleneck.py` / `r2306_maximal_pf.py` — R2306-A：Schur LP 证书锥"
    r"空性、$n=6$ 全简单图 $860\,160$ 对与合计 $924\,749$ 对的均匀权系数级 Rayleigh 精确门、"
    r"平行边口径修正、五类单负项恒等式与交叉类承重、极大伪森林首矩充分条件否决。"
)

NEW_LATEST = (
    r"最新 R = R2306-A。**证书弧收口**：R2306-A(i) 判死 R2305-A(ii)① 的 Liu 型加权 SOS LP"
    r"（均匀权单变量上 $\Delta\succeq_{\rm coeff}0$ 已使证书锥平凡可行）；R2306-A(ii) 把 "
    r"Rayleigh 差写成五类单负项 $\Delta=A_{10}A_{01}+X(Z_H-A_{00})-D A_{00}$ 并证交叉类 "
    r"$X$ 承重；R2306-A(iii) 给 $34\,121$ 图 $924\,749$ 对零违例精确门并修正平行边伪反例；"
    r"R2306-A(iv) 把 Kahn 知识瓶颈定标到 $\lambda=1$ 亦开、松弛因子恰 $2$，"
    r"据此关闭证书弧作 P1a 主攻线；R2306-A(v) 否决 R2173-A(iii) 的极大首矩 Kahn-free 入口。"
)

NEW_NET = (
    r"净结论：R2306-A 把「这些方法为何全部失败」收敛到两条可判定陈述——"
    r"(a) 均匀权单变量系数级 Kahn 严格强于仍公开的一般图 $\lambda=1$ 均匀森林猜想，"
    r"故有限证书搜索既不可能给出证明、也不构成数值逼近；(b) 唯一非平凡载荷是 "
    r"$-D A_{00}$ 这一条乘积，且吸收它必须同时使用交叉类 $X$ 与单可加类乘积。"
    r"主筹码据此移向与 $\mathcal K$ 独立的 $\delta_{\rm H}\le C$；$(L)$ 的熵/散度恒等式、"
    r"方差超可加性、全 $L$ 显号证书仍有效；$(U)$ 仍未动，P1a 未达成。"
)

NEW_NEXT = (
    r"下一动作（唯一化，R2306-A(iv)）：① 用精确枚举给 $\delta_{\rm H}(G)=\delta_{\rm H}(C_2)$ "
    r"与最小去环集局部交换结构的门，测 $\delta_{\rm H}$ 随 $n$ 的增长率并定标 $C$；"
    r"② 在 2-核上写「对称差连通块尺寸有界」的交换引理，目标 $\delta_{\rm H}=o(n)$ whp，"
    r"由 R2240-A 直接给 $(L)$；③ 并行低优先保留 Cao 条件化 $\theta$、局部类型有限化率误差、"
    r"$\bar\pi$ 与 $\mathcal D$ 估计、$(U)$ 顶层计数比。两轮无实质推进转 $(U)$ 的 F24 余项定号。"
)

NEW_STATS = (
    r"文档统计：唯一权威 `随机图去环数.md`；每轮按 §0.5 备份、单次原子写入、"
    r"行数与字节差分写入 R 块末，写后由 `doc_guard.py` 复核指纹与四查。"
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

    for pre, new in (("最新 R = R2305-A。", NEW_LATEST),
                     ("净结论：全部路线失败有统一根源", NEW_NET),
                     ("下一动作（唯一化，R2305-A(ii)）：", NEW_NEXT)):
        i, _ = one(lines, pre)
        lines[i] = new
    i, _ = one(lines, "下一动作（唯一化，R2306-A(iv)）：")
    lines.insert(i + 1, NEW_STATS)
    lines.insert(i + 2, "")

    i, _ = one(lines, "(Δ行 +7, ΔB +4357)")
    lines.insert(i + 1, "")
    for k, blk in enumerate((R_I, R_II, R_III, R_IV, R_V)):
        lines.insert(i + 2 + k, blk)
    lines.insert(i + 7, PLACE)
    marker_pos = i + 7

    i, _ = one(lines, "补充判死（R2305-A）：")
    lines.insert(i + 1, KILL)
    i, _ = one(lines, "当前队首（2026-11-06，R2305-A 后）：")
    lines[i] = QUEUE
    i, _ = one(lines, "R2305 弧审稿结论（顶刊审稿人对抗审查，增量）。")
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
    assert len([l for l in lines if l.startswith("**R2306-A(")]) == 5
    assert PLACE not in text
    with io.open(DOC, "w", encoding="utf-8", newline="\n") as fh:
        fh.write(text)

    rl = open(IDX, "rb").read().decode("utf-8").split("\n")
    assert not any(x.startswith("- `cert/r2306_schur_cert.py`") for x in rl)
    pos = len(rl) - 1
    while pos > 0 and rl[pos - 1] == "":
        pos -= 1
    rl.insert(pos, README_ADD)
    with io.open(IDX, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("\n".join(rl))
    print("DIFF", final, "lines", nb, "->", len(lines),
          "bytes", baseb, "->", len(data), "marker_pos", marker_pos)


if __name__ == "__main__":
    main()
