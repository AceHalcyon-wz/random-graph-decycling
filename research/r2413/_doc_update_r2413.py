# -*- coding: utf-8 -*-
"""R2413-A atomic doc update."""
import io, os, shutil, hashlib

ROOT = r"D:\Users\15272\Desktop\AI4MATH"
DOC = os.path.join(ROOT, "随机图去环数.md")
IDX = os.path.join(ROOT, "research", "README.md")
BAK = os.path.join(ROOT, "logs", "backups")
EXPECT_SHA = None  # computed from live file at run time (single writer)

R = r'''**R2413-A（$(L)$ 的精确二项矩层级、零温支撑定位与低阶负 excursion 靶心的形式化否定；状态 `PROVED` 加 `CONDITIONAL` 加 `COMPUTATIONALLY_VERIFIED`）**：T 校准为跨模型口径转换与顶点／边双分次接口态空间：把 R2410-A 的 Abel 权重与 R2412-A 的零温 Möbius 核放到同一反射坐标，检验 §10.5 队首①（定标 $C_j$ 首个负值位置 $j_0=s_{\min}$ 与低阶负 excursion）是否落在 $(L)$ 的定义域；对象为有限简单图、$N_k$、$K=k_{\max}$、$E_0=n-K$、$c_j$、$C_j=\sum_{i\le j}c_i$、$\pi_j=\binom{n-j}{K-j}/\binom nK$、$M_H(w)=\sum_jc_jw^j$、$I_H(z)=\sum_{k\le K}N_kz^k$、$\mathcal W$、$s_{\min}=\min_{S\in\mathcal W}\vert S\vert$；量词为一切 $E_0\ge1$ 的有限简单图与一切 $0\le r\le E_0-1$；定义域为 P1a 定义域（§0.4(d)），无 surrogate gauge、无空腔读数入链。

(i) 反射权重恒等式（`PROVED`，全称、精确）：$\pi_j-\pi_{j+1}=\binom{n-1-j}{E_0-1}/\binom n{E_0}=\binom{n-1-j}{E_0-1}/\binom nK$（Pascal 一步，sympy 符号残差 0）。故 R2410-A(ii) 的 Abel 权重与 R2412-A 的零温二项核是同一测度在 $j\mapsto n-1-j$ 下的两个读数，$\mu_K=\sum_jC_j(\pi_j-\pi_{j+1})$ 与 $N_K=(-1)^{E_0+1}\sum_jC_j\binom j{E_0-1}$ 不是两条独立恒等式。

(ii) 双核恒等式与反对称矩约束（`PROVED`）：$N_K=\sum_jC_j\binom{n-1-j}{E_0-1}=(-1)^{E_0+1}\sum_jC_j\binom j{E_0-1}$，等价地 $\sum_jC_j\left[\binom{n-1-j}{E_0-1}-(-1)^{E_0+1}\binom j{E_0-1}\right]=0$；这是 $(C_j)$ 的一个全称线性约束，与图结构无关。

(iii) 精确二项矩层级（`PROVED`，本条核心）：$\sum_jC_j\binom jr\equiv0$ 对一切 $0\le r\le E_0-2$，且 $\sum_jC_j\binom j{E_0-1}=(-1)^{E_0+1}N_K\ne0$。机制：$M_H(w)=(1-w)^{E_0}Q(w)$ 给 $M_H^{(r)}(1)=0$（$r\le E_0-1$），Abel 分部求和把 $c_j$ 的 $r$ 阶矩转为 $C_j$ 的 $r-1$ 阶矩。故 $(L)\iff$ 序列 $(C_j)$ 的**首个非零二项矩**（阶 $E_0-1=\Theta(n)$）为 $e^{o(n)}$；这是「高阶项精确相消」在 $(L)$ 靶量上的精确证书：低阶 $E_0-1$ 个矩恒等消失，无一可承载 $(L)$。

(iv) 零温支撑定位（`PROVED`）：$\binom j{E_0-1}=0$ 对 $j<E_0-1$，故 $N_K=(-1)^{E_0+1}\sum_{j=E_0-1}^{n-1}C_j\binom j{E_0-1}$（恰 $K+1$ 项），$(L)$ 只依赖 $(C_j)$ 在 $j\ge E_0-1=(1-\kappa)n-1$ 的**尾段**；由 R2411-A 的 $j_0=s_{\min}$ 与 §0.0 的「小 $x$ 率斜率 $\log(1/\kappa)$」口径，$j_0/n\to0$ 而 $(E_0-1)/n\to1-\kappa_q>0$，故低阶负 excursion 的形状（首个负值位置、$j_0$ 处量级）**在代数上不进入** $(L)$：它既不是 $(L)$ 的必要刻画也不是充分刻画，`CONDITIONAL` 于 $K/n\to\kappa$ 与 $s_{\min}=o(n)$（后者仍为 §0.0 队首④ 的开放统计）。这把 GAP-11 的义务从「构造体现负 $C_j$ 相消的率级证书」精确改形为「$E_0-1$ 阶单个尾段二项矩的指数相消」，并把 §10.5 队首①的 $C_j$ 符号剖面定标降为辅助探针。

(v) 奇偶二分（`PROVED`，无条件有限图定理）：$E_0$ 偶时 $(-1)^{E_0+1}=-1$，而 $N_K\ge1$、$\binom j{E_0-1}\ge0$，故必存在 $j$ 使 $C_j<0$；不需 $(L)$ 假设。这是 R2410-A(v)「$(L)\Rightarrow\exists C_j<0$」在偶 $E_0$ 上的无条件强化；$E_0$ 奇时两核同号、$N_K$ 是 $e^{\Theta(n)}$ 量级显号核的共同值，$(L)$ 要求指数质量精确相消。门中 $E_0\ge1$ 共 452 例，偶 $E_0$ 24 例全部出现负 $C_j$（0/24 反例），奇 $E_0$ 中 307/428 例 $C_j$ 全非负（与 R2410-A(iii) 的 $7/36$ 同向，且给出其奇偶归属）。

(vi) 平凡性与口径自检（`PROVED`）：(i)(ii)(iii) 是 R2412-A(i) 的 $(1-w)^{E_0}$ 因子加 Pascal／Abel 的代数重排（平凡），增量在 (iii) 的**首个非零矩**识别、(iv) 的靶心否定与 (v) 的无条件奇偶定理；(iv) 的率级分离条件于 $K/n\to\kappa$ 与 $s_{\min}=o(n)$，两者在 §2.3 与 §0.0 队首④ 分别是 `COMPUTATIONALLY_VERIFIED` 与 `OPEN`，故不得读作「R2411-A 率定位引理已判否」；(iii) 的矩层级是有限图全称恒等式，不依赖任何渐近输入；$C_j$ 在高 $j$ 累加了低阶 $c_i$，故 (iv) 否定的是低阶**形状**的靶心地位，不是否定低阶 $c_i$ 进入尾段 $C_j$；未把「门全绿」读作 $(L)$ 进展。

门：`research/r2413/zero_temp_support.py`、`decycling_results/finiten/r2413_zero_temp_support_full.json`（源证书 `r2412_zero_temp_mobius_full.json`）、`logs/r2413_zero_temp_support_full.log`、`logs/r2413_stdout.log`；1130 图、$E_0\ge1$ 有效域 452 例、非退化 340 例单独全过；Fraction 精确、独立第二引擎（由 $c_j$ 重累积 $C_j$ 并核 $C_n=0$）、sympy Pascal 符号残差 0 与 $\partial_w^4[(1-w)^4(Q_0+2(w-1))]\vert_{w=1}=24Q_0$、$E_0\ge1$ 上 11 项精确判据 452/452、判别性 control 接受 6 个正确恒等式并拒绝 11 个故意错解（$\pi_j$ 直接当权重、低阶核非零、零温符号翻转、无反对称约束、偶 $E_0$ 可全非负、支撑为全 $n+1$ 项、$\gamma_n=0$、仅 Abel 权重给 $N_K$、截断在 $s_{\min}$、两核不等、高阶核恒 1）；numpy 未入门，浮点仅用于 $\gamma_n$ 率级展示。有限 $n\le8$ 门的 $E_0$ 取值集中在 $1..3$，故 (iv) 的 $\Theta(n)$ 尾段分离**不能**由该门验证（门只验恒等式），率级陈述条件于外推，如实标注。

适用与残余：恒等式与奇偶定理无条件、无 $o(1)$、无空腔；(iv) 的否定只针对「以 $j_0=s_{\min}$ 与低阶负 excursion 量为 $(L)$ 主靶」这一策略，不动 R2410-A／R2411-A 的定理本身；$\gamma_n=\frac1n\log\big(\sum_{j\ge E_0-1}\vert C_j\vert\binom j{E_0-1}/N_K\big)$ 在 129 个非退化非平凡实例上取值 $0.063853$ 至 $0.505381$、均值 $0.190174$，仅作 `HEURISTIC` 定标，与 R2351-A 的 $(U)$ 侧 $\ge\log c$ 及 R2392-A(iii) $\gamma_{\rm alg}=\log c+o(1)$ 是不同坐标率函数，不作等同；未触及 Bethe 层 $o(n)$ 相消，未证 $(U)$／$(L)$／P1a。改进：甲，在 $n\le66$ 精确谱上定标 $E_0-1$ 阶尾段二项矩与 $\gamma_n$，检验其是否随 $n$ 趋于 $\log c$（去条件化）；乙，用 (iii) 的 $E_0-1$ 个恒等消失矩构造尾段 $C_j$ 的显式有限显号和，把 $(L)$ 化为单个非负因子；丙，把 (ii) 的反对称约束接到 $\tilde Q/Q$ 跨模型接口；丁，证 $s_{\min}=o(n)$ whp 以去掉 (iv) 的条件。$(\Delta\text{行},\Delta B)$：__DL__, __DB__。
'''

SEC00 = r'''### 0.0 当前前线

最新 R = R2413-A。P1a 未达成；$(U)$、$(L)$ 均未证；$\mathcal K$ 仍 `CONDITIONAL`。

R2412-A 证 $M_H(w)=(1-w)^{E_0}Q(w)$（$Q(1)=N_K$、$\mathrm{ord}_{w=1}M_H=E_0$ 恰）、$N_K=(-1)^{E_0+1}\sum_jC_j\binom j{E_0-1}$、$\tilde Z_G/I_H=\tilde Q/Q$（跨模型冻结因子精确消去），并给 $\frac1n\log N_K=-\frac1n\sum_{\ell\le K}\log\vert z_\ell\vert$ 与零-free 域形式化 no-go（Shearer／Scott–Sokal 队首整族判死）。

R2413-A 证精确二项矩层级 $\sum_jC_j\binom jr\equiv0$（$0\le r\le E_0-2$）且首个非零矩（阶 $E_0-1$）等于 $\pm N_K$，把 $(L)$ 化为一个 $\Theta(n)$ 阶尾段二项矩的指数相消；由此否定「以 $j_0=s_{\min}$ 低阶负 excursion 为 $(L)$ 主靶」的策略，并证 $E_0$ 偶时 $\exists C_j<0$ 无条件成立（R2410-A(v) 的强化）。状态 `PROVED` 加 `CONDITIONAL`。

下一步：① 在 $n\le66$ 精确谱定标 $E_0-1$ 阶尾段二项矩与 $\gamma_n$，检验其是否趋于 $\log c$；② 用 $E_0-1$ 个恒等消失矩构造尾段 $C_j$ 的显式有限显号正和；③ 把 R2413-A(ii) 反对称约束接到 $\tilde Q/Q$ 与真实 BP 不动点 $Z_B$ 给 $\sigma_B(\beta)$ 判据；④ 给 $s_{\min}=o(n)$ whp 以去掉率级否定的条件；⑤ 继续 §10.4 内点显号恒等式全局构造。'''

GAP = r'''GAP-11 八更新（R2413-A）：R2412-A 把义务定到 $E_0$ 阶二项矩与零点模几何平均；R2413-A 进一步证 $\sum_jC_j\binom jr\equiv0$ 对一切 $0\le r\le E_0-2$、首个非零矩在阶 $E_0-1$ 且等于 $\pm N_K$，故 $(L)\iff$ 单个 $\Theta(n)$ 阶尾段二项矩为 $e^{o(n)}$。低阶 $E_0-1$ 个矩无容量承载 $(L)$，R2411-A 的 $j_0=s_{\min}$ 与低阶负 excursion 量级降为辅助探针（`CONDITIONAL` 于 $K/n\to\kappa$ 与 $s_{\min}=o(n)$）。剩余义务精确为「构造该尾段矩的显式有限显号和／非负因子」加「零点模几何平均 $\to1$ 的带号相消显号载体」。状态 `GAP`。'''

QUEUE = r'''当前队首（R2413-A 后）：① 在 $n\le66$ 精确谱定标 $E_0-1$ 阶尾段二项矩 $\sum_{j\ge E_0-1}C_j\binom j{E_0-1}$ 与 $\gamma_n$，检验 $\gamma_n\to\log c$ 是否成立（去条件化，接 R2351-A 与 R2392-A(iii)）；② 用 R2413-A(iii) 的 $E_0-1$ 个恒等消失矩把尾段 $C_j$ 写成显式有限显号正和，把 $(L)$ 化为单个非负因子；③ 把 R2413-A(ii) 的反对称矩约束与 R2412-A(iii) 的 $\tilde Q/Q$ 接到真实 BP 不动点 $Z_B$，给 $\sigma_B(\beta)$ 的 $o(n)$ 相消判据（跨模型）；④ 证 $s_{\min}=o(n)$ whp 并给 $W$ 的 ER 统计，去掉 R2413-A(iv) 率级否定的条件；⑤ 在 $Q$ 零点坐标给几何平均 $\frac1n\sum_\ell\log\vert z_\ell\vert\to0$ 的显号载体（Jensen 围道、辐角原理；禁止零-free 域）。禁止再用 Shearer／Scott–Sokal 零-free 域、Cauchy／Eneström–Kakeya 根界、以 $j_0=s_{\min}$ 低阶负 excursion 为 $(L)$ 主靶、纯归一化约束、固定深度截断、众数位置加天花板、中间层加 KK 传播、二阶 Janson／Suen、见证超图坐标内显号正和六族。'''

REVIEW = r'''R2413 弧：自审（顶刊审稿人标准，不使用子代理）。档次：中科院二区固定图精确证书加一条无条件奇偶定理与一条坐标级策略否定，不推进 $(U)$／$(L)$／P1a。硬伤：H1 (i)(ii)(iii) 是 R2412-A(i) 因子加 Pascal／Abel 的代数重排（平凡），增量只在 (iii) 的首个非零矩识别、(iv) 的策略否定与 (v) 的奇偶定理；H2 (iv) 的 $\Theta(n)$ 尾段分离条件于 $K/n\to\kappa$（§2.3 仅 `COMPUTATIONALLY_VERIFIED`）与 $s_{\min}=o(n)$（§0.0 队首④ `OPEN`），有限 $n\le8$ 门的 $E_0\in\{1,2,3\}$ 根本不展现该分离，门只验恒等式不验率级，禁止读作 R2411-A 已判否；H3 (iv) 否定的是低阶**形状**的靶心地位，因尾段 $C_j$ 累加了低阶 $c_i$，不得扩大为「低阶结构对 $(L)$ 无影响」；H4 (v) 的奇偶定理是全称有限图定理但只在 452 个 $E_0\ge1$ 实例上验（偶 $E_0$ 仅 24 例），全称性来自符号论证而非门；H5 $\gamma_n$ 只在 129 个 $n\le8$ 实例上作 `HEURISTIC` 展示，与 $\log c$ 的数值比较无率级意义，不作等同；H6 判别性 control 的正确解与恒等式同源，独立第二引擎（重累积 $C_j$ 并核 $C_n=0$）、sympy 符号残差与 11 个故意错解提供非同源判别；H7 未触及 Kahn／$(L)$ 不可约核、Bethe 层 $o(n)$ 相消与 $(U)$，只收窄 $(L)$ 的坐标；H8 源证书 R2412-A 的 $n\le8$ 图族本身不能代表 ER 2-核率级行为。升档路径：甲，$n\le66$ 精确谱定标尾段矩与 $\gamma_n$（最高价值）；乙，用恒等消失矩构造尾段显号正和；丙，反对称约束接 $Z_B$；丁，证 $s_{\min}=o(n)$ whp。改进以通过审查为准：H1–H8 已如实标注，未把 452/452 门全绿或 11 错解全拒读作 $(L)$ 进展；本条实质推进是精确矩层级加策略级 no-go，不是 P1a 的证明。'''

IDX_ADD = r'''
### R2413-A 脚本（2026-11-13；精确二项矩层级、零温支撑定位与低阶靶心否定）

- `r2413/zero_temp_support.py` — 主门：$\pi_j-\pi_{j+1}=\binom{n-1-j}{E_0-1}/\binom n{E_0}$ 反射权重、双核恒等式与反对称矩约束、$\sum_jC_j\binom jr\equiv0$（$0\le r\le E_0-2$）与首个非零矩、$N_K$ 仅依赖 $j\ge E_0-1$ 的尾段、$E_0$ 偶 $\Rightarrow\exists C_j<0$ 无条件定理、$\gamma_n$ 率级展示；1130 图有效域 452 例、Fraction 精确、独立重累积引擎、sympy Pascal 符号残差 0、11 项判据 452/452、判别性 control 接受 6 正确解拒绝 11 故意错解。JSON `finiten/r2413_zero_temp_support_full.json`（源 `r2412_zero_temp_mobius_full.json`），日志 `logs/r2413_zero_temp_support_full.log` 与 `logs/r2413_stdout.log`。
- 口径禁令（R2413-A，§11.6）：恒等式属代数重排，增量在首个非零矩识别、策略级 no-go 与奇偶定理；率级分离条件于 $K/n\to\kappa$ 与 $s_{\min}=o(n)$，$n\le8$ 门不验证 $\Theta(n)$ 分离；$\gamma_n$ 仅 `HEURISTIC`，不与 $\log c$ 等同；否定对象是低阶形状的靶心地位而非低阶 $c_i$ 对尾段 $C_j$ 的贡献；未触及 Bethe 层 $o(n)$ 相消，未证 $(U)$／$(L)$／P1a。'''


def main():
    raw = io.open(DOC, "rb").read()
    s0 = raw.decode("utf-8")
    pre_sha = hashlib.sha256(raw).hexdigest()
    orig_lines, orig_bytes = len(s0.split("\n")), len(raw)
    assert "\r" not in s0 and "\t" not in s0 and "|" not in s0
    assert s0.count("**R2412-A") == 1 and "**R2413-A" not in s0

    os.makedirs(BAK, exist_ok=True)
    bpath = os.path.join(BAK, "随机图去环数_2026-11-13_pre-r2413.md")
    if not os.path.exists(bpath):
        shutil.copy2(DOC, bpath)
    assert os.path.getsize(bpath) == orig_bytes

    s = s0
    a = "\n### 2.5 三枚障碍与同源核\n"
    assert s.count(a) == 1
    s = s.replace(a, "\n" + R + "\n\n### 2.5 三枚障碍与同源核\n", 1)

    h, rest = s.split("### 0.0 当前前线\n", 1)
    body, tail = rest.split("### 0.1 对象与目标", 1)
    assert "### " not in body
    s = h + SEC00 + "\n\n### 0.1 对象与目标" + tail

    a = "\n### 10.4 统一障碍\n"
    assert s.count(a) == 1
    s = s.replace(a, "\n" + GAP + "\n\n### 10.4 统一障碍\n", 1)

    a = "当前队首（R2412-A 后）："
    assert s.count(a) == 1
    s = s.replace(a, QUEUE + "\n\n历史队首（R2412-A 后）：", 1)

    a = "\n## 12 当前状态、依赖地图与下一步\n"
    assert s.count(a) == 1
    s = s.replace(a, "\n" + REVIEW + "\n\n## 12 当前状态、依赖地图与下一步\n", 1)

    dl = db = 0
    for _ in range(8):
        t = s.replace("__DL__", "+%d" % dl).replace("__DB__", "+%d" % db)
        b = t.encode("utf-8")
        ndl = len(t.split("\n")) - orig_lines
        ndb = len(b) - orig_bytes
        if (ndl, ndb) == (dl, db):
            break
        dl, db = ndl, ndb
    s = t
    assert "__DL__" not in s and "__DB__" not in s
    assert "\r" not in s and "\t" not in s and "|" not in s
    assert s.count("$") % 2 == 0
    assert s.count("### 0.0 当前前线") == 1
    assert s.count("**R2413-A") == 1
    assert s.count("当前队首（R2413-A 后）") == 1
    assert s.count("### 2.5 三枚障碍与同源核") == 1
    assert s.startswith("# 随机图去环数")

    tmp = DOC + ".r2413.tmp"
    with io.open(tmp, "wb") as f:
        f.write(s.encode("utf-8"))
    os.replace(tmp, DOC)

    s2 = io.open(IDX, "rb").read().decode("utf-8")
    assert "### R2413-A 脚本" not in s2
    s2 = s2.rstrip("\n") + "\n" + IDX_ADD
    tmp2 = IDX + ".r2413.tmp"
    with io.open(tmp2, "wb") as f:
        f.write(s2.encode("utf-8"))
    os.replace(tmp2, IDX)

    chk = io.open(DOC, "rb").read()
    cs = chk.decode("utf-8")
    print("PRE_SHA", pre_sha[:16])
    print("ORIG", orig_lines, orig_bytes)
    print("NEW ", len(cs.split("\n")), len(chk))
    print("DELTA", "+%d" % dl, "+%d" % db)
    print("POST lines/bytes/pipes/tabs/CR/$parity",
          len(cs.split("\n")), len(chk), cs.count("|"), cs.count("\t"),
          cs.count("\r"), cs.count("$") % 2)
    print("backup", bpath, os.path.getsize(bpath))
    print("VERDICT OK")


if __name__ == "__main__":
    main()
