# -*- coding: utf-8 -*-
"""R2414-A atomic doc update: exact binomial inversion + formal no-go that
the R2413-A moment hierarchy carries zero independent information."""
import io, os, shutil, hashlib

ROOT = r"D:\Users\15272\Desktop\AI4MATH"
DOC = os.path.join(ROOT, "随机图去环数.md")
IDX = os.path.join(ROOT, "research", "README.md")
BAK = os.path.join(ROOT, "logs", "backups")

R = r'''**R2414-A（$N_k\leftrightarrow c_j\leftrightarrow C_j$ 精确二项反演、矩层级信息量的形式化否定与 $Q$ 的反射对象；状态 `PROVED` 加 `GAP`）**：T 校准为跨模型口径转换与顶点／边双分次接口态空间：把 R2413-A 新开的 $(C_j)$ 二项矩坐标反演回 P1a 定义域的 $(N_k)$，判定该坐标是否携带 $(U)$／$(L)$ 的独立信息；对象为有限简单图、$N_k$、$K=k_{\max}$、$E_0=n-K$、$M_H(x)=\sum_jc_jx^j$、$C_j=\sum_{i\le j}c_i$、$I_H(z)=\sum_{k\le K}N_kz^k$、$Q(x)=(1-x)^KI_H(x/(1-x))=\sum_kN_kx^k(1-x)^{K-k}$、反射对象 $Q^\ast(x)=x^KQ(1/x)$；量词为一切 $E_0\ge1$ 的有限简单图与任意整数组 $(N_0,\dots,N_K)$；定义域为 P1a 定义域（§0.4(d)），无 surrogate gauge、无空腔读数入链。

(i) 精确二项反演（`PROVED`，全称、定义级）：$M_H(x)=\sum_{k\le K}N_kx^k(1-x)^{n-k}$（即 $M_H(p)=\Pr_{p}[G[A]\ \text{伪森林}]$ 的 Bernoulli 展开），$c_j=\sum_{k\le K}N_k(-1)^{j-k}\binom{n-k}{j-k}$、$C_j=\sum_{k\le K}N_k(-1)^{j-k}\binom{n-k-1}{j-k}$，逆为 R2411-A(iv) 的 $N_k=\sum_jc_j\binom{n-j}{k-j}$。故 $(N_k)_{k\le K}$ 与 $(c_j)$、$(C_j)$ 由可逆下三角整系数变换一一对应，三者是同一对象的三个坐标。

(ii) 形式化 no-go（`PROVED`-obstruction，本条核心）：对**任意**整数序列 $(N_0,\dots,N_K)$（不必图可实现），$M_H(x)=\sum_{k\le K}N_kx^k(1-x)^{n-k}$ 的每一项含 $(1-x)^{n-k}$ 且 $n-k\ge n-K=E_0$，故 $(1-x)^{E_0}\mid M_H$ 自动成立，从而 R2413-A(iii) 的 $E_0-1$ 个消失二项矩 $\sum_jC_j\binom jr\equiv0$（$0\le r\le E_0-2$）与 $\mathrm{ord}_{w=1}M_H=E_0$ 全是**恒等式**，不含任何关于 $(L)$ 或图结构的信息。推论：任何仅用 $(C_j)$ 的矩层级加归一化／密度必要约束的方法，经 (i) 的反演逐字等价于 R2409-A(x) 已判死的纯归一化密度松弛族，不能交付 $(L)$；R2413-A 队首②「用 $E_0-1$ 个恒等消失矩构造尾段显号正和」因此关闭，$(L)$ 的剩余义务精确退回「图依赖的 $N_k$ 信息」（R2409-A(x) 结论）。这把 R2413-A(iii) 从「首个非零矩识别」收窄为「恒等约束的坐标改写」，R2413-A(iv) 的策略否定不受影响但须按 (i) 的双射重述：低阶 $c_i$ 与尾段 $C_j$ 由同一 $(N_k)$ 决定，被否定的只是「以 $j_0=s_{\min}$ 单点量级为 $(L)$ 主靶」。

(iii) 反射对象与 R2413-A(ii) 的 statement fidelity 收窄（`PROVED`）：$Q^\ast(x)=x^KQ(1/x)=\sum_kN_k(x-1)^{K-k}$，$Q^\ast(1)=Q(1)=N_K$、$Q^\ast(0)=(-1)^KI_H(-1)$（$I_H(-1)=0\iff t=\mathrm{ord}_{z=-1}I_H\ge1$，与 R2412-A 的 $t=n-\deg M_H$ 一致）。令 $F_S(x)=\sum_j\big[C_{n-1-j}-(-1)^{E_0+1}C_j\big]x^j$，则 $F_S(x)=(-1)^{E_0-1}(1-x)^{E_0-1}\big[Q^\ast(x)-Q(x)\big]$，故 $\mathrm{ord}_{x=1}F_S=E_0$ 恰；R2413-A(ii) 的「反对称矩约束」是 $Q^\ast(1)=Q(1)$ 的推论，不是 $(C_j)$ 的额外约束，须收窄表述。

(iv) 跨 $(U)$／$(L)$ 接口精确恒等式（`PROVED`）：$(Q^\ast-Q)'(1)=2N_{K-1}-KN_K=KN_K\big(2/\bar g_{K-1}-1\big)$，把反射导数与 §2.2 顶层计数比 $N_{K-1}/N_K=k_{\max}/\bar g_{k_{\max}-1}$（即 R2145-A(v)／R2193-A(ix) 的 $(U)$ 斜率半边绑定量，实测余量 $4.9$–$12.9$ 倍）精确绑定；这是同一 $Q$ 对象上 $(U)$ 侧与 $(L)$ 侧量的第一个无税恒等式，但不含 Bethe 参照 $Z_B$，不给 $\sigma_B(\beta)$ 的 $o(n)$ 相消（`GAP`）。

(v) 平凡性与口径自检（`PROVED`）：(i)(iii)(iv) 是二项反演、反射与导数的代数重排（平凡），增量只在 (ii) 的信息量否定与 (iii) 的 fidelity 收窄，两者都**删除**表观路线；(ii) 不否定 R2412-A 的因式分解与零-free 域 no-go（后者用零点模信息），也不否定 R2413-A(v) 的无条件奇偶定理；(i) 的反演使「低阶 $c_i$ 不进入尾段 $C_j$」为假，R2413-A(vi) 已预留该限定；未把门全绿读作 $(U)$／$(L)$ 进展。

门：`research/r2414/inversion_nogo.py`、`decycling_results/finiten/r2414_inversion_nogo_full.json`（源 `r2412_zero_temp_mobius_full.json`）、`logs/r2414_inversion_nogo_full.log`、`logs/r2414_stdout.log`；1130 图、$E_0\ge1$ 且非退化 340 例；双独立引擎（$M_H$ 多项式直接展开对显式二项反演公式）、Fraction／整系数、sympy 对符号 $(N_0,\dots,N_K)$ 给 $(1-x)^{E_0}\mid M_H$ 余式 $0$、$Q^\ast=x^KQ(1/x)=\sum_kN_k(x-1)^{K-k}$ 残差 $0$、$Q^\ast(1)=Q(1)$ 残差 $0$、任意整数组（seed $1,7,13$，非图实现）上整除与消失矩全过、$F_S$ 闭式与 $E_0$ 阶零点 340/340、导数恒等式 340/340、11 项精确判据 340/340；判别性 control 接受 5 个正确恒等式并拒绝 10 个故意错解（$c=N$ 直接等同、反演漏交错符号、整除依赖图性 $N_k$、$Q^\ast(1)\ne Q(1)$、$F_S$ 阶为 $E_0-1$、导数等于 $KN_K$、$Q^\ast(0)=N_0$、直接展开失配、$F_S$ 闭式失败、逆变换失败）；全程无浮点入证明链。

适用与残余：恒等式与 no-go 无条件、无 $o(1)$、无空腔；(ii) 的 no-go 只排除「矩层级加纯约束」族，不排除图依赖信息或零点模几何平均型载体（R2412-A(v)）；(iv) 的 $\bar g_{K-1}$ 是有限图逐图量，与 $\beta^\ast$、$\theta_{RS}$ 的比较仅作标度、不入证明链；未触及 Bethe 层 $o(n)$ 相消，未证 $(U)$／$(L)$／P1a。改进：甲，用 (i) 的反演把 R2412-A(iii) 的 $\tilde Q/Q$ 写成 $(N_k,M_k)$ 的显式有限和，接真实 BP 不动点 $Z_B$；乙，把 (iv) 的反射导数恒等式接到 §2.4 的 $A(\kappa)$ 平方积分，检验 $(U)$ 斜率半边的率级余量是否可由 $Q^\ast-Q$ 的显号结构给出；丙，在 $n\le66$ 精确谱定标 $Q^\ast(1)-Q(1)$ 的导数与 $N_{K-1}/N_K$；丁，沿 §10.4 继续找图依赖 $N_k$ 的内点显号恒等式（R2409-A(x) 唯一存活方向）。$(\Delta\text{行},\Delta B)$：__DL__, __DB__。
'''

SEC00 = r'''### 0.0 当前前线

最新 R = R2414-A。P1a 未达成；$(U)$、$(L)$ 均未证；$\mathcal K$ 仍 `CONDITIONAL`。

R2412-A 证 $M_H(w)=(1-w)^{E_0}Q(w)$、$N_K=(-1)^{E_0+1}\sum_jC_j\binom j{E_0-1}$、$\tilde Z_G/I_H=\tilde Q/Q$、$\frac1n\log N_K=-\frac1n\sum_{\ell\le K}\log\vert z_\ell\vert$ 与零-free 域 no-go；R2413-A 证矩层级 $\sum_jC_j\binom jr\equiv0$（$r\le E_0-2$）、首个非零矩在阶 $E_0-1$、尾段支撑 $j\ge E_0-1$ 与 $E_0$ 偶时 $\exists C_j<0$ 无条件成立。

R2414-A 证精确二项反演 $N_k\leftrightarrow c_j\leftrightarrow C_j$，并给形式化 no-go：对**任意**整数 $(N_0,\dots,N_K)$ 都有 $(1-x)^{E_0}\mid M_H$，故 R2413-A 的消失矩与首个非零矩全是恒等式、零信息，R2413-A 队首②关闭，$(L)$ 义务退回图依赖 $N_k$ 信息（R2409-A(x)）；又证 $Q^\ast=x^KQ(1/x)$ 使 R2413-A(ii) 的反对称约束降为 $Q^\ast(1)=Q(1)$ 的推论，并给 $(Q^\ast-Q)'(1)=2N_{K-1}-KN_K$。状态 `PROVED` 加 `GAP`。

下一步：① 用反演把 $\tilde Q/Q$ 写成 $(N_k,M_k)$ 显式有限和并接 $Z_B$ 给 $\sigma_B(\beta)$ 判据；② 把反射导数恒等式接 §2.4 的 $A(\kappa)$ 平方积分，检验 $(U)$ 斜率半边余量的显号结构；③ 在 $n\le66$ 精确谱定标 $N_{K-1}/N_K$ 与尾段矩；④ 给 $s_{\min}=o(n)$ whp 去条件化；⑤ 沿 §10.4 找图依赖 $N_k$ 的内点显号恒等式。'''

GAP = r'''GAP-11 九更新（R2414-A）：R2413-A 把义务定到 $E_0-1$ 阶尾段二项矩；R2414-A(ii) 用精确反演 $c_j=\sum_{k\le K}N_k(-1)^{j-k}\binom{n-k}{j-k}$ 与「任意整数组 $(N_0,\dots,N_K)$ 自动给 $(1-x)^{E_0}\mid M_H$」证明该矩层级是恒等式、零信息，故「用 $E_0-1$ 个消失矩构造显号正和」整族关闭，$(L)$ 的剩余义务精确退回 R2409-A(x) 的「图依赖 $N_k$ 信息」加 R2412-A(v) 的「零点模几何平均 $\to1$ 的带号相消显号载体」。R2414-A(iv) 的 $(Q^\ast-Q)'(1)=2N_{K-1}-KN_K$ 给出 $(U)$／$(L)$ 同对象恒等式但不含 $Z_B$。状态 `GAP`。'''

QUEUE = r'''当前队首（R2414-A 后）：① 用 R2414-A(i) 的反演把 R2412-A(iii) 的 $\tilde Q/Q$ 写成 $(N_k,M_k)$ 的显式有限显号和，接真实 BP 不动点 $Z_B$ 给 $\sigma_B(\beta)$ 的 $o(n)$ 相消判据（跨模型）；② 把 $(Q^\ast-Q)'(1)=2N_{K-1}-KN_K$ 接 §2.4 的 $A(\kappa)$ 平方积分与 $Q=Hess\log Z\succeq0$，检验 $(U)$ 斜率半边的 $4.9$–$12.9$ 倍余量是否可由 $Q^\ast-Q$ 的显号结构给出；③ 在 $n\le66$ 精确谱定标 $N_{K-1}/N_K$、$Q^\ast(0)=(-1)^KI_H(-1)$ 与零点模几何平均，剔除 $K=n$ 与 $K<s_{\min}$ 退化类；④ 给 $s_{\min}=o(n)$ whp 与 $W$ 的 ER 统计，去掉 R2413-A(iv) 率级否定的条件；⑤ 沿 §10.4 找图依赖 $N_k$ 的内点显号恒等式（R2409-A(x) 唯一存活方向）。禁止再用 $(C_j)$ 矩层级加纯约束族、Shearer／Scott–Sokal 零-free 域、Cauchy／Eneström–Kakeya 根界、以 $j_0=s_{\min}$ 低阶负 excursion 为 $(L)$ 主靶、纯归一化密度约束、固定深度截断、众数位置加天花板、中间层加 KK 传播、二阶 Janson／Suen、见证超图坐标内显号正和六族。'''

ERRATA = r'''口径收窄（R2414-A）：R2413-A(iii) 的「$E_0-1$ 个恒等消失矩与首个非零矩」不是 $(L)$ 的新约束——由 $M_H(x)=\sum_{k\le K}N_kx^k(1-x)^{n-k}$ 对任意整数组 $(N_0,\dots,N_K)$ 自动有 $(1-x)^{E_0}\mid M_H$，故该矩层级是恒等式、零信息；R2413-A 队首②关闭。R2413-A(ii) 的「$(C_j)$ 全称线性约束」降为 $Q^\ast(1)=Q(1)$ 的推论（$F_S=(-1)^{E_0-1}(1-x)^{E_0-1}[Q^\ast-Q]$、$\mathrm{ord}_{x=1}F_S=E_0$ 恰）。R2413-A(iv) 的策略否定、(v) 的无条件奇偶定理、R2412-A 全部结论不受影响；R2413-A(vi) 关于「低阶 $c_i$ 进入尾段 $C_j$」的保留由 R2414-A(i) 的可逆反演确认。'''

REVIEW = r'''R2414 弧：自审（顶刊审稿人标准，不使用子代理）。档次：中科院二区固定图精确证书加一条形式化 info-no-go，价值在删去 R2413 刚开的两条表观路线并把 $(L)$ 义务退回图依赖信息，不推进 $(U)$／$(L)$／P1a。硬伤：H1 (i)(iii)(iv) 全是二项反演、反射与导数的代数重排（平凡），增量只在 (ii) 的信息量否定与 (iii) 的 fidelity 收窄，且两者是负结果；H2 (ii) 的「任意整数组」并非图可实现序列，no-go 的适用范围是「仅用矩层级加纯约束的方法族」，不排除图依赖序列上矩层级与其他信息联用，不得读作「$(C_j)$ 坐标整体无用」；H3 (iii) 把 R2413-A(ii) 降为推论，须在同轮修 §11.2 与 §10.5，已执行；H4 (iv) 的 $\bar g_{K-1}$ 是逐图量，与 $\beta^\ast$、$\theta_{RS}$ 的任何比较均属 `HEURISTIC` 标度，不入证明链；H5 门为 $n\le8$ 的 340 例非退化图，任意整数组只有 3 组（seed $1,7,13$），全称性来自 sympy 符号整除与组合论证而非门；H6 判别性 control 的正确解与恒等式同源，双独立引擎（多项式直接展开对显式反演公式）、符号余式 $0$ 与 10 个故意错解提供非同源判别；H7 未触及 Kahn／$(L)$ 不可约核与 Bethe 层 $o(n)$ 相消；H8 本弧连续三轮（R2412→R2413→R2414）均在同一 $(N_k,c_j,C_j,Q)$ 坐标内，未产生跨模型新对象，T 靶心要求下一弧必须回到 arboreal gas／1-定向 site–bond／Bethe 口径转换或顶点／边双分次接口态空间。升档路径：甲，用反演把 $\tilde Q/Q$ 接 $Z_B$（最高价值，直接对 §0.0 分支 U-跨模型开放项）；乙，反射导数接 $A(\kappa)$ 平方积分；丙，$n\le66$ 精确谱定标；丁，转向 §10.4 内点显号恒等式的图依赖构造。改进以通过审查为准：H1–H8 已如实标注，未把 340/340 门全绿或 10 错解全拒读作 $(L)$ 进展；本条实质推进是形式化 no-go 与 statement fidelity 收窄，不是 P1a 的证明。'''

IDX_ADD = r'''
### R2414-A 脚本（2026-11-13；精确二项反演、矩层级信息量否定与 $Q^\ast$ 反射对象）

- `r2414/inversion_nogo.py` — 主门：$M_H(x)=\sum_{k\le K}N_kx^k(1-x)^{n-k}$、$c_j$／$C_j$ 显式反演与逆变换、任意整数组上 $(1-x)^{E_0}\mid M_H$ 自动整除与消失矩、$Q^\ast(x)=\sum_kN_k(x-1)^{K-k}$、$F_S=(-1)^{E_0-1}(1-x)^{E_0-1}[Q^\ast-Q]$ 与 $E_0$ 阶零点、$(Q^\ast-Q)'(1)=2N_{K-1}-KN_K$；1130 图／非退化 340 例双引擎、Fraction／整系数、sympy 符号余数 0、11 项判据 340/340、判别性 control 接受 5 正确解拒绝 10 故意错解。JSON `finiten/r2414_inversion_nogo_full.json`，日志 `logs/r2414_inversion_nogo_full.log` 与 `logs/r2414_stdout.log`。
- 口径禁令（R2414-A，§11.6）：恒等式属代数重排，增量只在 info-no-go 与 fidelity 收窄；任意整数组非图可实现，no-go 仅排除「矩层级加纯约束」方法族；$\bar g_{K-1}$ 与空腔读数比较属标度；门为 $n\le8$ 且任意组仅 3 组，全称性来自符号论证；未触及 Bethe 层 $o(n)$ 相消，未证 $(U)$／$(L)$／P1a。'''


def main():
    raw = io.open(DOC, "rb").read()
    s0 = raw.decode("utf-8")
    pre_sha = hashlib.sha256(raw).hexdigest()
    orig_lines, orig_bytes = len(s0.split("\n")), len(raw)
    assert "\r" not in s0 and "\t" not in s0 and "|" not in s0
    assert s0.count("**R2413-A") == 1 and "**R2414-A" not in s0

    os.makedirs(BAK, exist_ok=True)
    bpath = os.path.join(BAK, "随机图去环数_2026-11-13_pre-r2414.md")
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

    a = "当前队首（R2413-A 后）："
    assert s.count(a) == 1
    s = s.replace(a, QUEUE + "\n\n历史队首（R2413-A 后）：", 1)

    a = "### 11.2 撤回与勘误（引用旧值前必查）\n\n"
    assert s.count(a) == 1
    s = s.replace(a, a + ERRATA + "\n\n", 1)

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
    assert s.count("**R2414-A") == 1
    assert s.count("当前队首（R2414-A 后）") == 1
    assert s.startswith("# 随机图去环数")

    tmp = DOC + ".r2414.tmp"
    with io.open(tmp, "wb") as f:
        f.write(s.encode("utf-8"))
    os.replace(tmp, DOC)

    s2 = io.open(IDX, "rb").read().decode("utf-8")
    assert "### R2414-A 脚本" not in s2
    s2 = s2.rstrip("\n") + "\n" + IDX_ADD
    tmp2 = IDX + ".r2414.tmp"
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
