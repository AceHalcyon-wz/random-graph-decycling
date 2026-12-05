# -*- coding: utf-8 -*-
"""Atomic doc update for R2411-A (single writer, backup + anchor assertions)."""
import io, os, shutil, hashlib, datetime

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
DOC = os.path.join(ROOT, "随机图去环数.md")
raw = io.open(DOC, "rb").read()
txt = raw.decode("utf-8")
before_lines = txt.count("\n") + (0 if txt.endswith("\n") else 1)
before_bytes = len(raw)
before_sha = hashlib.sha256(raw).hexdigest()

# backup
bdir = os.path.join(ROOT, "logs", "backups")
os.makedirs(bdir, exist_ok=True)
stamp = datetime.datetime.now().strftime("%Y%m%d_%H%M%S")
bak = os.path.join(bdir, f"decycling_pre_R2411_{stamp}.md")
shutil.copy2(DOC, bak)
assert os.path.exists(bak)
assert hashlib.sha256(io.open(bak, "rb").read()).hexdigest() == before_sha

def rep(old, new, s):
    assert s.count(old) == 1, f"anchor not unique ({s.count(old)}): {old[:60]!r}"
    return s.replace(old, new)

# ---- 1. R2411-A block before §2.5 ----
r_block = r'''**R2411-A（Möbius–Abel 部分和的率定位引理、pf–见证 Möbius 生成函数对偶与 $(L)$ 的 Lee–Yang 重述；有限图定理 `PROVED`、率推论 `CONDITIONAL`、零点重述 `COMPUTATIONALLY_VERIFIED`）**：T 校准为率级对象与跨坐标对偶（非有限 $n$ 门加密）。对象为有限简单图、$K=k_{\max}$、见证超图 $H=(V,\mathcal W)$、$\pi_j=\binom{n-j}{K-j}/\binom nK$、$w_j=\pi_j-\pi_{j+1}$、$\mu_K=N_K/\binom nK$、$\kappa=K/n$。
(i) 率定位引理（`PROVED`-有限图，精确 Fraction）：$j_0=\min\{j\le K:C_j<0\}$，则 $\max_{j\ge j_0}\vert C_j\vert\cdot\pi_{j_0}\ge(1-\kappa)-\mu_K$；更紧形 $N:=\sum_{j\ge1,C_j<0}\vert C_j\vert w_j\ge(1-\kappa)-\mu_K$，且 $N-P=\mu_K-(1-\kappa)$ 精确（$P$ 为正部）。证：$N\ge(1-\kappa)-\mu_K$ 且 $N\le\max\vert C_j\vert\cdot\sum_{j\ge j_0}w_j=\max\vert C_j\vert\cdot\pi_{j_0}$（望远镜）。
(ii) 率推论（`CONDITIONAL` 于 $(L)$ 与 $K/n\to\kappa$）：$(L)\Rightarrow\max_{j\ge j_0}\vert C_j\vert\ge e^{n\varphi(j_0/n)-O(\log n)}$，$\varphi(x)=\int_0^x\log\frac{1-t}{\kappa-t}dt$、$\varphi(\kappa)=H(\kappa)$（sympy 残差 0）；小 $x$ 斜率 $\log(1/\kappa)$，与 $(U)$ 侧相消指数 $\log c$（R2351-A／R2392-A(iii)）是不同坐标率函数，不可直接等同。
(iii) 结构事实（`PROVED`）：$C_j=1$（$j<s_{\min}$）；$C_{s_{\min}}=1-W_{s_{\min}}$；$j_0=s_{\min}\iff W_{s_{\min}}\ge2$；$\vert C_j\vert\le2^{W_{\le j}}$。局部不交情形下 $C_j=\sum_k(-1)^kD_k(j)$（$D_k$ 为 $k$ 个不交见证并集尺寸 $j$ 的计数），是显式有限交错和（与 R2410 二难一致：非显号正和）。
(iv) 生成函数对偶（`PROVED`-恒等式，定义级重排）：$I_H(z)=(1+z)^nM_H(z/(1+z))$，$I_H=\sum_kN_kz^k$ 为 pf 配分函数、$M_H=\sum_jc_jz^j$ 为见证 Möbius 多项式；等价 $N_k=\sum_jc_j\binom{n-j}{k-j}$ 对全 $k$。
(v) $(L)$ 的 Lee–Yang 重述（零点 `COMPUTATIONALLY_VERIFIED`、率 `CONDITIONAL`）：$I_H$ 零点 $=\{-1\}^{n-d}\cup\{\omega/(1-\omega):M_H(\omega)=0\}$（$d=\deg M_H$）；Möbius 映射 $w\mapsto w/(1-w)$ 把 $\mathrm{Re}(w)=1/2$ 映到 $\vert z\vert=1$；配 R2191-A 几何平均判据，$(L)$ 等价于 $M_H$ 零点在几何平均意义下集中于临界线 $\mathrm{Re}(w)=1/2$。这是 R2410 二难的换坐标出口（硬-core／聚合物零点分布坐标）。
门：`research/r2411/mobius_rate_localization.py` 与 `decycling_results/finiten/r2411_mobius_rate_localization.json`；47 实例（ER $n=8..14$、$c=3,4$ 各 3 seed 加 8 具名图），双引擎（$2^{\vert\mathcal W\vert}$ 枚举加 union-DP）47/47 一致、独立锚 `pf_spectrum_dsu`；Möbius／Abel／对偶恒等式 47/47；引理与紧形 42/42（33 例 $(1-\kappa)-\mu_K>0$ 非平凡）；零点重述 7/7（numpy roots，max err $<10^{-6}$）；sympy $\varphi(\kappa)=H(\kappa)$ 残差 0；判别性 control 接受正确、拒绝 6 错解（wrong sign／Abel 用 $c_j$／对偶错二项／telescope 移位／$j_0$ 无条件／上界 strict）。
适用与残余：有限图定理无条件；率推论条件于 $(L)$ 与接触；$W$、$s_{\min}$ 的 ER whp 统计未证（$W$ 期望 $e^{\Theta(n)}$ 量级估计仅 `HEURISTIC`）；$n\le66$ 的 $C_j$ 剖面定标（队首②）未做；Lee–Yang 重述是路线设计非 $(L)$ 证明。与旧结论：细化 R2410-A(v) 的定性必要条件为定量率定位，不推翻任何旧结论。$(\Delta\text{行},\Delta B)$：@@DELTA@@。

'''
txt = rep("### 2.5 三枚障碍与同源核", r_block + "### 2.5 三枚障碍与同源核", txt)

# ---- 2. §0.0 replacement ----
old_00 = r'''最新 R = R2410-A。P1a 未达成；$(U)$、$(L)$ 均未证；$\mathcal K$ 仍 `CONDITIONAL`。

R2410-A 给 Möbius–Abel 精确恒等式 $\mu_K=\sum_jC_j(\pi_j-\pi_{j+1})$，并证定理：所有 $C_j\ge0$（即存在显号正和载体）$\Rightarrow\mu_K\ge1-\kappa\Rightarrow(L)$ 为假；故 $(L)\Rightarrow\exists j:C_j<0$，高阶项精确相消是必要条件。在见证超图坐标下「内点显号证书」与 $(L)$ 互斥，必须换跨模型／双分次坐标（T 靶心的严格理由）。状态 `PROVED` 加 `COMPUTATIONALLY_VERIFIED` 加 `GAP`。

GAP-11 由「构造 $\mathcal L_n\ge H(\kappa_q)-o(1)$ 的下界」再精确化为「该下界必须体现 Möbius 部分和的负相消」，且 R2409-A(x) 的纯约束族、R2410-A 的二阶 Janson／Suen 族、R2409-A(vi) 的有限深度截断族、R2409-A(viii) 的 KK 传播族全部被排除。R2409-A(xii) 读数因 $\mathcal W$ 定义口径修正已撤回重算（§11.2）。

下一步：① 把 $(L)\Rightarrow\exists C_j<0$ 率级化，给负 $C_j$ 的指数下界并对接 R2351-A 相消指数 $\ge\log c$ 与 R2392-A(iii) $\gamma_{\rm alg}=\log c+o(1)$；② 在 $n\le66$ 精确谱定标首个负 $C_j$ 的位置与幅度、剔除 $K=n$ 退化类；③ 把二难迁到 1-定向 site–bond 顶点模型，寻找不排除显号载体的坐标；④ 用 Shearer／Scott–Sokal 独立集多项式给 $C_j$ 的全称符号判据；⑤ 继续 §10.4 内点显号恒等式的全局构造。'''
new_00 = r'''最新 R = R2411-A。P1a 未达成；$(U)$、$(L)$ 均未证；$\mathcal K$ 仍 `CONDITIONAL`。

R2411-A 证率定位引理（有限图、精确）：$j_0=\min\{j\le K:C_j<0\}$ 给 $\max_{j\ge j_0}\vert C_j\vert\cdot\pi_{j_0}\ge(1-\kappa)-\mu_K$；率推论 $(L)\Rightarrow\max\vert C_j\vert\ge e^{n\varphi(j_0/n)-O(\log n)}$，$\varphi(x)=\int_0^x\log\frac{1-t}{\kappa-t}dt$、$\varphi(\kappa)=H(\kappa)$。结构：$C_j=1$（$j<s_{\min}$）、$C_{s_{\min}}=1-W_{s_{\min}}$、$j_0=s_{\min}\iff W_{s_{\min}}\ge2$。

R2411-A 又证 pf–见证 Möbius 生成函数对偶 $I_H(z)=(1+z)^nM_H(z/(1+z))$（定义级重排），并给 $(L)$ 的 Lee–Yang 重述：$I_H$ 零点 $=\{-1\}^{n-d}\cup\{\omega/(1-\omega)\}$，$(L)$ 等价于 $M_H$ 零点几何平均集中于临界线 $\mathrm{Re}(w)=1/2$——R2410 二难的换坐标出口（硬-core／聚合物零点分布）。状态 `PROVED` 加 `CONDITIONAL` 加 `COMPUTATIONALLY_VERIFIED`。

GAP-11 再精确化：负相消必须在 $j_0$ 处达到 $e^{n\varphi(j_0/n)}$ 量级；见证坐标小 $x$ 率斜率 $\log(1/\kappa)$ 与 $(U)$ 的 $\log c$ 是不同率函数，不可直接等同（R2351-A／R2392-A(iii) 对接改判为坐标翻译）。

下一步：① 在 $n\le66$ 精确谱定标 $C_j$ 符号剖面与首个负值位置（剔除 $K=n$、$K<s_{\min}$ 退化类），验证 $j_0\approx s_{\min}$ 与负 excursion 量级；② 沿 Lee–Yang 重述攻 $M_H$ 零点分布（Shearer／Scott–Sokal 硬-core 零-free 域、反射正性），寻找 $\mathrm{Re}(w)=1/2$ 集中的严格载体；③ 把对偶恒等式接到 1-定向 site–bond／Bethe 口径（跨模型）；④ 给 $W$、$s_{\min}$ 的 ER whp 统计（率推论的去条件化）；⑤ 继续 §10.4 内点显号恒等式全局构造。'''
txt = rep(old_00, new_00, txt)

# ---- 3. GAP-11 六更新 after 五更新 ----
gap_anchor = r'''剩余义务由「构造 $\mathcal L_n$ 下界」精确化为「构造体现负 $C_j$ 相消的率级证书并换坐标」。状态 `GAP`。'''
gap_add = r'''剩余义务由「构造 $\mathcal L_n$ 下界」精确化为「构造体现负 $C_j$ 相消的率级证书并换坐标」。状态 `GAP`。

GAP-11 六更新（R2411-A）：率定位引理把「负相消」定量化——首个负部分和 $j_0$ 处负 excursion 必须 $\ge e^{n\varphi(j_0/n)}$（$\varphi(\kappa)=H(\kappa)$），且 $j_0=s_{\min}$（当 $W_{s_{\min}}\ge2$）；pf–见证对偶 $I_H(z)=(1+z)^nM_H(z/(1+z))$ 把 $(L)$ 重述为 $M_H$ 零点几何平均集中 $\mathrm{Re}(w)=1/2$（Lee–Yang 型）。剩余义务：$M_H$ 零点分布的严格载体与 $W,s_{\min}$ 的 ER whp 统计。状态 `GAP`。'''
txt = rep(gap_anchor, gap_add, txt)

# ---- 4. §10.5 queue head ① ----
txt = rep("当前队首（R2410-A 后）：", "当前队首（R2411-A 后）：", txt)
q_old = r'''① 把 $(L)\Rightarrow\exists j:C_j<0$ 率级化，给首个负 $C_j$ 的指数尺度与 R2351-A 相消指数 $\ge\log c$、R2392-A(iii) $\gamma_{\rm alg}=\log c+o(1)$ 的跨模型对接；'''
q_new = r'''① （R2411-A 已证率定位引理与 $\varphi(\kappa)=H(\kappa)$，$\gamma_{\rm alg}$ 对接改判坐标翻译）在 $n\le66$ 精确谱定标 $C_j$ 剖面与负 excursion 量级、沿 Lee–Yang 重述攻 $M_H$ 零点 $\mathrm{Re}(w)=1/2$ 集中；'''
txt = rep(q_old, q_new, txt)

# ---- 5. §11.6 review after R2410 弧 ----
rev_anchor = r'''改进以通过审查为准：H1／H2／H3／H4／H5／H6／H7／H8 已如实标注，未把 $36/36$ 零残差或 $23/23$ 界成立读作 $(L)$ 进展；本轮实质推进是相消必要条件与坐标级二难，不是 P1a 的证明。'''
rev_add = rev_anchor + r'''

R2411 弧：自审（顶刊审稿人标准，不使用子代理）。档次：中科院二区偏上，价值在把 R2410 的定性必要条件升级为定量率定位引理（精确率函数 $\varphi$、$\varphi(\kappa)=H(\kappa)$）并给 pf–见证 Möbius 生成函数对偶与 $(L)$ 的 Lee–Yang 零点重述，提供 R2410 二难的换坐标出口；不证明 $(U)$／$(L)$／P1a。硬伤：H1 率定位引理是望远镜加单调权重的短证明（有限图定理但技术轻量），增量在率函数识别与结构刻画而非证明难度；H2 对偶 $I_H=(1+z)^nM_H(z/(1+z))$ 是容斥的定义级重排（平凡），Lee–Yang 重述是其形式推论，须表述为路线设计而非新定理；H3 率推论条件于 $(L)$ 与接触 $K/n\to\kappa$（§2.3 仅 `COMPUTATIONALLY_VERIFIED`），$W,s_{\min}$ 的 ER whp 统计未证，$W$ 期望 $e^{\Theta(n)}$ 估计仅 `HEURISTIC`；H4 门为 $n\le14$ 有限图（47 实例），$n\le66$ 剖面定标未做，率级外推未验；H5 见证坐标小 $x$ 率斜率 $\log(1/\kappa)$ 与 $(U)$ 的 $\log c$ 不同，R2351-A／R2392-A(iii) 的「对接」实为坐标翻译而非同一率函数，不得宣称已连接；H6 判别性 control 的正确解与恒等式部分同源，但双引擎（$2^W$ 枚举与 union-DP）加独立锚 `pf_spectrum_dsu` 加 6 个故意错解提供非同源判别；H7 零点重述用 numpy roots（浮点）仅作 `COMPUTATIONALLY_VERIFIED` 支持，代数恒等式本身精确；H8 未触及 Bethe 层 $o(n)$ 相消，$(U)$ 侧无推进。升档路径：甲，$n\le66$ 精确谱定标 $C_j$ 剖面验证 $j_0\approx s_{\min}$ 与负 excursion（最高价值，直接验证率定位）；乙，$M_H$ 零点 $\mathrm{Re}(w)=1/2$ 集中的严格载体（Shearer／Scott–Sokal 硬-core 零-free 域、反射正性、Lee–Yang 定理）；丙，$W,s_{\min}$ 的 ER whp 统计去条件化；丁，对偶接到 1-定向 site–bond／Bethe 跨模型口径。改进以通过审查为准：H1–H8 已如实标注，未把 47/47 门全绿或零点 7/7 读作 $(L)$ 进展；本轮实质推进是定量率定位与 Lee–Yang 换坐标重述，不是 P1a 的证明。'''
txt = rep(rev_anchor, rev_add, txt)

# ---- delta fixed-point (inline replacement, line count stable) ----
tok = "@@DELTA@@"
assert txt.count(tok) == 1
lines0 = txt.count("\n") + (0 if txt.endswith("\n") else 1)
dl = lines0 - before_lines
db0 = len(txt.encode("utf-8")) - before_bytes
tokb = len(tok.encode("utf-8"))
db = db0
for _ in range(8):
    repl = f"+{dl}, +{db}"
    db_new = db0 - tokb + len(repl.encode("utf-8"))
    if db_new == db:
        break
    db = db_new
repl = f"+{dl}, +{db}"
txt = txt.replace(tok, repl)

# ---- write ----
out = txt.encode("utf-8")
assert b"\r" not in out and b"\t" not in out
assert out.count("|".encode()) == 0
tmp = DOC + ".tmp"
with io.open(tmp, "wb") as f:
    f.write(out)
os.replace(tmp, DOC)
after_lines = txt.count("\n") + (0 if txt.endswith("\n") else 1)
after_bytes = len(out)
after_sha = hashlib.sha256(out).hexdigest()
print("before", before_lines, before_bytes, before_sha[:16])
print("after ", after_lines, after_bytes, after_sha[:16])
print("delta", after_lines - before_lines, after_bytes - before_bytes)
print("reported_delta", dl, db)
print("pipes", out.count(b"|"), "CR", out.count(b"\r"), "tab", out.count(b"\t"))
print("backup", os.path.basename(bak))