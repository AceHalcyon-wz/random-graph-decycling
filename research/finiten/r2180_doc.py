# -*- coding: utf-8 -*-
"""Atomic single-writer update for R2180-A (one R block, 0.0, 10.5, 11.6, 12.10)."""
import io
import os
import re
import shutil

P = 'd:/Users/15272/Desktop/AI4MATH/随机图去环数.md'
BK = 'd:/Users/15272/Desktop/AI4MATH/logs/backups/decycling_2026-11-04_pre_R2180.md'

RBLOCK = r'''
**R2180-A（可加概率的精确母函数、逐点双侧夹逼与 $(L)$ 的严格必要条件；PROVED）**

(i) 精确公式（PROVED）：设 $A\in\mathcal A_k$ 的树分量尺寸 $s_i$、单环分量尺寸 $u_j$（$\sum s_i+\sum u_j=k$），外部点 $v$ 在各分量的邻点数于 Poisson 极限下独立为 $X_i\sim\mathrm{Pois}(\lambda_i)$、$\lambda_i=cs_i/n$ 与 $Y_j\sim\mathrm{Pois}(\mu_j)$、$\mu_j=cu_j/n$，且 $\sum\lambda_i+\sum\mu_j=\mu=c\kappa$。由 R2147-A(i)/R2177-A(ii) 的可加判据 $d-t_S\le1$（$d=\sum X_i+\sum Y_j$、$t_S=\#\{i:X_i\ge1\}$），$Z=d-t_S$ 的精确母函数为 $G(z)=\prod_i e^{-\lambda_i}\big(1+\frac{e^{\lambda_i z}-1}{z}\big)\prod_j e^{\mu_j(z-1)}$；取 $z^0,z^1$ 系数得闭式 $\pi_{\rm add}(A)=e^{-\mu}\prod_i(1+\lambda_i)\,(1+\mu q+S)$，$q=1-f$、$f=\frac{\sum s_i}{k}$、$\mu q=\sum_j\mu_j$、$S=\sum_i\frac{\lambda_i^2}{2(1+\lambda_i)}$。独立数值卷积 $400$ 组随机剖面与闭式差 $\le5.6\times10^{-16}$，四个定向例（全单环、全小树、半巨树、半 $20$ 小树）逐位相等。

(ii) 逐点双侧夹逼（PROVED，两行）：$\log(1+x)\le x-\frac{x^2}{2(1+x)}$（两侧之差在 $0$ 处为 $0$、导数 $\frac{x^2}{2(1+x)^2}\ge0$）给 $\prod(1+\lambda_i)\le e^{\mu f-S}$，配 $e^S\ge1+S$ 得 $\pi_{\rm add}(A)\le e^{-\mu q}(1+\mu q)=\pi_{\rm ref}(f(A);\mu)$；$d-t_S\le d$ 与 $d\sim\mathrm{Pois}(\mu)$ 给 $\pi_{\rm add}(A)\ge e^{-\mu}(1+\mu)=\pi^{\rm cap}(\mu)$。等号分别当且仅当 $S=0$（全树分量 $o(n)$）与无树分量。故 R2176-A/R2179-A 的参考 profile 不是模型假设而是**逐图一致上界**：$\Lambda_{\rm ref}(f(A);\mu)\le-\log\pi_{\rm add}(A)\le\Lambda^{\rm cap}(\mu)$；$400$ 组随机剖面双侧零违例，见证 $\mu=2.6,f=0.5$、一个巨树分量给 $\pi_{\rm add}=0.4557<\pi_{\rm ref}=0.6268$，差额由 $S$ 承载。

(iii) $(L)$ 的严格必要条件（PROVED）：$\pi_k=\mathbb E_{A\sim\mu_k}[\pi_{\rm add}(A)]$，故 (ii) 给逐层严格不等式 $\Lambda^{\rm cap}(c\kappa_k)\ge\Lambda_k\ge-\log\mathbb E_A[\pi_{\rm ref}(f(A);c\kappa_k)]$。代入望远镜恒等式 $\sum_{k<k_{\max}}\Lambda_k=\log\binom{n}{k_{\max}}-\log N_{k_{\max}}$ 与 $(L)$ 得两条不依赖参考族建模的必要条件：$\int_0^{\kappa_q}\Lambda^{\rm cap}(c\kappa)d\kappa\ge H(\kappa_q)$（即 $\Delta(c)\ge0$，$c=3/4/6/8/10$ 全部成立，$c=6$ 扣除次临界段后余量最小，见 R2179-A(ii)）与 $\sum_k-\log\mathbb E_A[\pi_{\rm ref}(f(A);c\kappa_k)]\le H(\kappa_q)n-o(n)$。R2179-A(ii) 的积分方程因此由条件等式降为严格必要条件，$\Delta(c)$ 由"所需亏量"改为"所需亏量的严格上界"；未知量由 $f$ 扩为完整树分量尺寸剖面 $(\lambda_i)$，等价 $\prod(1+\lambda_i)$ 与 $S$（F16-H 的 $\eta$ 的精确高阶版）。$\mu q\le1$ 侧 $f\mapsto\pi_{\rm ref}$ 凹，Jensen 把下界升为 $\Lambda_{\rm ref}(\bar f_k;c\kappa_k)$；$\mu q>1$ 侧须保留剖面平均，不得用 $\bar f$ 代替。

(iv) 状态与边界：Poisson 极限的有限 $n$ 误差 $O(k/n)$ 未显式化；$\{X_i,Y_j\}$ 的独立性来自边集不交，不是假设；本条不证 $(L)$，只把其必要条件由参考族内部提升到逐图逐层。与旧结论关系：去掉 R2176-A(iv)/R2179-A(ii) 的一半 `CONDITIONAL` 前提，把 R2175-A(v)/R2177-A(iii) 的"树通道"定量化为 $S$，并给 F16-H 的 $\eta$ 与 R1746-A 的巨块结构一个可证角色（(ii) 的等号条件）。

门：`research/finiten/r2180_addability.py`；JSON `decycling_results/finiten/r2180_addability.json`；日志 `logs/r2180_addability.log`。KILL-GATE：本条是 R2147-A(i)/R2177-A(ii) 已证判据的精确概率化，未用 D-365 禁止的乘积估计、层数一阶矩或层和并集界；R2173-A(iii) 的一阶矩路线仅作必要条件参照。`$(L)$`、`$(U)$`、Kahn 状态不变。（Δ行 @@DL@@，ΔB @@DB@@）
'''

STATUS_OLD_START = '最新 R = R2179-A。'
STATUS_NEW = r'''最新 R = R2180-A。主靶：$(L)$ 的严格必要条件 $\Lambda^{\rm cap}(c\kappa_k)\ge\Lambda_k\ge-\log\mathbb E_A[\pi_{\rm ref}(f(A);c\kappa_k)]$ 与由此得到的树分量尺寸剖面律（R2180-A(iii)）；$(BL)$ 仍 `BLOCKED-BY-OPEN-CONJECTURE(Kahn)` 但只属该路线。
净结论：$\pi_{\rm ref}=e^{-\mu q}(1+\mu q)$ 由参考模型升为逐图可加概率的一致上界（精确母函数 $\pi_{\rm add}=e^{-\mu}\prod(1+\lambda_i)(1+\mu q+S)$、$S=\sum_i\frac{\lambda_i^2}{2(1+\lambda_i)}$），R2179-A 的积分方程降为严格必要条件、$\Delta(c)$ 改为亏量严格上界；饱和过冲 $0.654n\to0.4543n$、逐层常量靶 $f^\ast=0.0875$（$c=3$）保留为参考族读数；2-支配一阶矩 bulk 瓶颈（$\sup=0.4250n$）与含 $K_4$ minor 的无限族多元 MTP 显式证书不变；R2175-A(i) 定义勘误 D-366。'''

REVIEW = r'''R2180 弧审稿（增量）：本弧把 R2179 的主靶从"参考族内的条件积分方程"提升为逐图逐层的严格双侧不等式，属于证明链而非数值证据的升级；精确母函数与 $\log(1+x)$ 型两行证明可由有理算术独立复核。硬伤：(a) 泊松化只在 $n\to\infty$ 成立，有限 $n$ 误差 $O(k/n)$ 未外包，故"严格"限于极限陈述；(b) 下界 $-\log\mathbb E_A[\pi_{\rm ref}]$ 不是 $\Lambda_{\rm ref}(\bar f)$ 的闭式，$\mu q>1$ 侧 Jensen 方向反转，靶心仍是剖面律而非单标量；(c) 必要条件 $\Delta(c)\ge0$ 在 $c=6$ 扣除次临界段后仅余 $10^{-4}$ 量级，需 $\theta_{RS}$ 区间算术才能宣称稳健；(d) 本条未给 $(U)$ 侧任何新输入，P1a 未闭合。升档路径：把 $S$ 与 $\tau(A)$ 的联合大偏差率写成可解鞍点（沿用 R1756 的双参数 EGF），则 (iii) 的下界可闭式化；或把 $\prod(1+\lambda_i)$ 用矩阵—森林行列式的分量尺寸倾斜重写。净判断：$(L)$ 侧首次得到不依赖参考族建模的必要条件，但距离 $(L)$ 本身仍差一条剖面大偏差律。

'''


def replace_once(s, old, new, tag):
    assert s.count(old) == 1, '%s count=%d' % (tag, s.count(old))
    return s.replace(old, new, 1)


def main():
    os.makedirs(os.path.dirname(BK), exist_ok=True)
    shutil.copy2(P, BK)
    s = io.open(P, encoding='utf-8', newline='').read()
    n0, b0 = s.count('\n'), len(s.encode('utf-8'))
    pipes0 = s.count('|')

    # 1: one R block at end of 6.5
    anchor = '\n\n## 7 严格上界机器'
    assert s.count(anchor) == 1
    s = s.replace(anchor, '\n' + RBLOCK.strip('\n') + '\n' + anchor, 1)

    # 2: 0.0 status: replace the two first content lines
    old_line = s[s.find('最新 R = R2179-A。'):s.find('\n已证族（可直接引用）')]
    assert old_line.count('\n') == 1, '0.0 head shape'
    s = s.replace(old_line, STATUS_NEW, 1)

    # 3: 10.5 queue head (only the two items that changed)
    s = replace_once(s, '队首（2026-11-04 第十七次改写）',
                     '队首（2026-11-04 第十八次改写）', 'queue-tag')
    s = replace_once(s,
                     '队列：① 由 R2179-A(ii) 的显式积分方程与双侧夹逼定 $f(\\kappa)$ 形状，$c=6$ 先做 $\\theta_{RS}$ 区间算术；',
                     '队列：① 把 R2180-A(iii) 的剖面律写成 $\\tau(A)$ 加树分量尺寸分布的联合大偏差鞍点，$c=6$ 先做 $\\theta_{RS}$ 区间算术；',
                     'queue-1')

    # adversarial review increment
    a12 = '## 12 当前状态、依赖地图与下一步'
    assert s.count(a12) == 1
    s = s.replace(a12, REVIEW + a12, 1)

    # delta = R block's own size, then statistics counter
    rb = RBLOCK.strip('\n')
    dl = '+%d' % (rb.count('\n') + 1)
    db = '+%d' % len((rb + '\n').encode('utf-8'))
    assert s.count('@@DL@@') == 1 and s.count('@@DB@@') == 1
    s = s.replace('@@DL@@', dl, 1).replace('@@DB@@', db, 1)
    s = re.sub(r'本文统计：约 \d+ 行', '本文统计：约 %d 行' % s.count('\n'), s)

    assert s.count('|') == pipes0, 'pipe introduced'
    assert s.count('$') % 2 == 0, 'dollars'
    assert '\r' not in s and '\t' not in s
    assert s.count('**R2180-A（') == 1
    assert s.count('最新 R = R2180-A') == 1
    io.open(P, 'w', encoding='utf-8', newline='').write(s)
    chk = io.open(P, encoding='utf-8', newline='').read()
    assert chk == s
    print('OK lines %d->%d (%+d) | bytes %d->%d (%+d) | pipes=%d dollars_even=%s'
          % (n0, chk.count('\n'), chk.count('\n') - n0,
             b0, len(chk.encode('utf-8')), len(chk.encode('utf-8')) - b0,
             chk.count('|'), chk.count('$') % 2 == 0))
    print('R block delta:', dl, db)
    print('backup ->', BK)


if __name__ == '__main__':
    main()
