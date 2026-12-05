# -*- coding: utf-8 -*-
"""Atomic single-writer update for R2188-A: one R block, 0.0 (3 lines),
10.5 queue head, 11.2 one line, 11.6 review increment, 12.10 stats.
"""
import io
import json
import os
import re
import shutil

ROOT = 'd:/Users/15272/Desktop/AI4MATH'
P = os.path.join(ROOT, '随机图去环数.md')
FP = os.path.join(ROOT, 'logs', 'doc_fingerprint.json')
BK = os.path.join(ROOT, 'logs', 'backups', 'decycling_2026-11-04_pre_R2188.md')

RBLOCK = r'''
**R2188-A（度序列—定向熵规范形：把 P1a 重写为不含 Bethe 与 Kahn 的单一方程；PROVED 加 COMPUTATIONALLY_VERIFIED 加 no-go）**

(i) 精确恒等式链（PROVED）：令 $Q_k=e_k(d_1,\dots,d_n)=\sum_{\vert S\vert=k}\prod_{v\in S}d_v$（度序列对称函数、精确可算）、$\tilde Q_k=\sum_{A\in\mathcal A_k}\prod_{v\in A}d_v$、$W_k=\sum_{A\in\mathcal A_k}w(A)$、$N_k=\vert\mathcal A_k\vert$. 则逐层精确
$$\tfrac1n\log N_k=\tfrac1n\log Q_k-R_1-R_2-s,\quad R_1=\tfrac1n\log\tfrac{Q_k}{\tilde Q_k},\ R_2=\tfrac1n\log\tfrac{\tilde Q_k}{W_k},\ s=\tfrac1n\log\tfrac{W_k}{N_k}.$$
$R_1$ 是 size-biased $k$-集非伪森林的率、$R_2$ 是出边目标定位率、$s$ 是分量可加的定向熵. 配 $\Phi_{\rm deg}(\kappa)=\lim\frac1n\log Q_{\kappa n}$ 得**新规范形**
$$\tfrac1n\log N_{\kappa n}=\Phi_{\rm deg}(\kappa)-R_1(\kappa)-R_2(\kappa)-s(\kappa),$$
故 $(L)\iff\Phi_{\rm deg}(\kappa_q)-R_1(\kappa_q)-R_2(\kappa_q)=s(\kappa_q)$，方程两侧都不含 Bethe 自由能、插值或 Kahn 猜想.

(ii) 显式鞍点（PROVED，修正口径）：$\Phi_{\rm deg}(\kappa)=\inf_z\big[\mathbb E_{d\sim\mathrm{Pois}(c)}\log(1+zd)-\kappa\log z\big]$（**inf**；R2187 探索脚本中的 sup 版本作废，未写入正文）. $c=3$ 在 $\kappa=0.3/0.5/0.7/0.8652$ 给 $0.9247/1.1961/1.2803/1.1680$，$c=4$ 给 $1.0151/1.3525/1.5107/1.4765$. 候选闭式 $R_1\to\kappa\psi(c\kappa)$、$\psi(\lambda)=\frac\lambda2-\log\lambda-\frac1{2\lambda}$（$\lambda\ge1$，§6.1 已知）.

(iii) 两率分解门（COMPUTATIONALLY_VERIFIED）：$54$ 个 ER 图（$n=8..13$、$c=3/4/6$）精确整数算 $Q,\tilde Q,W,N$. 在 $\kappa\in[0.45,0.55]$ 上 $R_1-\kappa\psi(c\kappa)$ 的均值对 $c=3$ 为 $+0.011$（$n=13$）、$c=4$ 为 $+0.078$、$c=6$ 为 $+0.047$，量级随 $n$ 不爆；$R_2+\kappa\log\kappa=\rho(c,\kappa)$ 对 $c=3$ 为 $-0.008$、$c=4$ 为 $+0.206$、$c=6$ 为 $+0.291$（$n=13$），且随 $c$ 单调增、不随 $n$ 消.

(iv) no-go：朴素"出边目标在 A 内概率 $\approx\kappa$"只对 $c=3$ 成立；$c\ge4$ 的 $\rho(c,\kappa)>0$ 是**伪森林集的度亏量率**（pf 集顶点度偏低、出边更易指向 A 外），故仅用度序列对称函数不足以闭合 (i)，必须给 pf 集度剖面的大偏差率 $\rho$ 与定向熵 $s$ 的显式式；两者都是 pf 集上的分量统计量，超临界 $\kappa_q$ 处仍可能撞巨树凝聚（1RSB 障碍）. 本条不声称 $(L)$ 成立，只给出新规范形与可复核的门.

(v) 状态与关系：$(L)$、$(U)$、Kahn、P1a 不变；主靶仍 $\mathrm{Var}_{\mu_k}(\pi_{\rm add})$（R2186-A），R2187-A 的补偿律与 D-367 勘误不变，本条为第二条并行 OPEN 路线. R2182 的相消恒等式、R2183/2184 的层比结论全部保留.

门：`research/finiten/r2188_target.py`、`r2188b_split.py`；JSON `decycling_results/finiten/r2188*.json`；日志 `logs/r2188*.log`。KILL-GATE：不命中"朴素/退火二阶矩"（$Q_k$ 是逐图度序列对称函数、非图间矩）、"两块鞍点 annealed 形态"（$\Phi_{\rm deg}$ 为单鞍点 inf）、"度数赤字/单子集边数松弛证 $(L)$"（本条不产 $(L)$ 的界）；库外同 R2183-A.（Δ行 @@DL@@，ΔB @@DB@@）
'''

LINE_LATEST = r'''最新 R = R2188-A。主靶：证 whp $\mathrm{Var}_{\mu_k}(\pi_{\rm add})=O(1/n)$（R2186-A）；两条并行 OPEN 路线为 R2187-A 的 $\log N_K=\log W_K-\log\mathbb E_{\mu_K}[w]$ 与 R2188-A(i) 的 $\Phi_{\rm deg}-R_1-R_2=s(\kappa_q)$（不含 Bethe/Kahn 的单一方程）；$(BL)$ 仍 `BLOCKED-BY-OPEN-CONJECTURE(Kahn)` 但只属该路线。'''

LINE_NET = r'''净结论：R2188-A 把 P1a 重写为度序列—定向熵规范形 $\frac1n\log N_{\kappa n}=\Phi_{\rm deg}-R_1-R_2-s$，其中 $\Phi_{\rm deg}=\inf_z[\mathbb E_{\mathrm{Pois}(c)}\log(1+zd)-\kappa\log z]$ 显式、$R_1\approx\kappa\psi(c\kappa)$、$R_2=-\kappa\log\kappa+\rho(c,\kappa)$、$s$ 为分量可加定向熵；精确门显示 $\rho(3)\approx0$ 而 $\rho(4)\approx0.206$、$\rho(6)\approx0.291$，故朴素目标均匀假设只在 $c=3$ 成立. R2187-A 的补偿律、D-367（$W(z)$ 非局部因子）、R2186 的 $\pi_{\rm add}$ 浓度靶与 R2182/R2183/R2184 结论不变；P1a 未闭合。'''

LINE_NEXT = r'''下一动作：① 证 $\mathrm{Var}_{\mu_k}(\pi_{\rm add})\le C/n$ 的 concentration（Efron–Stein），直接交付 (VC) 与 $(U)$ 单点归约；② 给 pf 集度剖面 LDP 的 $\rho(c,\kappa)$ 与定向熵 $s(\kappa)$ 的闭式，以解 R2188-A(i) 的单一方程；③ 证 $W_k$ 的 Lorentzian 性与定向熵收敛展开（R2187-A 路线）；④ 用 R2182-A(iii) 的单序列夹逼给累计 slack 上界；⑤ 近侧三证书与 3-连通核；⑥ 弱接触与 M2 的 $(B)$ 侧。文档统计见 §12 末。'''

REVIEW = r'''R2188 弧审稿（增量，针对"跳出已载入路线"的第二条新结构）：本弧给出一个不依赖 Bethe 自由能、插值或 Kahn 的 P1a 等价方程，且把待求量压缩为两个 pf 集上的分量统计量 $\rho$ 与 $s$——这是靶心性质的改变，不是数值吻合。硬伤：① $\Phi_{\rm deg}$ 的 inf 鞍点用 Poisson 度截断 $J=90$，未做区间算术；$R_1\to\kappa\psi$ 与 $R_2$ 的分解只在 $n\le13$、$\kappa\in[0.45,0.55]$ 的门上检验，$\kappa_q\approx0.865$ 处未测；② $\rho(c,\kappa)>0$ 的机制（pf 集度亏量）只有定性解释，未给 LDP；③ $s(\kappa)=\frac1n\log\mathbb E_{\mu_k}[w]$ 在超临界 $\kappa_q$ 有巨分量，聚合物展开收敛性未知，与 §2.6 的 1RSB 障碍同源；④ 方程 $\Phi_{\rm deg}-R_1-R_2=s$ 是恒等式链的重排，"不含 Bethe/Kahn"不等于"可解"，$\rho$ 与 $s$ 可能同原问题一样难；⑤ 本弧未与主靶 $\mathrm{Var}(\pi_{\rm add})$ 建立联系，属并行路线；⑥ R2187 探索脚本的 sup 鞍点已作废（未入正文），引用其数值前须核对 inf 口径。升档路径：先给 pf 集度剖面的大偏差率 $\rho$（可用 §6.1 的度条件化 EGF 机器），再评估 $s$ 的聚合物展开在 $\kappa_q$ 是否收敛；若两者可算，(i) 的方程可直接判定 $(L)$ 而无需 $(U)$. 净判断：$(L)$、$(U)$、P1a 仍各自 `OPEN`。

'''

ERRATUM_112 = r'''R2187 探索脚本 `r2187_orientation_entropy.py` 的 $\Phi_{\rm deg}$ 用 sup 鞍点 → 作废，正确为 R2188-A(ii) 的 inf 鞍点 $\inf_z[\mathbb E\log(1+zd)-\kappa\log z]$；该错误未写入权威正文，仅脚本读数不可用。'''

OLD_QUEUE_TAIL = r'''⑥ 并行新路线：证 $W_k$ 的 Lorentzian 性与定向熵的收敛 cluster expansion 以打通 R2187-A(i) 的 $\log N_K=\log W_K-\log\mathbb E_{\mu_K}[w]$ 平衡。'''
NEW_QUEUE_TAIL = r'''⑥ 并行新路线：给 pf 集度剖面 LDP 的 $\rho(c,\kappa)$ 与定向熵 $s(\kappa)$ 闭式以解 R2188-A(i) 的 $\Phi_{\rm deg}-R_1-R_2=s(\kappa_q)$，并证 $W_k$ 的 Lorentzian 性以打通 R2187-A(i) 的平衡。'''


def replace_line(s, prefix, new, tag):
    lines = s.split('\n')
    hits = [i for i, l in enumerate(lines) if l.startswith(prefix)]
    assert len(hits) == 1, '%s hits=%d' % (tag, len(hits))
    lines[hits[0]] = new
    return '\n'.join(lines)


def replace_once(s, old, new, tag):
    assert s.count(old) == 1, '%s count=%d' % (tag, s.count(old))
    return s.replace(old, new, 1)


def main():
    cur = json.loads(io.open(FP, encoding='utf-8').read())
    s = io.open(P, encoding='utf-8', newline='').read()
    assert cur['lines'] == s.count('\n') and cur['bytes'] == len(s.encode('utf-8'))
    assert max(int(x) for x in re.findall(r'R(\d{4})', s)) == 2187
    os.makedirs(os.path.dirname(BK), exist_ok=True)
    shutil.copy2(P, BK)
    n0, b0, pipes0 = s.count('\n'), len(s.encode('utf-8')), s.count('|')

    anchor = '\n\n## 7 严格上界机器'
    assert s.count(anchor) == 1
    s = s.replace(anchor, '\n' + RBLOCK.strip('\n') + '\n' + anchor, 1)

    s = replace_line(s, '最新 R = R2187-A。', LINE_LATEST, '0.0 latest')
    s = replace_line(s, '净结论：', LINE_NET, '0.0 net')
    s = replace_line(s, '下一动作：', LINE_NEXT, '0.0 next')

    s = replace_once(s, '队首（2026-11-04 第二十五次改写）',
                     '队首（2026-11-04 第二十六次改写）', 'queue tag')
    s = replace_once(s, OLD_QUEUE_TAIL, NEW_QUEUE_TAIL, 'queue tail')

    a113 = '\n\n### 11.3 口径与实现踩坑'
    assert s.count(a113) == 1
    s = s.replace(a113, '\n\n' + ERRATUM_112 + a113, 1)
    a12 = '## 12 当前状态、依赖地图与下一步'
    assert s.count(a12) == 1
    s = s.replace(a12, REVIEW + a12, 1)

    rb = RBLOCK.strip('\n')
    dl = '+%d' % (rb.count('\n') + 1)
    db = '+%d' % len((rb + '\n').encode('utf-8'))
    assert s.count('@@DL@@') == 1 and s.count('@@DB@@') == 1
    s = s.replace('@@DL@@', dl, 1).replace('@@DB@@', db, 1)
    s = re.sub(r'本文统计：约 \d+ 行', '本文统计：约 %d 行' % s.count('\n'), s)

    assert s.count('|') == pipes0 and s.count('$') % 2 == 0
    assert '\r' not in s and '\t' not in s
    assert s.count('**R2188-A（') == 1 and s.count('最新 R = R2188-A') == 1
    io.open(P, 'w', encoding='utf-8', newline='').write(s)
    chk = io.open(P, encoding='utf-8', newline='').read()
    assert chk == s
    print('OK lines %d->%d (%+d) | bytes %d->%d (%+d) | R block (%s,%s) | dollars_even=%s'
          % (n0, chk.count('\n'), chk.count('\n') - n0,
             b0, len(chk.encode('utf-8')), len(chk.encode('utf-8')) - b0,
             dl, db, chk.count('$') % 2 == 0))
    print('backup ->', BK)


if __name__ == '__main__':
    main()
