# -*- coding: utf-8 -*-
"""Atomic single-writer update for R2191-A: ZCS/PCR, a new algorithm family.
"""
import io
import json
import os
import re
import shutil

ROOT = 'd:/Users/15272/Desktop/AI4MATH'
P = os.path.join(ROOT, '随机图去环数.md')
FP = os.path.join(ROOT, 'logs', 'doc_fingerprint.json')
BK = os.path.join(ROOT, 'logs', 'backups', 'decycling_2026-11-05_pre_R2191.md')

RBLOCK = r'''
**R2191-A（Zero-Counting Squeeze 与 Phase-Cancelled Replica：把 $(L)$ 变成整函数零点与围道矩的算法族；PROVED 加 COMPUTATIONALLY_VERIFIED 加 CONJECTURAL）**

(i) 新对象（PROVED）：令 $Z_G(z)=\sum_{A\ \text{伪森林}}z^{\vert A\vert}=\sum_{k=0}^{K}N_kz^k$，$N_0=1$、$K=k_{\max}$，则**首项系数恰是 $N_K=N_{k_{\max}}$**，即 $(L)$ 的对象是 $Z_G$ 的最高次系数. 设零点为 $\zeta_1,\dots,\zeta_K$，由 $Z_G(0)=1$ 得精确
$$N_K=\prod_{j=1}^K(-\zeta_j)^{-1},\qquad \log N_K=-\sum_{j=1}^K\log\vert\zeta_j\vert,$$
故 $(L)\iff$ 零点模的几何平均趋于 $1$（$K=\Theta(n)$）. $14$ 个精确图上该恒等式最大误差 $4.97\times10^{-15}$.

(ii) Jensen 围道与 ZCS 不等式（PROVED）：对任意 $R>0$，$\mathcal I(R)=\frac1{2\pi}\int_0^{2\pi}\log\vert Z_G(Re^{i\theta})\vert d\theta=\sum_{\vert\zeta_j\vert<R}\log\frac R{\vert\zeta_j\vert}=K\log R+\log N_K+\mathcal O(R)$，其中 $\mathcal O(R)=\sum_{\vert\zeta_j\vert>R}\log\frac{\vert\zeta_j\vert}R\ge0$，取 $R\ge R_{\rm C}=1+\max_{k<K}N_k/N_K$ 时 $\mathcal O(R)=0$. 由 Hölder 配 Parseval $\frac1{2\pi}\int\vert Z_G\vert^2=\sum_kN_k^2R^{2k}$ 得
$$\log N_K\ \le\ \tfrac12\log\Big(\sum_{k=0}^K N_k^2R^{2k}\Big)-K\log R-\mathcal O(R).$$
右侧 $\sum_kN_k^2R^{2k}$ 是**等大小双副本**计数（$\vert A\vert=\vert A'\vert$），与经典二阶矩口径不同：等大小约束正是消除导致朴素退火二阶矩失败的重叠谱翼. 门：$14$ 图上 Jensen 残差 $\le3.55\times10^{-15}$、ZCS $14/14$ 成立，且比经典 $\log Z_G(R)-K\log R$ 紧（$n=4$ 为 $1.008$ 对 $1.622$）.

(iii) **算法 ZCS**（可执行决策过程）：输入 $G$ 的精确整数序列 $N_k$；令 $D_G(R)=\sum_kN_k^2R^{2k}$. 由 $N_K^2R^{2K}\le D_G(R)$ 与 Markov，$\mathbb P[N_K\ge e^{\epsilon n}]\le e^{-2\epsilon n}R^{-2K}\mathbb E[D_G(R)]$；故若 $\limsup\frac1n\log\mathbb E[D_G(e^{\beta^*})]\le2\beta^*\kappa_q$，则 $(L)$ 成立，**不经插值、空腔或 Kahn 系数级**. $\mathbb E[D_G(R)]$ 在 $n=3,4,5$ 由全部标号图的 Fraction 精确枚举给出（$12$ 组 $p,R$ 落盘）. 这是本项目首个把去环数最高层系数归约为等大小双副本一阶矩的算法.

(iv) 矩层级与辐角原理（PROVED 加门）：幂平均 $M_q=\big(\frac1{2\pi}\int\vert Z_G\vert^q\big)^{1/q}$ 随 $q$ 递增，故 $q\downarrow0$ 收敛到精确 Jensen 值 $\mathcal I(R)$，$\frac1q\log\frac1{2\pi}\int\vert Z_G\vert^q-K\log R$ 给出**一族单调收紧的 $(L)$ 上界**；$29$ 组精确系数高精度数值中 $q=0.25$ 全部最紧（**修正**：初稿误判 $L^2$ 最紧，幂平均单调性给出相反结论）. 辐角原理 $\frac1{2\pi}\Delta\arg Z_G(Re^{i\theta})=$ 圆内零点数，$29/29$ 与精确零点计数一致——留数、辐角、围道首次进入本课题.

(v) PCR（Phase-Cancelled Replica；CONJECTURAL）：$q\to0$ 的淬火版 $\mathbb E\big[\frac1{2\pi}\int\vert Z_G\vert^q\big]$ 是**带相位相消的 replica trick**，与标准 $\mathbb E[Z_G(R)^q]$ 不同. 全部 $n\le5$ 标号图的精确枚举给 $\Delta_n=\frac1n\big(\log\mathbb E\int\vert Z_G\vert^q-\log\mathbb E Z_G^q\big)\in[-0.255,-0.104]$，$12/12$ 为负、随 $n=3,4,5$ 缓降（均值 $-0.207,-0.162,-0.147$）；增益尚不足抵消退火 gap $A(\kappa_q)=0.264$ 且大 $n$ 趋势未定.

(vi) 同源定位与状态：ZCS 的 $\mathbb E[D_G]$ 被**退火—淬火 gap** $2A(\kappa_q)$ 主导，与经典二阶矩失败、R2189 的 $s_{\min}$、D-367 的带根耦合同源；PCR 的相位相消是唯一已测到能压低该 gap 的机制，但当前精确门不足. $(L)$、$(U)$、Kahn、P1a 未闭合. 与旧结论关系：R2190 的证书包、R2189 的同源核、R2188 的规范形、R2186 的浓度靶全部不变；本条只引入全新工具（整函数零点、Parseval、矩层级、辐角、带相位 replica）与一个可执行的判定过程.

门：`research/finiten/r2201_zcs.py`、`r2202_zcs2.py`、`r2203_moment.py`、`r2204_pcr.py`；JSON `decycling_results/finiten/r220{1,2,3,4}_*.json`；日志 `logs/r220*_*.log`。KILL-GATE：不命中"朴素/退火二阶矩"（本条用等大小双副本 $L^2$ 围道范数，非 $N_k$ 存在性二阶矩）、"两块鞍点 annealed 形态"（本条为整函数零点计数）、"次可加加集中"（不用次可加）；库外先例：Jensen 公式、Parseval、Eneström–Kakeya、replica trick 均为标准工具，但用于 FVS 最高层系数属首次（本次检索未发现先例）.（Δ行 @@DL@@，ΔB @@DB@@）
'''

LINE_LATEST = r'''最新 R = R2191-A。主靶：把 $(L)$ 归约为整函数 $Z_G$ 的零点对数势与等大小双副本围道矩（ZCS 算法，R2191-A(iii)）；条件判据为 $\limsup\frac1n\log\mathbb E[D_G(e^{\beta^*})]\le2\beta^*\kappa_q$. 并行靶为 $3$-连通核 $Q(v)\succeq0$ 的显式证书（R2190-A）、$\mathrm{Var}_{\mu_k}(\pi_{\rm add})=O(1/n)$ 与 $(U)$ 顶层计数比；$(BL)$ 仍 `BLOCKED-BY-OPEN-CONJECTURE(Kahn)` 但只属该路线。'''

LINE_NET = r'''净结论：R2191-A 给出一个前所未有的算法族——$Z_G(z)=\sum_Az^{\vert A\vert}$ 的首项系数就是 $N_{k_{\max}}$，由零点积 $N_K=\prod(-\zeta_j)^{-1}$ 把 $(L)$ 变成零点模几何平均趋于 $1$；Jensen 围道加 Parseval 给 ZCS 不等式 $\log N_K\le\frac12\log\sum N_k^2R^{2k}-K\log R-\mathcal O(R)$（$14$ 图零违例、Jensen 残差 $\le3.6\times10^{-15}$），并导出 Markov 判定过程. 幂平均单调性给 $q\downarrow0$ 的单调收紧上界族（$29$ 组 $q=0.25$ 最紧），辐角原理 $29/29$ 精确；PCR 相位相消 $\Delta_n\in[-0.255,-0.104]$（$12/12$ 负）. R2190 证书包、R2189 同源核、R2188 规范形不变；P1a 未闭合。'''

LINE_NEXT = r'''下一动作：① 证 $\mathbb E[D_G(e^{\beta^*})]$ 的双副本 EGF 率并判定 ZCS 的 Markov 条件（预期被退火 gap $2A(\kappa_q)$ 主导，须给出 no-go 或相位相消补偿）；② 把 $q\to0$ 的 PCR 写成零点计数测度的留数积分并用辐角原理给可证上界；③ 给 $3$-连通核 $Q(v)\succeq0$ 的受约束 SOS 证书；④ 证 $\mathrm{Var}_{\mu_k}(\pi_{\rm add})=O(1/n)$；⑤ 给 pf 集度剖面 LDP 的 $\rho(c,\kappa)$ 与定向熵 $s(\kappa)$ 闭式；⑥ 近侧三证书普适性与 M2 的 $(B)$ 侧. 文档统计见 §12 末。'''

REVIEW_ADD = r'''R2191 弧审稿（增量，针对"需要前所未有的算法"）：本弧确实引入一个此前未用于本课题的算法族——整函数零点、Jensen 围道、Parseval 等大小双副本、幂平均层级、辐角原理、带相位 replica——并把 $(L)$ 归约为可执行的 Markov 判定过程. 学术档次为方法论级创新，且三条定理全部精确验证；但**未解决 P1a**，且必须警惕"恒等式重述"陷阱. 硬伤清单：① 定理 A/B/C 是精确恒等式与 Hölder 不等式的重述，$(L)$ 的实质困难（淬火—退火 gap）并未消失，只是换成零点语言；② ZCS 的充分条件 $\limsup\frac1n\log\mathbb E[D_G(e^{\beta^*})]\le2\beta^*\kappa_q$ 与经典二阶矩同源，退火率由 $A(\kappa_q)=0.264>0$ 主导，预判该条件**不成立**（须明确检验，否则算法为空）；③ $q\to0$ 的 $\mathbb E\int\vert Z\vert^q$ 正是淬火自由能的难点，PCR 只是重参数化，未给新的可算对象；④ 相位相消 $\Delta_n$ 仅 $n\le5$ 精确加 $q\in\{0.5,1\}$，随 $n$ 缓降（$-0.207\to-0.147$），可能趋于 $0$，外推无依据；⑤ 不同图的 $Z_G(Re^{i\theta})$ 相位由 $N_k$ 的结构决定，图间随机化存疑，增益可能被图内主导项吃掉；⑥ 数值零点用浮点 `numpy.roots`，定理 A 虽高精度验证，零点模本身非严格有理证书；⑦ 未触及 $(U)$ 侧与 3-连通核. 升档路径：先用双副本 EGF 加驻相证或否 $\Delta_\infty=\lim\Delta_n$；若 $\vert\Delta_\infty\vert\ge A(\kappa_q)$ 则 PCR 闭合 $(L)$，否则本算法族应判死并记录其同源瓶颈，避免在恒等式重述上继续消耗. 净判断：$(L)$、$(U)$、P1a 仍各自 `OPEN`；改进以通过本审查为准，不以数值吻合为准.

'''

OLD_QTAIL = r'''⑧ 对 $3$-连通核搜 $Q(v)\succeq_{\rm coeff}0$ 的受约束 SOS 显式证书（Putinar 乘子取 R1857-A 的矩阵—森林恒等式，R2190-A(iv)）。'''
NEW_QTAIL = r'''⑧ 对 $3$-连通核搜 $Q(v)\succeq_{\rm coeff}0$ 的受约束 SOS 显式证书（Putinar 乘子取 R1857-A 的矩阵—森林恒等式，R2190-A(iv)）；⑨ 用双副本 EGF 加驻相判定 ZCS 的 Markov 条件与 PCR 的 $\Delta_\infty$，并执行 R2191-A 审稿的"证或判死"裁决。'''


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
    assert max(int(x) for x in re.findall(r'R(\d{4})', s)) == 2190
    os.makedirs(os.path.dirname(BK), exist_ok=True)
    shutil.copy2(P, BK)
    n0, b0, pipes0 = s.count('\n'), len(s.encode('utf-8')), s.count('|')

    anchor = '\n\n## 7 严格上界机器'
    assert s.count(anchor) == 1
    s = s.replace(anchor, '\n' + RBLOCK.strip('\n') + '\n' + anchor, 1)

    s = replace_line(s, '最新 R = R2190-A。', LINE_LATEST, '0.0 latest')
    s = replace_line(s, '净结论：', LINE_NET, '0.0 net')
    s = replace_line(s, '下一动作：', LINE_NEXT, '0.0 next')
    s = replace_once(s, '队首（2026-11-05 第二十八次改写）',
                     '队首（2026-11-05 第二十九次改写）', 'queue tag')
    s = replace_once(s, OLD_QTAIL, NEW_QTAIL, 'queue tail')

    a12 = '## 12 当前状态、依赖地图与下一步'
    assert s.count(a12) == 1
    s = s.replace(a12, REVIEW_ADD + a12, 1)

    rb = RBLOCK.strip('\n')
    dl = '+%d' % (rb.count('\n') + 1)
    db = '+%d' % len((rb + '\n').encode('utf-8'))
    assert s.count('@@DL@@') == 1 and s.count('@@DB@@') == 1
    s = s.replace('@@DL@@', dl, 1).replace('@@DB@@', db, 1)
    s = re.sub(r'本文统计：约 \d+ 行', '本文统计：约 %d 行' % s.count('\n'), s)

    assert s.count('|') == pipes0 and s.count('$') % 2 == 0
    assert '\r' not in s and '\t' not in s
    assert s.count('**R2191-A（') == 1 and s.count('最新 R = R2191-A') == 1
    io.open(P, 'w', encoding='utf-8', newline='').write(s)
    chk = io.open(P, encoding='utf-8', newline='').read()
    assert chk == s
    print('OK lines %d->%d (%+d) bytes %d->%d (%+d) R block (%s,%s) dollars_even=%s'
          % (n0, chk.count('\n'), chk.count('\n') - n0,
             b0, len(chk.encode('utf-8')), len(chk.encode('utf-8')) - b0,
             dl, db, chk.count('$') % 2 == 0))
    print('backup ->', BK)


if __name__ == '__main__':
    main()
