# -*- coding: utf-8 -*-
"""Atomic single-writer update for R2182-A: one R block at end of 6.5,
in-place 0.0 status lines, 10.5 queue head, 11.6 review increment, 12.10 stats.

Pre-write doc_guard check is performed by the caller; this script re-checks
inside main() so a concurrent writer cannot be overwritten silently.
"""
import io
import json
import os
import re
import shutil

ROOT = 'd:/Users/15272/Desktop/AI4MATH'
P = os.path.join(ROOT, '随机图去环数.md')
FP = os.path.join(ROOT, 'logs', 'doc_fingerprint.json')
BK = os.path.join(ROOT, 'logs', 'backups', 'decycling_2026-11-04_pre_R2182.md')

RBLOCK = r'''
**R2182-A（$(U)$ 与 $(L)$ 相加相消的逐图精确恒等式、裁决与单序列夹逼；PROVED 加 no-go 加 COMPUTATIONALLY_VERIFIED）**

(i) 精确恒等式（PROVED）：对任意图、任意实数 $\beta$，令 $N_k=\#\{A:\vert A\vert=k,\ G[A]\ \text{伪森林}\}$、$N_0=1$、$K=k_{\max}$、$R_k=\log\frac{N_k}{N_{k+1}}$（$0\le k<K$）。望远镜 $\sum_{k<K}R_k=\log N_0-\log N_K=-\log N_K$ 给
$$\sum_{k<K}\big[\beta-R_k\big]=\beta K+\log N_K.$$
$\pi_k=\frac{(k+1)N_{k+1}}{(n-k)N_k}$、$\Lambda_k=-\log\pi_k$ 作为两侧共用的淬火对象在求和中**精确消去**；配精确整数恒等式 $\prod_{k<K}\frac{k+1}{n-k}=\binom nK^{-1}$ 得等价形 $\sum_{k<K}[\beta-R_k]=\beta K+\log\binom nK-\sum_{k<K}\Lambda_k$。sympy 对 $K=1..14$ 符号序列零残差；$1\,458$ 个图（$n\le5$ 全图 $1\,096$ 例加 $n=6..9$ 随机 ER $362$ 例）乘 $7$ 个 $\beta$（$0,1,3.175,12.97,15.97,23.14,26$）精确有理加 dps $=50$ 全过，最大残差 $6.9\times10^{-49}$；顺带核对 $\pi_k\in(0,1]$、$\log N_K=\log\binom nK-\sum\Lambda_k$。

(ii) 对"两侧相加高阶项精确相消"的裁决（PROVED 加 no-go）：相消为**恒等式级真**，但幸存的不是 $0$ 而是 $\log N_K$，即 $(L)$ 的障碍本身。由 $N_K\ge1$ 得累计斜率亏损 $\sum_{k<K}[\beta^*-R_k]\ge\beta^*K$ 无条件，且 $(L)\iff\sum_{k<K}[\beta^*-R_k]=\beta^*K+o(n)$。故任何"$(U)$ 侧留 $\epsilon n$ 余量、$(L)$ 侧留 $\epsilon n$ 余量、相加相消"的方案都精确退化为 $\log N_K=o(n)$：相消把 $(U)$ 的信息重新参数化为 $(L)$，不产生新证明路线。这与 §2.1 的 $\mathrm{gap}=\lim_n\frac1n\log N_{k_{\max}}$、§2.4 的 $(U)\iff(L)$ 加单向斜率界、§2.5 的四路线同源核一致，并把 R2175-A 的"同一 $(r_k)$ 序列"升级为恒等式。

(iii) 单序列夹逼（PROVED-条件于斜率半边适用域）：§2.4 的斜率半边逐层形态为 $R_k\le\beta^*$（bulk 由 $(SD')$ 本地稳定性加度有界、顶层由接触斜率负责），即 $\beta^*-R_k\ge0$；与 (i) 合并得
$$(U)+(L)\iff\Big\{\beta^*-R_k\ge0\ (k<K)\Big\}\wedge\Big\{\sum_{k<K}(\beta^*-R_k)\le\beta^*K+o(n)\Big\},$$
即只需证一个上界，下界免费。定量推论：若 $\beta^*-R_k\ge\delta$ 的层数 $\ge\rho n$，则 $\log N_K\ge\rho\delta n$、$(L)$ 失败；故 $(L)$ 等价于"slack 超过 $\epsilon_n\to0$ 的层数为 $o(n)/\epsilon_n$"，比"逐层 $o(1)$"弱且精确。与 R2180-A(iii) 合并：$\sum(\beta^*-R_k)\le\beta^*K+H(\kappa_q)n-\sum_k\big(-\log\mathbb E_A[\pi_{\rm ref}]\big)$，故剖面律饱和与 (iii) 的上界是同一条件；R2181-A(iii) 指出 $f$ 单参数不足，未知量仍为完整 $(\lambda_i)$ 剖面。

(iv) 平凡窗口与层对相消 no-go（COMPUTATIONALLY_VERIFIED）：由 $\sum\Lambda_k\ge0$ 得 $\frac1n\log N_K\le H(\kappa_q)$，故累计 slack 每顶点落在 $[\beta^*\kappa_q,\beta^*\kappa_q+H(\kappa_q)]$；以 §8.2 锁定 $\beta^*$ 读数（非严格、仅作窗口）给 $c=4/6/8/10$ 的 $[18.2137,18.7315]$、$[10.6277,11.2650]$、$[9.6069,10.2868]$、$[6.6964,7.3890]$，宽度 $0.5178/0.6373/0.6799/0.6926$，$(L)$ 要求取下端。退火参照剖面上 $k\leftrightarrow K-1-k$ 型层对相消在 $n=2000$ 的配对和范围 $[26.7,52.0]$、远离 $0$，故该反射型对合判死；若要相消须用非平凡对合或 $S$ 项修正。

(v) 状态：$(L)$、$(U)$、Kahn 状态不变；本条只把 GAP-1 的"两条非独立残余"定量化，并把 (iii) 的上界列为新的单标量靶。与旧结论关系：R2179-A(ii) 的积分方程与 R2180-A(iii) 的必要条件不变；(iii) 给出它们的累计形式。$\beta^*$ 的空腔读数不进证明链。

门：`research/finiten/r2182_ul_cancellation.py`；JSON `decycling_results/finiten/r2182_ul_cancellation.json`；日志 `logs/r2182_ul_cancellation.log`。KILL-GATE：R2173-A(ii) 的层和 no-go 针对跨 $\delta n$ 层的 Markov 界 $\mathbb E[\sum_{k\in W}N_k]/t$，本条是单图内 $\log$ 层比的望远镜恒等式、无概率输入，不命中；判死清单中"次可加加集中 $R=\Omega(n)$"的 $R$ 为边际残差、"两块鞍点 annealed 形态"为率函数，均与逐层比 $R_k$ 口径不同；库内 §10.5 队首①为 OPEN 条目，库外先例本次检索未发现同形恒等式被用作 P1a 夹逼。（Δ行 @@DL@@，ΔB @@DB@@）
'''

LINE_LATEST = r'''最新 R = R2182-A。主靶：$\sum_{k<K}(\beta^*-R_k)\le\beta^*K+o(n)$ 配合斜率半边逐层非负的单序列夹逼（R2182-A(iii)），其下界 $\beta^*K$ 无条件；$(BL)$ 仍 `BLOCKED-BY-OPEN-CONJECTURE(Kahn)` 但只属该路线。'''

LINE_NET = r'''净结论：R2182-A(i) 给逐图精确恒等式 $\sum_{k<K}(\beta-R_k)=\beta K+\log N_K$，$(U)$ 侧累计斜率亏损与 $(L)$ 侧障碍相消后幸存 $\log N_K$ 而非 $0$，故"两侧余量相加相消"精确退化为 $(L)$ 本身（no-go）；$\pi_{\rm ref}=e^{-\mu q}(1+\mu q)$ 的一致上界只成立于 annealed fresh-$v$ 口径（R2181-A(i) 的 quenched 反例），R2180-A(iii) 的严格必要条件与 R2179-A 的积分方程保留；饱和过冲 $0.4543n$、逐层常量靶 $f^\ast=0.0875$、2-支配 bulk 瓶颈 $0.4250n$、含 $K_4$ minor 的无限族多元 MTP 证书不变。'''

LINE_NEXT = r'''下一动作：① 用 R2182-A(iii) 的单序列夹逼给累计 slack 的上界（配合 U-2 平方和插值剩余与 R2180/R2181 的完整 $(\lambda_i)$ 剖面律）；② 把 bulk 抑制率 $e^{-0.425n}$（$c=3$）写成可证形态（2-支配单独不足）；③ 近侧三证书的普适性与 3-连通核；④ 弱接触 $k_{\max}=\kappa_qn+o(n/\log n)$；⑤ M2 的 $(B)$ 侧。文档统计见 §12 末。'''

REVIEW = r'''R2182 弧审稿（增量，针对"$(U)$ 与 $(L)$ 相加高阶项精确相消"）：结论为恒等式级真、方法论级假。学术档次：精确重述加裁决，可独立复核，属二区骨架的靶心澄清，不是新机制；价值在于把 GAP-1 的"两条非独立残余"变成一条可判定的单序列夹逼，并判死一类"留余量再相消"的证明方案。硬伤：① 恒等式对任意 $\beta$ 成立，故 $\beta^*$ 的选取不进入证明，数值窗口表用的 $\beta^*$ 来自空腔（非严格），不得进证明链；② (iii) 的逐层 $R_k\le\beta^*$ 只在 $(SD')$ 有效域（有限 $\beta$、度有界）有依据，$\beta^*$ 端点需单独处理，若逐层非负失败则"下界免费"失效，只剩恒等式 (i)；③ "相消不产生新路线"只裁决**相加型**方案，不排除用 (i) 把 $(U)$ 的插值剩余与 $\log N_K$ 写进同一个双副本 Gram 泛函后得到新上界（U-2 的平方和形态），这是本条未排除的正面可能；④ 层对相消 no-go 只判死退火参照剖面上的反射型对合，不排除淬火剖面的非平凡对合；⑤ 平凡窗口宽度 $0.52$–$0.69$ 很松，须剖面律收紧。升档路径：把 (i) 的 $\log N_K$ 用 R2180 的 $\pi_{\rm ref}$ 剖面律展开，再对 $\sum(\beta^*-R_k)$ 用 U-2 平方和插值剩余给上界，若两者在同一 Gram 矩阵上闭合则 (iii) 的上界可证。净判断：P1a 未闭合，$(L)$、$(U)$ 仍各自 `OPEN`。

'''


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
    # pre-write fingerprint assertion (concurrent-writer guard)
    cur = json.loads(io.open(FP, encoding='utf-8').read())
    s = io.open(P, encoding='utf-8', newline='').read()
    assert cur['lines'] == s.count('\n') and cur['bytes'] == len(s.encode('utf-8')), \
        'doc changed by another writer; abort'
    maxR = max(int(x) for x in re.findall(r'R(\d{4})', s))
    assert maxR == 2181, 'unexpected maxR=%d' % maxR
    os.makedirs(os.path.dirname(BK), exist_ok=True)
    shutil.copy2(P, BK)
    n0, b0, pipes0 = s.count('\n'), len(s.encode('utf-8')), s.count('|')

    # 1 one R block
    anchor = '\n\n## 7 严格上界机器'
    assert s.count(anchor) == 1
    s = s.replace(anchor, '\n' + RBLOCK.strip('\n') + '\n' + anchor, 1)

    # 2 0.0 status (three lines in place)
    s = replace_line(s, '最新 R = R2181-A。', LINE_LATEST, '0.0 latest')
    s = replace_line(s, '净结论：', LINE_NET, '0.0 net')
    s = replace_line(s, '下一动作：', LINE_NEXT, '0.0 next')

    # 3 10.5 queue head
    s = replace_once(s, '队首（2026-11-04 第十九次改写）',
                     '队首（2026-11-04 第二十次改写）', 'queue tag')
    s = replace_once(s,
                     r'队列：① 先按 R2181-A(ii) 定 $\mathrm{slack}$ 紧性，再把 R2180-A(iii) 的剖面律写成 $\tau(A)$ 加树分量尺寸分布的联合大偏差鞍点，$c=6$ 先做 $\theta_{RS}$ 区间算术；',
                     r'队列：① 用 R2182-A(iii) 的单序列夹逼（逐层非负加累计 $\le\beta^*K+o(n)$）配合完整 $(\lambda_i)$ 剖面律定 $\sum\Lambda_k$，$c=6$ 先做 $\theta_{RS}$ 区间算术；',
                     'queue item 1')

    # 4 adversarial review increment
    a12 = '## 12 当前状态、依赖地图与下一步'
    assert s.count(a12) == 1
    s = s.replace(a12, REVIEW + a12, 1)

    # 5 delta = R block size; statistics counter
    rb = RBLOCK.strip('\n')
    dl = '+%d' % (rb.count('\n') + 1)
    db = '+%d' % len((rb + '\n').encode('utf-8'))
    assert s.count('@@DL@@') == 1 and s.count('@@DB@@') == 1
    s = s.replace('@@DL@@', dl, 1).replace('@@DB@@', db, 1)
    s = re.sub(r'本文统计：约 \d+ 行', '本文统计：约 %d 行' % s.count('\n'), s)

    assert s.count('|') == pipes0, 'pipe introduced'
    assert s.count('$') % 2 == 0, 'dollars unbalanced'
    assert '\r' not in s and '\t' not in s
    assert s.count('**R2182-A（') == 1 and s.count('最新 R = R2182-A') == 1
    io.open(P, 'w', encoding='utf-8', newline='').write(s)
    chk = io.open(P, encoding='utf-8', newline='').read()
    assert chk == s
    print('OK lines %d->%d (%+d) | bytes %d->%d (%+d) | R block (%s,%s) | pipes=%d dollars_even=%s'
          % (n0, chk.count('\n'), chk.count('\n') - n0,
             b0, len(chk.encode('utf-8')), len(chk.encode('utf-8')) - b0,
             dl, db, chk.count('|'), chk.count('$') % 2 == 0))
    print('backup ->', BK)


if __name__ == '__main__':
    main()
