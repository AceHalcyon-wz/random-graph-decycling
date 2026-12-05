# -*- coding: utf-8 -*-
"""Atomic single-writer update for R2183-A (one R block, 0.0, 10.5, 11.6, 12.10).
Pre-write doc_guard fingerprint assertion guards against the concurrent writer.
"""
import io
import json
import os
import re
import shutil

ROOT = 'd:/Users/15272/Desktop/AI4MATH'
P = os.path.join(ROOT, '随机图去环数.md')
FP = os.path.join(ROOT, 'logs', 'doc_fingerprint.json')
BK = os.path.join(ROOT, 'logs', 'backups', 'decycling_2026-11-04_pre_R2183.md')

RBLOCK = r'''
**R2183-A（$R_k$ 单调律与 $(U)$ 的 bulk 归约：三条精确等价、判别性图册与 Mason 文献对接；PROVED 加 COMPUTATIONALLY_VERIFIED 加 CONDITIONAL）**

(i) 三条精确等价（PROVED）：记 $\pi_k=\frac{(k+1)N_{k+1}}{(n-k)N_k}$、$\bar g_k=\frac{(k+1)N_{k+1}}{N_k}=(n-k)\pi_k$、$R_k=\log\frac{N_k}{N_{k+1}}$。对 $0\le k\le K-2$，
$$R_{k+1}\ge R_k\iff N_{k+1}^2\ge N_kN_{k+2}\iff\frac{\bar g_{k+1}}{k+2}\le\frac{\bar g_k}{k+1}\iff\frac{\pi_{k+1}}{\pi_k}\le\Big(1+\frac1{k+1}\Big)\Big(1+\frac1{n-k-1}\Big).$$
末式右端 $>1$，故 ULC（$\pi_{k+1}\le\pi_k$，即 $p_k=N_k/\binom nk$ 对数凹）是 $R_k$ 递增的充分不必要条件，松弛因子恰为 Mason(3) 相对 Mason(1) 的加强因子。sympy 对末式重排精确相等；$143\,785$ 个层对上三条等价与蕴含 ULC $\Rightarrow R$ 递增零违例。

(ii) 判别性图册（COMPUTATIONALLY_VERIFIED）：$34\,554$ 个图（$n\le6$ 全图 $33\,864$ 例加 $n=7..11$ 随机 ER $690$ 例）上 $R_k$ 递增**零违例**；ULC 有 $2$ 例违例且均在顶层，显式见证 $n=7,K=6,k=4$ 的 $\pi_4=\frac7{18}<\pi_5=\frac37$（因子 $\frac95$）与 $n=11,K=10,k=8$ 的 $\pi_8=\frac37<\pi_9=\frac12$（因子 $\frac53$），二者 $R_k$ 仍递增，故 $R$ 递增严格弱于 ULC 且更稳健。松弛因子图册最小 $\frac75=1.4$、bulk 均值 $2.10$、顶层均值 $1.91$。$P_G(t)=\sum_kN_kt^k$ 在 $34\,546/34\,554$ 图上非全实根（容差 $10^{-4}$ 乘根尺度），仅 $8$ 例退化小图通过，故 Newton/实根性路线不能证 (i)。bulk 违例 $0$、顶层 $2$ 例与 §2.4 的"bulk 由 $(SD')$、临界窗口由接触斜率负责"定位一致。

(iii) 文献对接与适用域（KILL-GATE 库外）：本次检索（查询词 "pseudoforest vertex family log-concavity N_k independence polynomial bicircular matroid"）定位 Mason 三层——Mason(1) $I_k^2\ge I_{k+1}I_{k-1}$（Adiprasito–Huh–Katz 2018，组合 Hodge）、Mason(2) 带 $1+\frac1k$（Huh–Schröter–Wang 2018）、Mason(3) 超对数凹带 $(1+\frac1k)(1+\frac1{n-k})$（Anari–Liu–Oveis Gharan–Vinzant 与 Brändén–Huh 2020，Lorentzian 多项式）；伪森林**边集**族即 bicircular matroid（arXiv:2011.06330, Def. B.4），故三层对边集独立集数 $I_k$ 无条件成立。本项目的 $N_k$ 是**顶点集**计数，KILL LIST 已判该族非拟阵（$C_6$ 加 $7$ 双弦的 $13$ 顶点反例），三层 Mason 定理不得直接套用；但 (i) 的 $R_k$ 递增恰是顶点族版 Mason(1)、ULC 是顶点族版 Mason(3)，且松弛因子逐位相同，故这是一条明确的结构迁移线索而非新定理。Chudnovsky–Seymour 的 claw-free 独立多项式实根定理亦不适用（(ii) 的实根统计）。本次检索未发现"顶点伪森林族 $R_k$ 递增"的先例。

(iv) $(U)$ 的归约（CONDITIONAL 于 whp 单调律）：若对 $\mathbb G(n,c/n)$ whp 有 $R_k$ 递增于 $k<K$，则 $\max_{k<K}R_k=R_{K-1}$，斜率半边 $R_k\le\beta^*$ 的 $\Theta(n)$ 个逐层条件归约为单点 $R_{K-1}\le\beta^*$，等价 $\bar g_{K-1}\ge Ke^{-\beta^*}$（R2173-A(iv)）；结合 R2182-A(iii) 得 $\mathrm{P1a}\iff\{\bar g_{K-1}\ge Ke^{-\beta^*}\}\wedge\{\log N_K=o(n)\}$。即 $(U)$ 侧 bulk 段不再需要 $(SD')$ 空腔稳定性，只剩顶层"局部极大/最大计数比"；新可执行判据为 $\bar g_{k+1}\le\frac{k+2}{k+1}\bar g_k$（逐图精确、无空腔输入）。

(v) no-go 与状态：不能用独立多项式实根性、拟阵 Mason 定理或"$\pi_k$ 递减"作为全层定理交付 (iv)（(ii)(iii) 给出反例与适用域）；若单调律在大 $n$ 的顶层失效，$\max R_k\ne R_{K-1}$，归约只能分段使用且 $\beta^*$ 端点须由接触斜率单独负责。与旧结论关系：R2182-A(iii) 的夹逼不变（下界仍由 $N_K\ge1$ 免费给出），本条只压缩其上界前提的层数；R2173-A(iv) 的顶层等价式成为归约后的唯一 $(U)$ 条件。$(L)$、$(U)$、Kahn、P1a 状态不变。

门：`research/finiten/r2183_ulc_probe.py`、`r2183_Rk_monotone.py`、`r2183_equivalences.py`；JSON `decycling_results/finiten/r2183_*.json`；日志 `logs/r2183_*.log`。KILL-GATE：不命中 R2173-A(ii) 的跨层 Markov no-go（本条为单图逐层对数比）、"顶点族拟阵化"（本条不假设拟阵，反而给出其失效的实根统计与适用域判别）、"逐层预算 $\mathcal R_k$"（口径不同）；库内 §10.5 队首①与 GAP-2（$\chi_v$ 单调性）为 OPEN 条目。（Δ行 @@DL@@，ΔB @@DB@@）
'''

LINE_LATEST = r'''最新 R = R2183-A。主靶：证顶点伪森林族的 $R_k$ 递增律（顶点族版 Mason(1)），把 $(U)$ 的 $\Theta(n)$ 个逐层条件归约为单点 $\bar g_{K-1}\ge Ke^{-\beta^*}$（R2183-A(iv)）；$(L)$ 侧单序列夹逼不变；$(BL)$ 仍 `BLOCKED-BY-OPEN-CONJECTURE(Kahn)` 但只属该路线。'''

LINE_NET = r'''净结论：R2183-A 给 $R_{k+1}\ge R_k\iff N_{k+1}^2\ge N_kN_{k+2}\iff\frac{\bar g_{k+1}}{k+2}\le\frac{\bar g_k}{k+1}\iff\frac{\pi_{k+1}}{\pi_k}\le(1+\frac1{k+1})(1+\frac1{n-k-1})$，在 $34\,554$ 图上零违例、ULC 顶层 $2$ 反例、实根性 $34\,546$ 例失败；Mason 三层只对边集 bicircular 拟阵成立，顶点族不得直接套用；若 whp 单调则该把 $(U)$ 压到顶层单点。R2182-A(i) 的相消恒等式与其 no-go 保留，$\pi_{\rm ref}$ 的一致上界限 annealed fresh-$v$ 口径（R2181-A(i)），R2179/R2180 的严格必要条件与无限族多元 MTP 证书不变。'''

LINE_NEXT = r'''下一动作：① 构造注入 $\mathcal A_{k+2}\times\mathcal A_k\to\mathcal A_{k+1}^2$ 或给顶点伪森林族 Lorentzian 表示以证 $\frac{\bar g_{k+1}}{k+2}\le\frac{\bar g_k}{k+1}$（顶点族版 Mason(1)，R2183-A(iv)）；② 用 R2182-A(iii) 的单序列夹逼给累计 slack 的上界（配合 U-2 平方和插值剩余与完整 $(\lambda_i)$ 剖面律）；③ 把 bulk 抑制率 $e^{-0.425n}$（$c=3$）写成可证形态；④ 近侧三证书普适性与 3-连通核；⑤ 弱接触与 M2 的 $(B)$ 侧。文档统计见 §12 末。'''

REVIEW = r'''R2183 弧审稿（增量）：档次为结构律加归约，把 $(U)$ 的 bulk 从空腔假设换成纯组合可证靶，属二区骨架的靶心收缩；精确等价与 Mason 适用域鉴别可独立复核。硬伤：① 门止于 $n\le11$ 有限图册，$n\le6$ 全图零违例不推出 $n\to\infty$ whp，须注入型证明或浓度论证，本条只给 `CONDITIONAL` 归约；② 顶层 $2$ 例 ULC 违例说明临界窗口需单独处理，若大 $n$ 时 $R_{K-1}$ 反而下降则 $\max R_k\ne R_{K-1}$、归约失效；③ E3 松弛因子图册最小 $1.4$、bulk 均值 $2.10$ 是有限 $n$ 读数，随 $n$ 可能趋于 $1$，ULC 充分性的余量可能消失；④ (iv) 仍条件于斜率半边在 $\beta^*$ 端点的适用域，"归约为单点"不等于 $(U)$ 已证；⑤ 实根性统计用数值容差，$8$ 例全实根可能含退化重根的数值假阳性，不影响 no-go 方向；⑥ Mason 三层的引用须区分边集拟阵（已证）与顶点族（本项目对象，未证），不得把前者当后者。升档路径：优先构造注入或 Lorentzian 表示证顶点族版 Mason(1)；若得证，$(U)$ 侧只剩 $\bar g_{K-1}\ge Ke^{-\beta^*}$，P1a 收缩为 $\log N_K=o(n)$ 加单点比值，主靶回到 $(L)$ 的剖面律。净判断：$(L)$、$(U)$、P1a 仍各自 `OPEN`。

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
    cur = json.loads(io.open(FP, encoding='utf-8').read())
    s = io.open(P, encoding='utf-8', newline='').read()
    assert cur['lines'] == s.count('\n') and cur['bytes'] == len(s.encode('utf-8')), \
        'doc changed by another writer; abort'
    maxR = max(int(x) for x in re.findall(r'R(\d{4})', s))
    assert maxR == 2182, 'unexpected maxR=%d' % maxR
    os.makedirs(os.path.dirname(BK), exist_ok=True)
    shutil.copy2(P, BK)
    n0, b0, pipes0 = s.count('\n'), len(s.encode('utf-8')), s.count('|')

    anchor = '\n\n## 7 严格上界机器'
    assert s.count(anchor) == 1
    s = s.replace(anchor, '\n' + RBLOCK.strip('\n') + '\n' + anchor, 1)

    s = replace_line(s, '最新 R = R2182-A。', LINE_LATEST, '0.0 latest')
    s = replace_line(s, '净结论：', LINE_NET, '0.0 net')
    s = replace_line(s, '下一动作：', LINE_NEXT, '0.0 next')

    s = replace_once(s, '队首（2026-11-04 第二十次改写）',
                     '队首（2026-11-04 第二十一次改写）', 'queue tag')
    s = replace_once(s,
                     r'队列：① 用 R2182-A(iii) 的单序列夹逼（逐层非负加累计 $\le\beta^*K+o(n)$）配合完整 $(\lambda_i)$ 剖面律定 $\sum\Lambda_k$，$c=6$ 先做 $\theta_{RS}$ 区间算术；',
                     r'队列：① 证顶点族版 Mason(1)（$R_k$ 递增，判据 $\bar g_{k+1}\le\frac{k+2}{k+1}\bar g_k$）以把 $(U)$ 压到顶层单点 $\bar g_{K-1}\ge Ke^{-\beta^*}$（R2183-A(iv)），$c=6$ 先做 $\theta_{RS}$ 区间算术；',
                     'queue item 1')

    a12 = '## 12 当前状态、依赖地图与下一步'
    assert s.count(a12) == 1
    s = s.replace(a12, REVIEW + a12, 1)

    rb = RBLOCK.strip('\n')
    dl = '+%d' % (rb.count('\n') + 1)
    db = '+%d' % len((rb + '\n').encode('utf-8'))
    assert s.count('@@DL@@') == 1 and s.count('@@DB@@') == 1
    s = s.replace('@@DL@@', dl, 1).replace('@@DB@@', db, 1)
    s = re.sub(r'本文统计：约 \d+ 行', '本文统计：约 %d 行' % s.count('\n'), s)

    assert s.count('|') == pipes0, 'pipe introduced'
    assert s.count('$') % 2 == 0, 'dollars unbalanced'
    assert '\r' not in s and '\t' not in s
    assert s.count('**R2183-A（') == 1 and s.count('最新 R = R2183-A') == 1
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
