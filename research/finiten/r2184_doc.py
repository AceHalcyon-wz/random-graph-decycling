# -*- coding: utf-8 -*-
"""Atomic single-writer update for R2184-A: one R block, 0.0 (3 lines),
10.5 queue head, in-place R2183-A(iv) domain note, 11.2 erratum line,
11.6 review increment, 12.10 statistics.
"""
import io
import json
import os
import re
import shutil

ROOT = 'd:/Users/15272/Desktop/AI4MATH'
P = os.path.join(ROOT, '随机图去环数.md')
FP = os.path.join(ROOT, 'logs', 'doc_fingerprint.json')
BK = os.path.join(ROOT, 'logs', 'backups', 'decycling_2026-11-04_pre_R2184.md')

RBLOCK = r'''
**R2184-A（$R_k$ 单调律的 $K_{a,b}$ 反例、遗传引理与方差充分条件；PROVED 加 no-go 加 COMPUTATIONALLY_VERIFIED）**

(i) 判别性反例（no-go）：R2183-A(iv) 的 $R_k$ 递增**不是全图定理**。$K_{a,b}$（$a,b\ge4$、$n=10..14$）共 $21$ 例在 $k=4$ 给 $F(G)=\frac{N_4N_6}{N_5^2}>1$；最大 $K_{6,8}$（$n=14$）的 $N=[1,14,91,364,1001,602,413,184,49,6]$、$F=1.140752$，即 $R_5<R_4$；最小 $K_{4,10}$ 给 $F=1.003964$。机制：$K_{a,b}$ 无三角形故所有 $4$-子集皆为伪森林（$N_4=\binom n4$），而 $5$-子集含 $K_{2,3}$（$6$ 边、$2$ 个独立圈）骤失伪森林性，$N_5$ 断崖下降；$\mathbb G(n,c/n)$ 中 $\mathbb E[\#K_{2,3}]=O(c^6/n)\to0$，故该族不在 ER 典型域。$36$ 个 ER 图（$n=9..12$、$c=3/4/6$）与 $24$ 次边翻转爬山（$n=9..12$、$120$ 步每 seed，最优 $F\le0.757$）零违例，支持 whp 形态但不构成证明。

(ii) 遗传引理（PROVED）：对 $A=B\setminus\{v\}$、$\vert B\vert=\vert A\vert+1$、$A,B$ 皆伪森林，有 $g(B)\le g(A)-1$（$v$ 可加到 $A$，且 $B$ 的可加顶点集含于 $A$ 的可加顶点集去掉 $v$）；$247\,550$ 个 $(B,v)$ 对精确枚举零违例。均匀 $(B,v)$ 耦合使 $A$ 的分布为 $\nu_k\propto g\,\mu_k$，故
$$\bar g_{k+1}\le\mathbb E_{\nu_k}[g]-1=\bar g_k-1+\frac{\mathrm{Var}_{\mu_k}(g)}{\bar g_k},$$
$42$ 个图（$36$ ER 加 $6$ 个 $K_{a,b}$）上该链零违例。

(iii) 方差充分条件 (VC)（PROVED-推导）：由 R2183-A(E2) 的 $R_{k+1}\ge R_k\iff\bar g_{k+1}\le\frac{k+2}{k+1}\bar g_k$ 与 (ii) 得
$$\frac{\mathrm{Var}_{\mu_k}(g)}{\bar g_k}\le1+\frac{\bar g_k}{k+1}\ \Longrightarrow\ R_{k+1}\ge R_k.$$
ER $36$ 图上 (VC) 成立 $31$ 例且 (VC) $\Rightarrow R$ 递增 $36/36$；$6$ 个 $K_{a,b}$ 的 (VC) 恰在 $k=4$ 失败且与 $R$ 违例同层，故 (VC) 精确定位反例机制，并把 $(U)$ 的 bulk 归约改由"均匀 $\mathcal A_k$ 上 $g$ 的方差集中性"承担，不再依赖 $(SD')$ 空腔稳定性。(VC) 充分非必要（ER 上 $5$ 例 VC 失败仍 $R$ 递增）。

(iv) 状态与适用域收窄：R2183-A(iv) 的单调律适用域由 whp 进一步限定为"ER 典型域或 (VC) 逐层成立域"，正文已就地补注、§11.2 记一行；$(U)$ 归约形态与 R2182-A 的相消恒等式不变（下界仍由 $N_K\ge1$ 免费给出）。$(L)$、$(U)$、Kahn、P1a 状态不变。与旧结论关系：R2183-A(i)(ii)(iii) 的三条等价、图册门与 Mason 适用域鉴别不变，仅 (iv) 加限定；R2184-A 是 R2183-A 审稿硬伤②的显式实例。

门：`research/finiten/r2184_adversarial.py`、`r2184_variance.py`；JSON `decycling_results/finiten/r2184_*.json`；日志 `logs/r2184_*.log`。KILL-GATE：本条为 R2183-A 的对抗复核产物，不命中 KILL LIST 的"顶点族拟阵化"（不用拟阵）、"JPSP 定理直接套稀疏图"（不用 JPSP）、"两块鞍点 annealed 形态"（不用鞍点）；库外先例检索同 R2183-A。（Δ行 @@DL@@，ΔB @@DB@@）
'''

LINE_LATEST = r'''最新 R = R2184-A。主靶：证 ER 典型域上 $\mathrm{Var}_{\mu_k}(g)/\bar g_k\le1+\bar g_k/(k+1)$（R2184-A(iii) 的 (VC)）以交付 $R_k$ 递增，从而把 $(U)$ 压到顶层单点 $\bar g_{K-1}\ge Ke^{-\beta^*}$；$(L)$ 侧单序列夹逼不变；$(BL)$ 仍 `BLOCKED-BY-OPEN-CONJECTURE(Kahn)` 但只属该路线。'''

LINE_NET = r'''净结论：R2184-A(i) 以 $21$ 个 $K_{a,b}$ 反例（最大 $F=1.1408$，$k=4$）否决 $R_k$ 递增的全图形态，机制为 $K_{2,3}$ 密度导致的 $N_5$ 断崖，而 ER 的 $\mathbb E[\#K_{2,3}]=O(c^6/n)\to0$、$36$ 个 ER 图与 $24$ 次爬山零违例；R2184-A(ii) 证 $g(B)\le g(A)-1$，(iii) 给方差充分条件 (VC) 并验证 ER $31/36$ 成立、$K_{a,b}$ 恰在违例层失败，把 $(U)$ bulk 改由 $g$ 方差集中性承担。R2183-A 的等价式、Mason 适用域鉴别与 R2182-A 的相消恒等式保留；$\pi_{\rm ref}$ 一致上界限 annealed fresh-$v$ 口径。'''

LINE_NEXT = r'''下一动作：① 证 ER 典型域上 $\mathrm{Var}_{\mu_k}(g)\le\bar g_k+\bar g_k^2/(k+1)$ 的 concentration（度有界加局部树化，§7.2 扩号器模板），以交付 (VC) 与 R2183-A(iv) 的单点归约；② 用 R2182-A(iii) 的单序列夹逼给累计 slack 的上界（配合 U-2 平方和插值剩余与完整 $(\lambda_i)$ 剖面律）；③ 把 bulk 抑制率 $e^{-0.425n}$（$c=3$）写成可证形态；④ 近侧三证书普适性与 3-连通核；⑤ 弱接触与 M2 的 $(B)$ 侧。文档统计见 §12 末。'''

REVIEW = r'''R2184 弧审稿（增量，针对 R2183-A 的对抗复核）：本弧把 R2183-A 审稿硬伤②从"可能失效"变成显式反例，并给出一个可证的替代前提，属顶刊审稿要求的"通过审查"式改进。硬伤：① 反例止于 $n\le14$ 的稠密二部图，ER whp 无 $K_{2,3}$ 只是期望计数 $\mathbb E[\#K_{2,3}]=O(c^6/n)$，未给浓度或联合界，不能由此断言 ER whp 单调；② (VC) 是充分非必要（ER 上 $5$ 例 VC 失败仍 $R$ 递增），VC 失败不能否定单调，VC 在 ER 上是否 whp 成立未证，需 $g$ 的方差 concentration；③ 引理链的耦合 $\nu_k\propto g\mu_k$ 是逐图精确的，但 $\mu_k$ 为均匀 $\mathcal A_k$ 测度，与 R2181-A 的 annealed fresh-$v$ 口径不同，引用时须声明；④ 爬山仅 $n\le12$、$120$ 步每 seed，不能排除更大 $n$ 的稀疏反例；⑤ $N_4=\binom n4$ 的断崖机制依赖 $K_{a,b}$ 无三角形，ER 中三角形密度 $O(c^3/n)$ 亦趋于零，故"无三角形"本身不足以界定适用域，须用 $K_{2,3}$ 而非三角形。升档路径：证 (VC) 的 ER concentration（度有界加局部树化），则 $(U)$ 侧只剩 $\bar g_{K-1}\ge Ke^{-\beta^*}$，P1a 收缩为 $\log N_K=o(n)$ 加单点比值。净判断：$(L)$、$(U)$、P1a 仍各自 `OPEN`。

'''

ERRATUM_112 = r'''R2183-A(iv) 的 $R_k$ 递增律 → 适用域收窄：R2184-A(i) 给出 $K_{a,b}$ 族 $21$ 例全图反例（$k=4$、最大 $F=1.1408$），故该律不是全图定理；ER whp 形态与 R2184-A(iii) 的 (VC) 域保留，引用 (iv) 前须核对系综。'''

DOMAIN_NOTE = r'''【R2184-A 适用域收窄：$R_k$ 递增不是全图定理（$K_{a,b}$ 族 $21$ 例反例），本条 (iv) 的 whp 限定必要；ER 侧的新充分条件为 (VC)。】'''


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
    assert max(int(x) for x in re.findall(r'R(\d{4})', s)) == 2183
    os.makedirs(os.path.dirname(BK), exist_ok=True)
    shutil.copy2(P, BK)
    n0, b0, pipes0 = s.count('\n'), len(s.encode('utf-8')), s.count('|')

    anchor = '\n\n## 7 严格上界机器'
    assert s.count(anchor) == 1
    s = s.replace(anchor, '\n' + RBLOCK.strip('\n') + '\n' + anchor, 1)

    s = replace_line(s, '最新 R = R2183-A。', LINE_LATEST, '0.0 latest')
    s = replace_line(s, '净结论：', LINE_NET, '0.0 net')
    s = replace_line(s, '下一动作：', LINE_NEXT, '0.0 next')

    s = replace_once(s, '队首（2026-11-04 第二十一次改写）',
                     '队首（2026-11-04 第二十二次改写）', 'queue tag')
    s = replace_once(s,
                     r'队列：① 证顶点族版 Mason(1)（$R_k$ 递增，判据 $\bar g_{k+1}\le\frac{k+2}{k+1}\bar g_k$）以把 $(U)$ 压到顶层单点 $\bar g_{K-1}\ge Ke^{-\beta^*}$（R2183-A(iv)），$c=6$ 先做 $\theta_{RS}$ 区间算术；',
                     r'队列：① 证 (VC) 的 ER concentration（$\mathrm{Var}_{\mu_k}(g)/\bar g_k\le1+\bar g_k/(k+1)$，R2184-A(iii)）以交付 $R_k$ 递增并把 $(U)$ 压到顶层单点，$c=6$ 先做 $\theta_{RS}$ 区间算术；',
                     'queue item 1')

    # in-place domain note on R2183-A(iv)
    s = replace_once(s, '（逐图精确、无空腔输入）。',
                     '（逐图精确、无空腔输入）。' + DOMAIN_NOTE, 'R2183 domain note')

    # errata line before 11.3, review increment before 12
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
    assert s.count('**R2184-A（') == 1 and s.count('最新 R = R2184-A') == 1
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
