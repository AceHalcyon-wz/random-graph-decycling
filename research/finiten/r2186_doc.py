# -*- coding: utf-8 -*-
"""Atomic single-writer update for R2186-A: one R block, 0.0 (3 lines),
10.5 queue head, in-place R2185-A(ii)/(iv) erratum note, 11.2 line,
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
BK = os.path.join(ROOT, 'logs', 'backups', 'decycling_2026-11-04_pre_R2186.md')

RBLOCK = r'''
**R2186-A（显式 $C^\ast$ 阈值、Lipschitz 松弛的定量失败与靶心修正；PROVED 加 no-go 加 COMPUTATIONALLY_VERIFIED）**

(i) 精确恒等式与夹逼（PROVED）：对伪森林 $G[A]$，$\tau(A)=k-e(A)$（树分量 $e_C=\vert C\vert-1$、单圈分量 $e_C=\vert C\vert$，求和即得）；配简单图 girth $\ge3$ 得 $\frac{k-e(A)}{k}\le f(A)\le1-\frac{3(c(A)-k+e(A))}{k}$，$c(A)$ 为分量数。$49$ 个图的精确枚举零违例。

(ii) 显式阈值 $C^\ast$（PROVED，sympy 零残差）：由 R2185-A(i) 的 $\mathrm{Var}(\pi_{\rm ref}(f))\le\frac{\mu^2}{e^2}\mathrm{Var}(f)$ 与 R2184-A(iii) 的 (VC)，设 $\mathrm{Var}(f)=C/n$、$\kappa=k/n$、$\mu=c\kappa$，得 (VC) 的充分条件
$$C\le C^\ast(\kappa,c,\pi_k)=\frac{e^2\pi_k}{(1-\kappa)\mu^2}+\frac{e^2\pi_k^2}{\kappa\mu^2}=\frac{e^2\pi_k(\kappa+\pi_k-\kappa\pi_k)}{c^2\kappa^3(1-\kappa)}.$$
而 $(L)$ 侧的累计参考模型误差为 $O(C)=o(n)$，任意有限 $C$ 足够；故全部瓶颈压成单条显式数值不等式 $n\mathrm{Var}_{\mu_k}(f)\le C^\ast$。

(iii) 判别性门与 no-go（COMPUTATIONALLY_VERIFIED）：$42$ 个 ER 图（$n=8..14$、$c=3/4/6$）上 $\min_\kappa C^\ast\in[0.047,1.933]$，实测 $n\mathrm{Var}(f)\le3.110$、最大比值 $\frac{n\mathrm{Var}(f)}{C^\ast}=31.34$，仅 $6/42$ 图全层满足 $C^\ast$；但 (VC) 本身在 $35/42$ 图、$287/296$ 层成立。有限尺寸标度给 $n\mathrm{Var}(f)$ 均值由 $1.711$（$n=8$）缓增至 $2.685$（$n=14$），不支持有界 $O(1/n)$；$K_{a,b}$ 族由 $2.494$（$n=10$）线性增至 $3.923$（$n=16$），且 $n\ge13$ 与 $R_k$ 违例同步。故 R2185-A(ii) 的充分链不能交付 (VC)。

(iv) 松弛损失与口径跳变（勘误）：(VC) 左端逐图精确为 $\frac{(n-k)\mathrm{Var}_{\mu_k}(\pi_{\rm add})}{\pi_k}$（由 $g=(n-k)\pi_{\rm add}$ 恒等），无需 Lipschitz 步；R2185 经 $\mathrm{Var}(\pi_{\rm ref}(f))$ 绑定到 $\mathrm{Var}(f)$ 的松弛损失因子中位 $2.093$、最大 $40.160$、$10$ 个层对 $>10$，且最小 $0.567<1$ 说明 $\mathrm{Var}(\pi_{\rm ref}(f))$ 与 $\mathrm{Var}(\pi_{\rm add})$ **无单调关系**——故其 $(U)$ 侧链不是严格充分推导，降为启发式；R2185-A 正文与 §11.2 已就地补注。$(L)$ 侧的 Jensen 链 $\mathbb E[\pi_{\rm ref}(f)]=\pi_{\rm ref}(\bar f)+O(\mu^2\mathrm{Var}(f))$ 在 annealed 口径内仍严格。

(v) 靶心修正与状态：**正确浓度对象是 $\mathrm{Var}_{\mu_k}(\pi_{\rm add})=O(1/n)$**（直接给 (VC)，不经 Lipschitz 或参考族），数值门给 ER 图 $n\mathrm{Var}(\pi_{\rm add})\le1.011$（$n=8..14$，均值 $0.182\to0.357$ 有界），与 $n\mathrm{Var}(f)$ 的缓增对照。主靶由 $\mathrm{Var}(f)$ 改为 $\mathrm{Var}(\pi_{\rm add})$；R2182-A 的相消恒等式、R2183-A 的等价式与 Mason 适用域、R2184-A 的 $K_{a,b}$ 反例与遗传引理全部不变。$(L)$、$(U)$、Kahn、P1a 状态不变。

门：`research/finiten/r2186_cstar.py`、`r2186_relaxation.py`；JSON `decycling_results/finiten/r2186_*.json`；日志 `logs/r2186_*.log`。KILL-GATE：不命中 KILL LIST 的"朴素二阶矩"（本条为参考族内方差阈值，非图间二阶矩）、"两块鞍点 annealed 形态"、"次可加加集中"（不用次可加）；库外同 R2183-A/R2184-A。（Δ行 @@DL@@，ΔB @@DB@@）
'''

LINE_LATEST = r'''最新 R = R2186-A。主靶：证 whp $\mathrm{Var}_{\mu_k}(\pi_{\rm add})=O(1/n)$（$\pi_{\rm add}=g/(n-k)$ 逐图精确），该浓度直接交付 R2184-A(iii) 的 (VC) 与 $(U)$ 的顶层单点归约，无需 Lipschitz 或参考族；$(L)$ 侧 Jensen 链保留；$(BL)$ 仍 `BLOCKED-BY-OPEN-CONJECTURE(Kahn)` 但只属该路线。'''

LINE_NET = r'''净结论：R2186-A 证 $\tau(A)=k-e(A)$ 与 $f$ 的双侧夹逼、给出 (VC) 的显式充分阈值 $C^\ast(\kappa,c,\pi_k)=\frac{e^2\pi_k(\kappa+\pi_k-\kappa\pi_k)}{c^2\kappa^3(1-\kappa)}$；但 $42$ 个 ER 图上 $n\mathrm{Var}(f)/C^\ast$ 最大 $31.34$、仅 $6/42$ 全层满足，而 (VC) 本身 $35/42$ 成立，故 R2185-A(ii) 的 $(U)$ 侧 Lipschitz 链降为启发式（松弛损失中位 $2.09$、最大 $40.16$，且 $\mathrm{Var}(\pi_{\rm ref}(f))$ 与 $\mathrm{Var}(\pi_{\rm add})$ 无单调关系）。主靶修正为 $\mathrm{Var}_{\mu_k}(\pi_{\rm add})=O(1/n)$，ER 门给 $n\mathrm{Var}(\pi_{\rm add})\le1.011$；$(L)$ 侧 Jensen 链严格，R2182/R2183/R2184 结论不变。'''

LINE_NEXT = r'''下一动作：① 证 $\mathrm{Var}_{\mu_k}(\pi_{\rm add})\le C/n$ 的 concentration（$\pi_{\rm add}$ 的局部依赖结构与 Efron–Stein，避开 $f$ 与 Lipschitz 步），直接交付 (VC) 与 $(U)$ 单点归约；② 用 R2182-A(iii) 的单序列夹逼给累计 slack 的上界（配合 U-2 平方和插值剩余与完整 $(\lambda_i)$ 剖面律）；③ 把 bulk 抑制率 $e^{-0.425n}$（$c=3$）写成可证形态；④ 近侧三证书普适性与 3-连通核；⑤ 弱接触与 M2 的 $(B)$ 侧。文档统计见 §12 末。'''

REVIEW = r'''R2186 弧审稿（增量，针对 R2185-A 主靶的对抗复核）：本弧把"证 $\mathrm{Var}(f)=O(1/n)$"从定性靶变成显式可判定阈值，并以判别性门否决该链，属通过审查后的靶心修正。硬伤：① $C^\ast$ 用逐图实测 $\pi_k$，不是严格常数表，数值门止于 $n\le14$，不能判定 $n\to\infty$；② $n\mathrm{Var}(f)$ 的缓增（$1.71\to2.69$）可能是有限尺寸效应而非 $\log n$ 律，需更大 $n$ 或非枚举估计；③ $\pi_{\rm add}$ 的浓度仍未证，本弧只给数值门 $n\mathrm{Var}(\pi_{\rm add})\le1.011$，其局部依赖结构须显式化；④ 松弛损失均值在 $\mathrm{Var}(g)=0$ 的退化层为 inf，报告取中位数 $2.093$ 与最大值 $40.160$，须声明；⑤ $K_{a,b}$ 的线性增长来自单一稠密族，不能外推 ER；⑥ R2185-A(ii) 的 $(L)$ 侧链仍成立，但 $\mathbb E[\pi_{\rm ref}]$ 只是 annealed 参考量，R2181-A(i) 的 quenched 限制不变。升档路径：直接对 $\pi_{\rm add}=g/(n-k)$ 建 Efron–Stein（交换一个顶点对 $g$ 的影响 $\le2D$、$D$ 为最大度），给 $\mathrm{Var}_{\mu_k}(\pi_{\rm add})=O(D^2/n)$；ER 度截断 $D=O(\log n)$ 给 $O(\log^2 n/n)$，累计仍 $o(n)$。净判断：$(L)$、$(U)$、P1a 仍各自 `OPEN`。

'''

ERRATUM_112 = r'''R2185-A(ii) 的 $(U)$ 侧充分链 → 降为启发式并由 R2186-A 修正靶心：$\mathrm{Var}(\pi_{\rm ref}(f))$ 与 $\mathrm{Var}(\pi_{\rm add})$ 无单调关系（损失因子最小 $0.567<1$），Lipschitz 松弛中位 $2.093$、最大 $40.160$，显式阈值 $C^\ast$ 被实测 $n\mathrm{Var}(f)$ 超过达 $31.34$ 倍；正确浓度对象为 $\mathrm{Var}_{\mu_k}(\pi_{\rm add})=O(1/n)$。$(L)$ 侧 Jensen 链与 R2185-A(i)(iii) 不变。'''

DOMAIN_NOTE = r'''【R2186-A 勘误：本条 (ii) 的 $(U)$ 侧链存在口径跳变——$\mathrm{Var}(\pi_{\rm ref}(f))$ 与 $\mathrm{Var}(\pi_{\rm add})$ 无单调关系，Lipschitz 松弛损失中位 $2.093$、最大 $40.160$，显式阈值 $C^\ast$ 被实测 $n\mathrm{Var}(f)$ 超过达 $31.34$ 倍（$42$ 图仅 $6$ 全层满足），故该 $(U)$ 侧链降为启发式、主靶改为 $\mathrm{Var}_{\mu_k}(\pi_{\rm add})=O(1/n)$；$(L)$ 侧 Jensen 链与 (i)(iii) 不变。】'''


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
    assert max(int(x) for x in re.findall(r'R(\d{4})', s)) == 2185
    os.makedirs(os.path.dirname(BK), exist_ok=True)
    shutil.copy2(P, BK)
    n0, b0, pipes0 = s.count('\n'), len(s.encode('utf-8')), s.count('|')

    anchor = '\n\n## 7 严格上界机器'
    assert s.count(anchor) == 1
    s = s.replace(anchor, '\n' + RBLOCK.strip('\n') + '\n' + anchor, 1)

    s = replace_line(s, '最新 R = R2185-A。', LINE_LATEST, '0.0 latest')
    s = replace_line(s, '净结论：', LINE_NET, '0.0 net')
    s = replace_line(s, '下一动作：', LINE_NEXT, '0.0 next')

    s = replace_once(s, '队首（2026-11-04 第二十三次改写）',
                     '队首（2026-11-04 第二十四次改写）', 'queue tag')
    s = replace_once(s,
                     r'队列：① 证 $\mathrm{Var}_{\mu_k}(f)\le C/n$ 的 concentration（R2185-A(ii)），以同时交付 (VC) 的 $(U)$ bulk 归约与 $(L)$ 的积分方程，$c=6$ 先做 $\theta_{RS}$ 区间算术；',
                     r'队列：① 证 $\mathrm{Var}_{\mu_k}(\pi_{\rm add})\le C/n$ 的 concentration（R2186-A(v)，避开 $f$ 与 Lipschitz 步），直接交付 (VC) 与 $(U)$ 单点归约，$c=6$ 先做 $\theta_{RS}$ 区间算术；',
                     'queue item 1')

    # in-place erratum note at the start of R2185-A(iv)
    s = replace_once(s, '(iv) 状态与限制：R2181-A(i)',
                     DOMAIN_NOTE + ' (iv) 状态与限制：R2181-A(i)', 'R2185 note')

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
    assert s.count('**R2186-A（') == 1 and s.count('最新 R = R2186-A') == 1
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
