# -*- coding: utf-8 -*-
"""Self-audit correction of R2188-A: R2 is NOT an out-neighbour targeting rate.
Both weights count different orientation objects; the naive -kappa log kappa
ansatz has no derivation.  Correct the wording in place, log D-368.
"""
import io
import json
import os
import re
import shutil

ROOT = 'd:/Users/15272/Desktop/AI4MATH'
P = os.path.join(ROOT, '随机图去环数.md')
FP = os.path.join(ROOT, 'logs', 'doc_fingerprint.json')
BK = os.path.join(ROOT, 'logs', 'backups', 'decycling_2026-11-04_pre_R2188fix.md')

OLD_A = r'''$R_1$ 是 size-biased $k$-集非伪森林的率、$R_2$ 是出边目标定位率、$s$ 是分量可加的定向熵.'''
NEW_A = r'''$R_1$ 是 size-biased $k$-集非伪森林的率、$R_2$ 是**两种定向权重的率差**（分子每点选一条任意邻点出边、分母把全部 A 内边定向使每点出度 $\le1$，见 D-368）、$s$ 是分量可加的定向熵.'''

OLD_B = r'''朴素"出边目标在 A 内概率 $\approx\kappa$"只对 $c=3$ 成立；$c\ge4$ 的 $\rho(c,\kappa)>0$ 是**伪森林集的度亏量率**（pf 集顶点度偏低、出边更易指向 A 外），故仅用度序列对称函数不足以闭合 (i)，必须给 pf 集度剖面的大偏差率 $\rho$ 与定向熵 $s$ 的显式式；'''
NEW_B = r'''朴素 $-\kappa\log\kappa$ 只是无推导的启发式，实测仅 $c=3$ 近似成立；$c\ge4$ 的 $\rho(c,\kappa)>0$ 是两种定向权重在 pf 集上的耦合率（D-368：两权重计数对象不同，$-\kappa\log\kappa$ 无双射依据），故仅用度序列对称函数不足以闭合 (i)，必须给 $\rho$ 与定向熵 $s$ 的大偏差显式式；'''

OLD_C = r'''② $\rho(c,\kappa)>0$ 的机制（pf 集度亏量）只有定性解释，未给 LDP；'''
NEW_C = r'''② $\rho(c,\kappa)>0$ 的两种定向权重耦合只有数值门，无双射或 LDP 依据（D-368）；'''

ERRATUM_112 = r'''R2188-A(i)(iv) 的「$R_2$ 是出边目标定位率 / $\rho$ 是 pf 集度亏量率」 → D-368 判为口径错误并就地更正：$\prod_{v\in A}d_v$ 计数「每点选一条任意邻点出边」而 $w(A)$ 计数「把 A 内全部边定向使每点出度 $\le1$」，两者对象不同，$-\kappa\log\kappa$ 无双射依据；$R_2$ 只是两种定向权重的率差、$\rho$ 为其耦合率。恒等式链、$\Phi_{\rm deg}$ 的 inf 鞍点、两率数值门与新规范形不变；朴素 $-\kappa\log\kappa$ 降级为启发式。'''

REVIEW_ADD = r'''【R2188 弧审稿追加（D-368）：最重的硬伤是 (i) 把 $R_2$ 误释为"出边目标定位率"——两种定向权重计数对象不同，不存在把 $\prod d_v$ 与 $w(A)$ 用 $\kappa^{\vert A\vert}$ 联系的双射，故 $-\kappa\log\kappa$ 是拟合而非推导；$\rho(c,\kappa)$ 应重新定位为"两种定向权重在 pf 集上的耦合率"，其 LDP 是真正的待解对象。恒等式链本身仍精确，$\Phi_{\rm deg}$ 与主方程不变，但 (iv) 的 no-go 相应改写。改进以通过本审查为准，不以数值吻合为准。】

'''


def replace_once(s, old, new, tag):
    assert s.count(old) == 1, '%s count=%d' % (tag, s.count(old))
    return s.replace(old, new, 1)


def main():
    cur = json.loads(io.open(FP, encoding='utf-8').read())
    s = io.open(P, encoding='utf-8', newline='').read()
    assert cur['lines'] == s.count('\n') and cur['bytes'] == len(s.encode('utf-8'))
    os.makedirs(os.path.dirname(BK), exist_ok=True)
    shutil.copy2(P, BK)
    n0, b0, pipes0 = s.count('\n'), len(s.encode('utf-8')), s.count('|')

    s = replace_once(s, OLD_A, NEW_A, 'R2188 i')
    s = replace_once(s, OLD_B, NEW_B, 'R2188 iv')
    s = replace_once(s, OLD_C, NEW_C, 'R2188 review ii')

    a113 = '\n\n### 11.3 口径与实现踩坑'
    assert s.count(a113) == 1
    s = s.replace(a113, '\n\n' + ERRATUM_112 + a113, 1)
    a12 = '## 12 当前状态、依赖地图与下一步'
    assert s.count(a12) == 1
    s = s.replace(a12, REVIEW_ADD + a12, 1)

    a = s.find('**R2188-A（')
    b = s.find('\n## 7 严格上界机器')
    blk = s[a:b].strip('\n')
    L, B = blk.count('\n') + 1, len((blk + '\n').encode('utf-8'))
    m = re.search(r'（Δ行 \+\d+，ΔB \+\d+）', blk)
    assert m
    s = s[:a] + s[a:b].replace(m.group(0), '（Δ行 +%d，ΔB +%d）' % (L, B), 1) + s[b:]
    s = re.sub(r'本文统计：约 \d+ 行', '本文统计：约 %d 行' % s.count('\n'), s)

    assert s.count('|') == pipes0 and s.count('$') % 2 == 0
    assert '\r' not in s and '\t' not in s
    assert s.count('D-368') >= 4
    io.open(P, 'w', encoding='utf-8', newline='').write(s)
    chk = io.open(P, encoding='utf-8', newline='').read()
    assert chk == s
    print('OK lines %d->%d (%+d) | bytes %d->%d (%+d) | R2188 delta (+%d,+%d) | dollars_even=%s'
          % (n0, chk.count('\n'), chk.count('\n') - n0,
             b0, len(chk.encode('utf-8')), len(chk.encode('utf-8')) - b0,
             L, B, chk.count('$') % 2 == 0))
    print('backup ->', BK)


if __name__ == '__main__':
    main()
