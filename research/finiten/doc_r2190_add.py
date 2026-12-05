# -*- coding: utf-8 -*-
"""In-place addendum to R2190-A(iv): determinantal certificate NO-GO and its
shared source with D-367 / R2189 / section 2.6.  No new R block.
"""
import io
import json
import os
import re
import shutil

ROOT = 'd:/Users/15272/Desktop/AI4MATH'
P = os.path.join(ROOT, '随机图去环数.md')
FP = os.path.join(ROOT, 'logs', 'doc_fingerprint.json')
BK = os.path.join(ROOT, 'logs', 'backups', 'decycling_2026-11-05_pre_R2190add.md')

OLD = r'''本条的 $Y_P$ 是该乘子的显式实现.'''
NEW = r'''本条的 $Y_P$ 是该乘子的显式实现.【补充门（行列式证书 no-go）：取 $M=I+tL_H$，$\mathrm{adj}(M)$ 与终端 Schur 补在 $6$ 个具名图（含 $K_5$、$K_{3,3}$、$W_4$ 等 $3$-连通）上满足 Desnanot–Jacobi 恒等式 $7/7$ 精确；但 $T_{\rm c}$ 与 $\mathrm{adj}(M)$ 的 $2\times2$ 主子式、$\det A_{TT}$、以及乘 $D_R^k$（$D_R=\det M_{RR}$、$k=0,1,2$）后均无多项式比例（$0/6$），故"由 $(I+tL)^{-1}$ 正定性直接导出 $T_{\rm c}\succeq0$"判死. 机制与 D-367、R2189-A 的同源核、§2.6 的插值畸变同源：$\mathrm{adj}(M)_{ij}$ 是**带根**森林数而 $Z_P$ **不带根**，差一个 $\prod\vert C\vert$ 的全局分量耦合；升档须先为"带根—不带根"转换找显式证书，或改用全加权森林矩阵.】'''

REVIEW_ADD = r'''【R2190 弧审稿追加（行列式 no-go）：本弧升档路径中"取 R1857-A 的矩阵—森林恒等式作 Putinar 乘子"已按该路径执行并被证伪：$M=I+tL$ 的 adjugate/Schur 补在 $6$ 个具名图上 $0/6$ 给出 $T_{\rm c}$ 的多项式证书，而 Jacobi 恒等式本身 $7/7$ 成立，故失效不在矩阵正定性而在带根与不带根计数的口径差（$\prod\vert C\vert$，与 D-367 同源）。这进一步收紧升档路径：必须显式处理该全局耦合，不能只换矩阵。此外本弧仍只在 $2$-可分族上给出证书，$3$-连通核与 $(U)$ 顶层靶心未动，P1a 未闭合。】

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
    s = replace_once(s, OLD, NEW, 'R2190 iv')
    a12 = '## 12 当前状态、依赖地图与下一步'
    assert s.count(a12) == 1
    s = s.replace(a12, REVIEW_ADD + a12, 1)
    a = s.find('**R2190-A（')
    b = s.find('\n## 7 严格上界机器')
    blk = s[a:b].strip('\n')
    L, B = blk.count('\n') + 1, len((blk + '\n').encode('utf-8'))
    m = re.search(r'（Δ行 \+\d+，ΔB \+\d+）', blk)
    assert m
    s = s[:a] + s[a:b].replace(m.group(0), '（Δ行 +%d，ΔB +%d）' % (L, B), 1) + s[b:]
    s = re.sub(r'本文统计：约 \d+ 行', '本文统计：约 %d 行' % s.count('\n'), s)
    assert s.count('|') == pipes0 and s.count('$') % 2 == 0
    io.open(P, 'w', encoding='utf-8', newline='').write(s)
    chk = io.open(P, encoding='utf-8', newline='').read()
    assert chk == s
    print('OK lines %d->%d (%+d) bytes %d->%d (%+d) R2190 delta (+%d,+%d)'
          % (n0, chk.count('\n'), chk.count('\n') - n0,
             b0, len(chk.encode('utf-8')), len(chk.encode('utf-8')) - b0, L, B))
    print('backup ->', BK)


if __name__ == '__main__':
    main()
