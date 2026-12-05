# -*- coding: utf-8 -*-
"""Append the R2189 rho-shape gate as one in-place note inside R2188-A(iii)
(no new R block), update the gate line, stats, fingerprint, memory.
"""
import io
import json
import os
import re
import shutil

ROOT = 'd:/Users/15272/Desktop/AI4MATH'
P = os.path.join(ROOT, '随机图去环数.md')
FP = os.path.join(ROOT, 'logs', 'doc_fingerprint.json')
BK = os.path.join(ROOT, 'logs', 'backups', 'decycling_2026-11-04_pre_R2189note.md')

OLD_TAIL = r'''且随 $c$ 单调增、不随 $n$ 消.'''
NEW_TAIL = r'''且随 $c$ 单调增、不随 $n$ 消。【R2189 补充门：$\rho$ 的 $\kappa\log(c\kappa)$ 型闭式拟合在 $405$ 个精确层点上逐 $c$ 的 $R^2\le0.893$、合并 $R^2=0.795$、rms $0.099$，故 $\rho$ 无简单闭式，须走 pf 集度剖面 LDP；拟合标 `CONJECTURAL`，不进证明链。】'''

OLD_GATE = r'''门：`research/finiten/r2188_target.py`、`r2188b_split.py`；JSON `decycling_results/finiten/r2188*.json`；日志 `logs/r2188*.log`。'''
NEW_GATE = r'''门：`research/finiten/r2188_target.py`、`r2188b_split.py`、`r2189_rho_shape.py`；JSON `decycling_results/finiten/r2188*.json`、`r2189_rho_shape.json`；日志 `logs/r2188*.log`、`logs/r2189*.log`。'''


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

    s = replace_once(s, OLD_TAIL, NEW_TAIL, 'R2188 iii tail')
    s = replace_once(s, OLD_GATE, NEW_GATE, 'R2188 gate')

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
    io.open(P, 'w', encoding='utf-8', newline='').write(s)
    chk = io.open(P, encoding='utf-8', newline='').read()
    assert chk == s
    print('OK lines %d->%d (%+d) | bytes %d->%d (%+d) | R2188 delta (+%d,+%d)'
          % (n0, chk.count('\n'), chk.count('\n') - n0,
             b0, len(chk.encode('utf-8')), len(chk.encode('utf-8')) - b0, L, B))
    print('backup ->', BK)


if __name__ == '__main__':
    main()
