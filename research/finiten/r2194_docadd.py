# -*- coding: utf-8 -*-
"""Append the packing-chain gate as an in-place note inside R2189-A(iii);
update the gate line, stats and fingerprint.  No new R block.
"""
import io
import json
import os
import re
import shutil

ROOT = 'd:/Users/15272/Desktop/AI4MATH'
P = os.path.join(ROOT, '随机图去环数.md')
FP = os.path.join(ROOT, 'logs', 'doc_fingerprint.json')
BK = os.path.join(ROOT, 'logs', 'backups', 'decycling_2026-11-05_pre_R2194note.md')

OLD_TAIL = r'''用户提示的"不同路线障碍同源"由此落到可计算的 $s_{\min}$ 上.'''
NEW_TAIL = r'''用户提示的"不同路线障碍同源"由此落到可计算的 $s_{\min}$ 上.【补充门：$485$ 个含电路的精确图上 $n-\mathrm{LP}^\ast\le n/s_{\min}$ 与 $\nu_2\le n/s_{\min}$ 各 $485/485$ 成立，$\nu_2$ 为最大顶点不交电路数；三者 $n-\mathrm{LP}^\ast$、$\nu_2$、$n/s_{\min}$ 的均值 $1.070/1.031/1.290$ 同量级，而 $n-\mathrm{LP}^\ast\le\nu_2$ 为 $444/485$（分数覆盖可超整数 packing），共同给出同源核的定量门。】'''

OLD_GATE = r'''JSON `decycling_results/finiten/r219{0,1,2,3}*.json`；日志 `logs/r219*.log`。'''
NEW_GATE = r'''JSON `decycling_results/finiten/r219{0,1,2,3,4}*.json`；日志 `logs/r219*.log`。'''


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
    s = replace_once(s, OLD_TAIL, NEW_TAIL, 'R2189 iii')
    s = replace_once(s, OLD_GATE, NEW_GATE, 'R2189 gate')
    a = s.find('**R2189-A（')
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
    print('OK lines %d->%d (%+d) bytes %d->%d (%+d) R2189 delta (+%d,+%d)'
          % (n0, chk.count('\n'), chk.count('\n') - n0,
             b0, len(chk.encode('utf-8')), len(chk.encode('utf-8')) - b0, L, B))
    print('backup ->', BK)


if __name__ == '__main__':
    main()
