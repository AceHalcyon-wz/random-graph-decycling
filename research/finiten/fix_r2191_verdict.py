# -*- coding: utf-8 -*-
"""Repair the R2191 review-verdict paragraph corrupted by shell backtick
substitution in an inline python -c call.  Only that paragraph is replaced.
"""
import io
import os
import re

P = 'd:/Users/15272/Desktop/AI4MATH/随机图去环数.md'
GOOD = ('【R2191 弧裁决追加（对抗审查通过）：审稿要求的"证或判死"已执行——$n=3..6$ 全标号图精确枚举给 $c=3$ 的 '
        '$\\max_k\\frac1n\\log\\mathbb E[N_k^2]/(\\mathbb E N_k)^2\\to\\approx0.22>0$，故 ZCS 的退火 Markov '
        '条件判死（未条件化二阶矩，重叠谱翼未被等大小约束消除），PCR 增益不足抵消. 本弧的净结论收缩为：'
        '定理 A/B/C、零点表征、幂平均层级、辐角原理是 `PROVED` 的新工具；算法 ZCS 的退火执行版 `FALSE`；'
        '$(L)$、$(U)$、P1a 未闭合. 改进以通过本裁决为准，不以数值吻合为准.】')

s = io.open(P, encoding='utf-8', newline='').read()
a = s.find('【R2191 弧裁决追加')
assert a > 0
b = s.find('\n\n## 12 当前状态', a)
assert b > a
old = s[a:b]
assert '证或判死' in old and 'PROVED' not in old, 'unexpected paragraph state'
s = s[:a] + GOOD + s[b:]
# recompute the R2191 block delta/statistics
r0 = s.find('**R2191-A（')
r1 = s.find('\n## 7 严格上界机器')
blk = s[r0:r1].strip('\n')
L, B = blk.count('\n') + 1, len((blk + '\n').encode('utf-8'))
m = re.search(r'（Δ行 \+\d+，ΔB \+\d+）', blk)
assert m
s = s[:r0] + s[r0:r1].replace(m.group(0), '（Δ行 +%d，ΔB +%d）' % (L, B), 1) + s[r1:]
s = re.sub(r'本文统计：约 \d+ 行', '本文统计：约 %d 行' % s.count('\n'), s)
assert s.count('|') == 20 and s.count('$') % 2 == 0 and '\r' not in s and '\t' not in s
io.open(P, 'w', encoding='utf-8', newline='').write(s)
chk = io.open(P, encoding='utf-8', newline='').read()
assert chk == s and '`PROVED`' in chk and '`FALSE`' in chk
print('repaired: lines %d bytes %d R2191 delta (+%d,+%d)'
      % (chk.count('\n'), len(chk.encode('utf-8')), L, B))
