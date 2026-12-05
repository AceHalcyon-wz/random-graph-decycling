# -*- coding: utf-8 -*-
"""Locate R2173-A / R2175-A / R2176-A block boundaries and the new anchor."""
import io

P = 'd:/Users/15272/Desktop/AI4MATH/随机图去环数.md'
s = io.open(P, encoding='utf-8', newline='').read()

for tag in ('R2173-A', 'R2174-A', 'R2175-A', 'R2176-A'):
    print('===', tag)
    i = -1
    while True:
        i = s.find(tag, i + 1)
        if i < 0:
            break
        print('  idx', i, 'line', s[:i].count('\n') + 1)
        print('   ctx:', repr(s[max(0, i - 70):i + 45]))
print('=== anchors')
for a in ('\n## 6 严格下界机器\n', '\n## 7 严格上界机器\n'):
    print(repr(a), s.find(a), 'count', s.count(a), 'line', s[:s.find(a)].count('\n') + 1)
for d in ('（Δ行 $+22$，ΔB $+3267$）', '（Δ行 $+21$，ΔB $+2658$）', '（Δ行 $+21$，ΔB $+2207$）'):
    print(repr(d), s.find(d), 'count', s.count(d))
