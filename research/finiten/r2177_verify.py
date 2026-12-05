# -*- coding: utf-8 -*-
"""Verify placement/structure after the R2177 wrap-up write."""
import io

P = 'd:/Users/15272/Desktop/AI4MATH/随机图去环数.md'
s = io.open(P, encoding='utf-8', newline='').read()

i0 = s.find('### 0.0 当前前线')
i1 = s.find('### 0.1 对象')
print('--- 0.0 block (%d lines) ---' % s[i0:i1].count('\n'))
print(s[i0:i1])
print('--- end of 5.18 / start of 6 ---')
j = s.find('（Δ行 $+21$，ΔB $+2103$）')
k = s.find('## 6 严格下界机器')
print(repr(s[j:k]))
print('--- order check ---')
for tag in ('R2173-A（$(L)$', 'R2174-A（2-和类律', 'R2175-A（P1a', 'R2176-A（可加性', 'R2177-A（'):
    print(tag, s.find(tag))
print('anchor6', s.find('\n## 6 严格下界机器\n'), 'anchor7', s.find('\n## 7 严格上界机器\n'))
print('--- delta lines ---')
for d in ('（Δ行 $+22$，ΔB $+3267$）', '（Δ行 $+21$，ΔB $+2103$）',
          '（Δ行 $+21$，ΔB $+2658$）', '（Δ行 $+21$，ΔB $+2207$）', '（Δ行 $+21$，ΔB $+1315$）'):
    print(d, s.count(d))
print('--- tail region before ## 7 ---')
k7 = s.find('\n## 7 严格上界机器\n')
print(repr(s[k7 - 260:k7 + 30]))
print('--- D-365 ---')
i365 = s.find('D-365（R2177-A）')
print(repr(s[i365 - 120:i365 + 220]))
print('counts: lines', s.count('\n'), 'bytes', len(s), 'pipes', s.count('|'), 'dollar_even', s.count('$') % 2 == 0)
