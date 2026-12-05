# -*- coding: utf-8 -*-
"""Round: append R2162-A (theta five-cell Hall gate), update §0.0."""
import io, shutil

P = 'd:/Users/15272/Desktop/AI4MATH/随机图去环数.md'
s = io.open(P, encoding='utf-8', newline='').read()
n0 = len(s.encode('utf-8')); l0 = s.count('\n')
shutil.copy2(P, 'd:/Users/15272/Desktop/AI4MATH/logs/backups/decycling_2026-11-02_pre_R2162.md')

ANCHOR6 = '\n## 6 严格下界机器\n'
assert s.count(ANCHOR6) == 1
R = r'''
R2162-A（$\theta$ 族五格桶级 Hall 的宽度门；COMPUTATIONALLY_VERIFIED）：对 $\Theta(a,b,c)$（终端 $\alpha=\beta=\gamma=1$）逐桶跑五格族合法搬移 Hall（R2136-C 口径）。六组参数 $(2,2,2),(2,2,3),(2,3,3),(2,3,4),(3,3,3),(3,3,4)$：桶数 $612/1\,964/6\,195/18\,958/19\,136/58\,069$；坏对 $(1,5)$ 计 $224/960/4\,032/16\,224/16\,416/65\,664$；含坏桶 $147/492/1\,566/4\,580/4\,646/13\,266$。宽 $2$ 的桶级 Hall 六组全过（$0$ 失败桶）；宽 $1$ 在 $2/11/38/130/152/474$ 个坏桶上失败。故 $\theta$ 族在全部已测参数上具宽 $2$ 注入证书，与 R2136-C 的五图电池同型；一般 $(a,b,c)$ 的纸面 Hall 仍 OPEN。诚实项：宽度门是充分证书，失败不断言 $T_{\rm c}$ 为假（D-348）；参数只到 $3,3,4$。脚本 `research/finiten/r2136_hall.py` 加 `r2155_theta.py`（本门直接调用）。与旧结论关系：R2126-A/R2127-A 的 $\theta$ 固定参数零负读数由此获得逐桶证书口径。（Δ行 $+5$，ΔB $+1\,700$）

'''
s = s.replace(ANCHOR6, R + ANCHOR6, 1)

old = '最新 R = R2161-A。'
assert s.count(old) == 1
s = s.replace(old, '最新 R = R2162-A。', 1)

assert '\r' not in s and '\t' not in s
io.open(P, 'w', encoding='utf-8', newline='\n').write(s)
n1 = len(s.encode('utf-8')); l1 = s.count('\n')
print('bytes %+d lines %+d pipes %d dollars_even %s' % (n1 - n0, l1 - l0, s.count('|'), s.count('$') % 2 == 0))
