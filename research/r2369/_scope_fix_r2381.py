# -*- coding: utf-8 -*-
import io
import shutil

DOC = r'd:/Users/15272/Desktop/AI4MATH/随机图去环数.md'
A = '### 11.3 口径与实现踩坑（D 表精简）'
ADD = r'''口径约束（R2381-A 补充）：R2381-A 的升档路径中"$v$ 无边"只能理解为"删除 $uv$ 与 $vw$ 之后的 $v$"；若 $v$ 另有邻边，$\Phi$ 仍依赖那些边（$K_4$ 上 $\partial_{(1,3)}\Phi=2t(2t+1)^2$、$\partial_{(0,3)}\Phi=t(16t^2+13t+3)$），故不得把 $\Phi$ 直接化为 $Z\cdot Z_{u\sim w}$；该式只在 $v$ 的全部邻边被删除后成立，此时 $\Phi=Z(G-v)\cdot Z_{u\sim w}(G-v)$。

'''

raw = io.open(DOC, encoding='utf-8', newline='').read()
shutil.copy2(DOC, r'd:/Users/15272/Desktop/AI4MATH/logs/backups/decycling_2026-11-08_r2381b.md')
j = raw.index(A)
out = raw[:j] + ADD + raw[j:]
assert out.count(A) == 1
assert out.count('|') == raw.count('|')
io.open(DOC, 'w', encoding='utf-8', newline='\n').write(out)
print('ok', len(out.encode('utf-8')) - len(raw.encode('utf-8')))
