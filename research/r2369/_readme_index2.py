# -*- coding: utf-8 -*-
import io

ADD = r'''
- `r2369/two_copy_decomp.py` — R2370-A 门：Kahn 间隙分解 $Z_AZ_B-Z_1Z=(Z_AZ_B-C)-R$（$C$ 并集成林、$R$ 环化残余）与 $Z_1Z=C+R$ 的逐系数核对；JSON `finiten/r2370_two_copy_injection.json`。注入引理只覆盖 $t\ge1$，不得外推。
- `r2369/per_edge_gap.py` — R2371-A 门：$\Phi'(t)=\sum_e\partial_e\Phi(t)$ 的精确核对与逐边非负扫描（$142$ 图/$767$ 边，$t=k/6$ 网格）；JSON `finiten/r2371_per_edge_gap.json`。网格判据不等于符号证明，不得当 `PROVED` 引用。
- 口径禁令（R2371-A）：逐边判据 $\partial_e\Phi\ge0$ 只在均匀边权定义；终端—终端边须用收缩形 $Z_{u\nsim v}(G)Z_{z\nsim w}(G/uv)\ge Z_1(G)Z(G/uv)$，不得把"收缩后图"的类概率与"原图"的类概率混写。
'''

p = 'research/README.md'
s = io.open(p, encoding='utf-8', newline='').read()
io.open(p, 'w', encoding='utf-8', newline='\n').write(s + ADD)
print('appended', len(ADD.encode('utf-8')))
