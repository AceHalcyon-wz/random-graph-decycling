# -*- coding: utf-8 -*-
import io

ADD = r'''
- `r2369/chain_leave_z1b.py` — R2374-A 主门：链搬移传输（自 $w$ 端吞并跨分量边、吞并 $u$／$v$ 分量即停、$e$ 不动）的六条约束逐对核验（$466$ 例零失败零停滞）、像越出 $Z_1$ 的核验与纤维计数（上界 $2$、多纤维 $38/466$）。`chain_leave_z1.py` 为其有缺陷的前版（分量判定写错，$39524$ 次退化回退），已作废，不得引用。
'''

p = 'research/README.md'
s = io.open(p, encoding='utf-8', newline='').read()
io.open(p, 'w', encoding='utf-8', newline='\n').write(s + ADD)
print('appended', len(ADD.encode('utf-8')))
