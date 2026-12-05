# -*- coding: utf-8 -*-
import io

ADD = r'''
- `r2369/absorption.py` — R2378-A 门：删—缩归纳的吸收判据（$\mathrm{TE}(G-f)+tM_1\ge0$ 且 $M_2\ge0$）逐图逐边判定；$484$ 图中 $179$ 图无解，另有分 $n$ 受阻率统计（$21/27\to0/7$）。该判据失败即逐边归纳封口的证据；不得据此宣称 $N_2$ 已证。
'''

p = 'research/README.md'
s = io.open(p, encoding='utf-8', newline='').read()
io.open(p, 'w', encoding='utf-8', newline='\n').write(s + ADD)
print('appended', len(ADD.encode('utf-8')))
