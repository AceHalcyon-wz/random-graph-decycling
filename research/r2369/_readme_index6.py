# -*- coding: utf-8 -*-
import io

ADD = r'''
- `r2369/dc_induction.py` — R2376-A 门：四量（$Z_A,A_e,Z_1,Z_e$）删—缩递推一致性、$M_1/M_2/N_1/N_2$ 的逐系数判定与"好边"计数；含最小否例 $G=\{(0,1),(0,2)\}$（$M_1=N_1=-t$、$\mathrm{TE}=t^2$）。该脚本同时给出 $N_2,M_2$ 的 $2159/2129$ 次零失败证据；$N_2$ 未证，不得当定理引用。
'''

p = 'research/README.md'
s = io.open(p, encoding='utf-8', newline='').read()
io.open(p, 'w', encoding='utf-8', newline='\n').write(s + ADD)
print('appended', len(ADD.encode('utf-8')))
