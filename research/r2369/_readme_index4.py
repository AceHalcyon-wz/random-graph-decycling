# -*- coding: utf-8 -*-
import io

ADD = r'''
- `r2369/exchange_leave_z1.py` — R2373-A 门：forced 硬对计数（$3852$，每个合法 $h$ 都使 $F+h\in Z_1$）与"优先离开 $Z_1$"规则的纤维对照（统计不变）；JSON 复用 `finiten/r2372_exchange_map.json`。该脚本同时给出 no-go 见证（$G=\{(0,1),(0,3),(2,3)\}$、$F=\varnothing$），不得删除该实例。
'''

p = 'research/README.md'
s = io.open(p, encoding='utf-8', newline='').read()
io.open(p, 'w', encoding='utf-8', newline='\n').write(s + ADD)
print('appended', len(ADD.encode('utf-8')))
