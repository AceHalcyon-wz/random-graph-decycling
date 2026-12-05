# -*- coding: utf-8 -*-
import io

ADD = r'''
- `r2369/exchange_map.py` — R2372-A 主门：终端边交换映射 $(F,G)\mapsto(F+h,G-h)$ 的五条约束核验（$466$ 例 $0$ 像违例、$0$ 缺交叉边）与纤维计数（上界 $3$、$291/466$ 例多纤维）；JSON `finiten/r2372_exchange_map.json`。非单射，不得当传输证明引用。
- `r2369/exchange_rules.py` / `exchange_always.py` / `exchange_always2.py` — R2372-A(iii)(v) 的对照：三档选边规则纤维统计相同（碰撞与规则无关）；"总是交换"变体会破坏像集约束（$84$–$5408$ 例违例，取决于候选集），故 $h$ 必须取在 $u$–$w$ 路径上并避开合并 $u$／$v$ 分量；该变体作废，不得复活。
'''

p = 'research/README.md'
s = io.open(p, encoding='utf-8', newline='').read()
io.open(p, 'w', encoding='utf-8', newline='\n').write(s + ADD)
print('appended', len(ADD.encode('utf-8')))
