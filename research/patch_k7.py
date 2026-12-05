# -*- coding: utf-8 -*-
import sys
sys.stdout.reconfigure(encoding='utf-8')
MD=r'D:/Users/15272/Desktop/AI4MATH/随机图去环数.md'
raw=open(MD,'rb').read()
pairs=[
 ("精确枚举在 $k=3,4,5,6$ 给出",
  "精确枚举在 $k=3,4,5,6,7$ 给出 $(2/9,5/9,2/9)$、$(3/13,7/13,3/13)$、$(4/17,9/17,4/17)$、$(5/21,11/21,5/21)$、$(6/25,13/25,6/25)$（Fraction 逐位相等；$k=7$ 的四个可行型给出 $N_{\mathrm{pf}}=135135/135135/115830/94770$，与因子化式逐位一致）；而用因子化公式对 $k=3$ 至 $60$ 作有理数求和"),
]
# first: append form (replace only the lead phrase, then delete the old duplicate tail)
old_head="精确枚举在 $k=3,4,5,6$ 给出 $(2/9,5/9,2/9)$、$(3/13,7/13,3/13)$、$(4/17,9/17,4/17)$、$(5/21,11/21,5/21)$（Fraction 逐位相等）；而用因子化公式对 $k=3$ 至 $60$ 作有理数求和"
new_head="精确枚举在 $k=3,4,5,6,7$ 给出 $(2/9,5/9,2/9)$、$(3/13,7/13,3/13)$、$(4/17,9/17,4/17)$、$(5/21,11/21,5/21)$、$(6/25,13/25,6/25)$（Fraction 逐位相等；$k=7$ 的四个可行型给出 $N_{\mathrm{pf}}=135135/135135/115830/94770$，与因子化式逐位一致）；而用因子化公式对 $k=3$ 至 $60$ 作有理数求和"
old_vii="$d=3$ 已推到 $k=7$（独立脚本复跑，预测 $N_{\mathrm{pf}}=(135135,135135,115830,94770)$）"
new_vii="$d=3$ 已推到 $k=7$（$1128$ 个型、$765$ 秒，四个可行型的 $N_{\mathrm{pf}}$ 与因子化式逐位一致）"
for o,n,tag in [(old_head,new_head,'iii'),(old_vii,new_vii,'vii')]:
    ob=o.encode('utf-8'); c=raw.count(ob)
    print(tag,'occurrences',c)
    assert c==1,(tag,c)
    raw=raw.replace(ob,n.encode('utf-8'))
open(MD,'wb').write(raw)
print('new bytes',len(raw),'CR',raw.count(b'\r'),'LF',raw.count(b'\n'))
