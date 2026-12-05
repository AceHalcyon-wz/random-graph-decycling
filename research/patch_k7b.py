# -*- coding: utf-8 -*-
import sys
sys.stdout.reconfigure(encoding='utf-8')
MD=r'D:/Users/15272/Desktop/AI4MATH/随机图去环数.md'
raw=open(MD,'rb').read()
old="$d=4$ 到 $k=6$ 仅 $75$ 秒，$k=7$ 约需 $40$ 分钟、$k=8$ 不可行"
new="$d=4$ 到 $k=6$ 仅 $75$ 秒（$k=7$ 需 $135135$ 个配对乘数千个型，约一小时以上，$k=8$ 不可行；$d=3$ 的耗时从 $k=6$ 的 $15$ 秒涨到 $k=7$ 的 $765$ 秒，约 $50$ 倍/阶，与组合规模一致）"
ob=old.encode('utf-8'); print('occ',raw.count(ob)); assert raw.count(ob)==1
raw=raw.replace(ob,new.encode('utf-8'))
open(MD,'wb').write(raw)
print('bytes',len(raw),'CR',raw.count(b'\r'),'LF',raw.count(b'\n'))
