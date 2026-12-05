
# -*- coding: utf-8 -*-
import io,os
for p in ['AGENT.md','随机图去环数.md','README.md','research/README.md']:
    b=os.path.getsize(p) if os.path.exists(p) else -1
    print(p, b)
tot=sum(os.path.getsize(p) for p in ['AGENT.md','随机图去环数.md','README.md','research/README.md'] if os.path.exists(p))
print('TOTAL',tot, round(tot/1048576.0,2),'MB')
