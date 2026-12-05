# -*- coding: utf-8 -*-
import re,sys
sys.stdout.reconfigure(encoding='utf-8')
raw=open('D:/Users/15272/Desktop/AI4MATH/随机图去环数.md','rb').read()
txt=raw.decode('utf-8'); L=txt.split('\n')
ids=re.findall(r'^\*\*(R\d+)（',txt,re.M)
print('n',len(ids)); print(ids)
for t in ('R1674','R1675','R1676','R1677','R1678','R1679','R1680'):
    hits=[i+1 for i,l in enumerate(L) if l.startswith('**'+t+'（')]
    print(t,hits)
