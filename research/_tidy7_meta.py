
# -*- coding: utf-8 -*-
import io
P='随机图去环数.md'
L=io.open(P,'r',encoding='utf-8',newline='').read().split('\n')
def show(pref,maxl=60):
    a=next(i for i,l in enumerate(L) if l.startswith(pref))
    b=next((i for i,l in enumerate(L) if i>a and (l.startswith('## ') or l.startswith('## 附录'))),len(L))
    print('===',pref,'lines',b-a,'bytes',len('\n'.join(L[a:b]).encode('utf-8')))
    for i in range(a,min(b,a+maxl)):
        print(i+1,len(L[i]),L[i][:120])
show('## 11.')
show('## 附录 E',40)
