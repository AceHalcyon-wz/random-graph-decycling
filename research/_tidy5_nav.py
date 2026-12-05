
# -*- coding: utf-8 -*-
import io
P='随机图去环数.md'
L=io.open(P,'r',encoding='utf-8',newline='').read().split('\n')
def show(pref,limit=40):
    hits=[i for i,l in enumerate(L) if l.startswith(pref)]
    for i in hits[:3]:
        print('---',i+1,pref)
        for j in range(i,min(i+limit,len(L))):
            print(j+1,len(L[j]),L[j][:110])
show('### A.5')
print()
show('## 附录 F',40)
print()
show('## 附录 G',40)
print()
show('## 附录 H',30)
