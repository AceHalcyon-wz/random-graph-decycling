
# -*- coding: utf-8 -*-
import io
P='随机图去环数.md'
L=io.open(P,'r',encoding='utf-8',newline='').read().split('\n')
def subs(sec_pref):
    a=next(i for i,l in enumerate(L) if l.startswith(sec_pref))
    b=next((i for i,l in enumerate(L) if i>a and l.startswith('## ')),len(L))
    hs=[i for i in range(a,b) if L[i].startswith('### ')]
    print('SEC',sec_pref,'lines',b-a)
    for k,i in enumerate(hs):
        e=hs[k+1] if k+1<len(hs) else b
        print('  %6d B %4d L  %s'%(len('\n'.join(L[i:e]).encode('utf-8')),e-i,L[i][:60]))
subs('## 4.')
subs('## 9.')
