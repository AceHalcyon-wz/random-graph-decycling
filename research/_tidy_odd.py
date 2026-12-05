
# -*- coding: utf-8 -*-
import io
P='随机图去环数.md'
L=io.open(P,'r',encoding='utf-8',newline='').read().split('\n')
for i,l in enumerate(L):
    if l.count('$')%2==1:
        print('ODD line',i+1,'len',len(l),'dollars',l.count('$'))
        print(repr(l[:400]))
        print(repr(l[-300:]))
