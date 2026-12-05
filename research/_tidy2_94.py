
# -*- coding: utf-8 -*-
import io
P='随机图去环数.md'
L=io.open(P,'r',encoding='utf-8',newline='').read().split('\n')
for i in range(1295,1445):
    l=L[i]
    if l.strip()=='' : continue
    print(i+1, len(l), l[:90].replace('\n',' '))
