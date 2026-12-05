
# -*- coding: utf-8 -*-
import io
P='随机图去环数.md'
L=io.open(P,'r',encoding='utf-8',newline='').read().split('\n')
for i in range(1364,1395):
    print('@@',i+1,'|',L[i])
    print()
