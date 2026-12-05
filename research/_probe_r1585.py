
# -*- coding: utf-8 -*-
import io
L=io.open('随机图去环数.md','r',encoding='utf-8',newline='').read().split('\n')
for i,l in enumerate(L):
    if 'R1582-A' in l or 'R1585' in l:
        print(i+1, repr(l[:90]))
