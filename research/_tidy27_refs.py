
# -*- coding: utf-8 -*-
import io
L=io.open('随机图去环数.md','r',encoding='utf-8',newline='').read().split(chr(10))
for pat in ['A.5','分区索引','GAP-60 进展登记','简述表','审稿结论（R']:
    print('==',pat)
    for i,l in enumerate(L):
        if pat in l: print(' ',i+1,'|',l[:200])
