
# -*- coding: utf-8 -*-
import io
P='随机图去环数.md'
L=io.open(P,'r',encoding='utf-8',newline='').read().split('\n')
idx=[i for i,l in enumerate(L) if l.startswith('**审稿结论')]
print('count',len(idx))
for i in idx:
    print(i+1, len(L[i]), L[i][:70])
