# -*- coding: utf-8 -*-
import io, os
P='随机图去环数.md'
lines=io.open(P,'r',encoding='utf-8',newline='').read().split('\n')
tabs=[(i+1,l[:80],l.count('\t')) for i,l in enumerate(lines) if '\t' in l]
crs=[(i+1,l[:60]) for i,l in enumerate(lines) if '\r' in l]
print('lines_with_TAB',len(tabs))
for t in tabs[:20]: print(t[0],t[2],repr(t[1]))
print('lines_with_CR',len(crs))
for c in crs[:5]: print(c)
# search for suspicious residue tokens
import re
for pat in ['au b','au\,b','imes','tfrac','eg X','eg Y','eg Q']:
    hits=[(i+1,l[:60]) for i,l in enumerate(lines) if pat in l]
    print(pat,len(hits),hits[:3])

