# -*- coding: utf-8 -*-
import io
P='随机图去环数.md'
s=io.open(P,'r',encoding='utf-8',newline='').read()
s=s.replace(chr(96)+'｜'+chr(96),'｜')
io.open(P,'w',encoding='utf-8',newline='').write(s)
L=s.split('\n')
print('lines',len(L),'bytes',len(s.encode()),'bt1264',L[1263].count(chr(96)),'bt1265',L[1264].count(chr(96)))

