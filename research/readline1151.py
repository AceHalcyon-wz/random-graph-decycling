# -*- coding: utf-8 -*-
import sys
sys.stdout.reconfigure(encoding='utf-8')
b=open('随机图去环数.md','rb').read()
L=b.split(b'\n')
print('N lines',len(L))
for i in (1150,):
    print('---LINE',i+1,'len',len(L[i]),'---')
    print(L[i].decode('utf-8'))
