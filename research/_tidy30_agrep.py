
# -*- coding: utf-8 -*-
import io
P='AGENT.md'
L=io.open(P,'r',encoding='utf-8',newline='').read().split(chr(10))
for pat in ['行数','字节','台账','附录 A','§6.4','简洁']:
    print('==',pat)
    for i,l in enumerate(L):
        if pat in l and (i<60 or '6.4' in l or '台账' in l):
            print(' ',i+1,'|',l[:240])
