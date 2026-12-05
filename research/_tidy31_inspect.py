
# -*- coding: utf-8 -*-
import io
P='AGENT.md'
L=io.open(P,'r',encoding='utf-8',newline='').read().split(chr(10))
print('bytes',len(io.open(P,'rb').read()),'lines',len(L))
for i in [10,34,215,216,217,218,219,220,221,222,223,224,225,226,227,228,229,230,231]:
    if i < len(L): print(i+1,'|',L[i][:300])
print('---449618 occurrences---')
for i,l in enumerate(L):
    if '449618' in l or '0.40 MB' in l or '不设行数' in l: print(i+1,'|',l[:300])
