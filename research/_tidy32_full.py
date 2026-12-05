
# -*- coding: utf-8 -*-
import io
L=io.open('AGENT.md','r',encoding='utf-8',newline='').read().split(chr(10))
for idx in [10,34,219,221,223,225]:
    print('=== line',idx+1,'len',len(L[idx]))
    print(L[idx])
    print()
