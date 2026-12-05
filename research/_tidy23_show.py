
# -*- coding: utf-8 -*-
import io
P='AGENT.md'
L=io.open(P,'r',encoding='utf-8',newline='').read().split(chr(10))
print(L[225][380:])
