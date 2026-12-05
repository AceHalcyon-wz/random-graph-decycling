
# -*- coding: utf-8 -*-
import io
lines=io.open('随机图去环数.md','r',encoding='utf-8',newline='').read().split('\n')
def show(prefix):
    hits=[i for i,l in enumerate(lines) if l.startswith(prefix)]
    print(prefix,'->',[h+1 for h in hits])
for p in ['| R1574-A |','| R1574-B |','| R1574-C |','| **H-bp** |','| D-253 |','| D-254 |','| $(L)$ 计数与塌缩 |','| 补偿不等式（含 $\\Delta$ 侧） |','| **R1574-A','| **GAP-60**']:
    show(p)
print('--- GAP60 tail:', lines[[i for i,l in enumerate(lines) if l.startswith('| **GAP-60**')][0]][-260:])
print('--- ledger:', lines[[i for i,l in enumerate(lines) if l.startswith('| R1574-B |')][0]][:120])
print('--- idx 1876:', lines[[i for i,l in enumerate(lines) if 'R1531' in l][0]][:200])
