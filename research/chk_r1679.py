# -*- coding: utf-8 -*-
import sys
sys.stdout.reconfigure(encoding='utf-8')
raw=open(r'D:/Users/15272/Desktop/AI4MATH/随机图去环数.md','rb').read()
L=raw.split(b'\n')
for i,l in enumerate(L):
    if l.startswith(b'**R1678'): print('R1678 body line',i+1,len(l.decode('utf-8')))
    if l.startswith(b'**R1679'): print('R1679 body line',i+1,len(l.decode('utf-8')))
    if l.startswith('| R1679 | (A4'.encode('utf-8')): print('R1679 ledger line',i+1,len(l.decode('utf-8')),l.count(b'|'))
    if l.startswith('| R1679 | '.encode('utf-8')): print('R1679 appendix line',i+1,len(l.decode('utf-8')),l.count(b'|'))
    if l.startswith('- **剩余硬步**'.encode('utf-8')): print('hardstep line',i+1,len(l.decode('utf-8')))
print('R1679 count',raw.count(b'R1679'))
