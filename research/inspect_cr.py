# -*- coding: utf-8 -*-
import io, sys, re
sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding='utf-8', errors='replace')
P = r'D:\Users\15272\Desktop\AI4MATH\随机图去环数.md'
b = open(P,'rb').read()
print('bytes', len(b), 'LF', b.count(b'\n'), 'CR', b.count(b'\r'))
# positions of CR
pos = [i for i,c in enumerate(b) if c == 13]
print('nCR', len(pos))
# context of first 10 CRs
for i in pos[:10]:
    print(i, repr(b[max(0,i-30):i+10]))
# find R806-A offset
j = b.find('R806-A'.encode())
print('R806-A byteoff', j, 'LF before', b[:j].count(b'\n'), 'CR before', b[:j].count(b'\r'))
