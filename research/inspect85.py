# -*- coding: utf-8 -*-
import io, sys
sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding='utf-8', errors='replace')
P = r'D:\Users\15272\Desktop\AI4MATH\随机图去环数.md'
import os
print('size', os.path.getsize(P), 'mtime', os.path.getmtime(P))
lines = open(P, encoding='utf-8').read().split('\n')
print('nlines', len(lines))
for i in range(1055, 1068):
    print(i+1, len(lines[i]), lines[i][:60])
print('---- R806-A hits')
for i,l in enumerate(lines):
    if 'R806-A' in l or 'R806' in l: print(i+1, len(l), l[:50])
