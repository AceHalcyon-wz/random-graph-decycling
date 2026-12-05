# -*- coding: utf-8 -*-
import io, sys
sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding='utf-8', errors='replace')
P = r'D:\Users\15272\Desktop\AI4MATH\随机图去环数.md'
lines = open(P,'rb').read().decode('utf-8').split('\n')
for i in (1060, 1062):
    print(i+1, '...', lines[i][-150:])
print('checks:', 'R1618(iv)' in lines[1060], 'R1618(vi)' in lines[1062])
print('nlines', len(lines), 'bytes', len(open(P,'rb').read()))
