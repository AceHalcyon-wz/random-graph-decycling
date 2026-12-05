# -*- coding: utf-8 -*-
import sys
sys.stdout.reconfigure(encoding='utf-8')
raw=open('D:/Users/15272/Desktop/AI4MATH/随机图去环数.md','rb').read()
lines=raw.split(b'\n')
for i in (1159,1160,2124,2125,1062):
    s=lines[i].decode('utf-8')
    print(i+1,'len',len(s),'head:',s[:80].replace('\r','<CR>'))
print('L2126 pipes',lines[2125].decode('utf-8').count('|'),'R1663 in it:', 'R1663' in lines[2125].decode('utf-8'))
