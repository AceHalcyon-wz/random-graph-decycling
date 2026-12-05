# -*- coding: utf-8 -*-
import sys
sys.stdout.reconfigure(encoding='utf-8')
raw=open('D:/Users/15272/Desktop/AI4MATH/随机图去环数.md','rb').read()
lines=raw.split(b'\n')
for i in (2119,2120,2121,2122,2123):
    s=lines[i].decode('utf-8')
    print(i+1,'|',s[:60].replace('\r','<CR>'),'| pipes',s.count('|'))
