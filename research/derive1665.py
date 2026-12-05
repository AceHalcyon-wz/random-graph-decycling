# -*- coding: utf-8 -*-
import sys
sys.stdout.reconfigure(encoding='utf-8')
src=open('research/write_r1664.py',encoding='utf-8').read()
out=src.replace('r1664_text.txt','r1665_text.txt').replace('R1663','R1664')
open('research/write_r1665.py','w',encoding='utf-8',newline='').write(out)
print('wrote', len(out))
for ln in out.split('\n'):
    if 'find(' in ln or 'TXT=' in ln: print('  ',ln)
