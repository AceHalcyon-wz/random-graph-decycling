# -*- coding: utf-8 -*-
import sys, re
sys.stdout.reconfigure(encoding='utf-8')
src=open('research/verify_r1664.py',encoding='utf-8').read()
out=src.replace('1664','1665')
open('research/verify_r1665.py','w',encoding='utf-8',newline='').write(out)
print(out)
