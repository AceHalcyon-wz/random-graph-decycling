# -*- coding: utf-8 -*-
import io, sys
sys.stdout.reconfigure(encoding='utf-8')
p='research/write_r1661.py'
s=io.open(p,encoding='utf-8').read()
s=s.replace("r1661_text.txt","r1662_text.txt").replace("R1660","R1661")
io.open('research/write_r1662.py','w',encoding='utf-8',newline='').write(s)
print('write_r1662.py ready')
