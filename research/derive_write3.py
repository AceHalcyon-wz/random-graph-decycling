# -*- coding: utf-8 -*-
import io, sys
sys.stdout.reconfigure(encoding='utf-8')
s=io.open('research/write_r1662.py',encoding='utf-8').read()
s=s.replace("r1662_text.txt","r1663_text.txt").replace("R1661","R1662")
io.open('research/write_r1663.py','w',encoding='utf-8',newline='').write(s)
print('write_r1663.py ready')
