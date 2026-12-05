# -*- coding: utf-8 -*-
import io, sys
sys.stdout.reconfigure(encoding='utf-8')
p='research/gen_r1663.py'
s=io.open(p,encoding='utf-8').read()
s=s.replace('assert "@" not in txt', 'assert all("@" not in b for b in blocks)')
io.open(p,'w',encoding='utf-8',newline='').write(s)
print('patched')
