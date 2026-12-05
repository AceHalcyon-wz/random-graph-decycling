# -*- coding: utf-8 -*-
import io,sys
sys.stdout.reconfigure(encoding='utf-8')
p='research/gen_r1677.py'
s=open(p,encoding='utf-8').read()
s=s.replace(r'$|t^*|',r'$\lvert t^*\rvert').replace(r'$|t|',r'$\lvert t\rvert')
open(p,'w',encoding='utf-8',newline='').write(s)
print('patched',s.count(r'\lvert'))
