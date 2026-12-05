# -*- coding: utf-8 -*-
import io, sys
sys.stdout.reconfigure(encoding='utf-8')
p='research/gen_r1662.py'
s=io.open(p,encoding='utf-8').read()
BT=chr(96)
old1=BT+'COMPUTATIONALLY_VERIFIED'+BT+' | research/r1839_final.py research/r1840_abstruct.py research/r1842_highd_run.py research/r1843_abconv.py |'
new1=BT+'COMPUTATIONALLY_VERIFIED'+BT+' \uff5c research/r1839_final.py\u3001r1840_abstruct.py\u3001r1842_highd_run.py\u3001r1843_abconv.py |'
assert old1 in s, 'ledger pattern missing'
s=s.replace(old1,new1)
old2='research/r1839_final.py research/r1835_brute.py research/r1836_Uexact.py'
new2='research/r1839_final.py\u3001r1835_brute.py\u3001r1836_Uexact.py'
assert old2 in s, 'appendix pattern missing'
s=s.replace(old2,new2)
io.open(p,'w',encoding='utf-8',newline='').write(s)
print('patched')
