
import sys
sys.stdout.reconfigure(encoding='utf-8')
p='research/gen_r1649.py'
s=open(p,encoding='utf-8').read()
n=s.count(r'\mathrm{simple}|\mathrm{noBB}')
s=s.replace(r'\mathrm{simple}|\mathrm{noBB}',r'\mathrm{simple}\mid\mathrm{noBB}')
open(p,'w',encoding='utf-8').write(s)
print('replaced',n)
