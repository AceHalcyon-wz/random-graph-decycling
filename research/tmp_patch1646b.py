
import sys
sys.stdout.reconfigure(encoding='utf-8')
p='research/gen_r1646.py'
s=open(p,encoding='utf-8').read()
print('count 0.0195:',s.count('0.0195'))
s=s.replace('0.0195','0.0190')
open(p,'w',encoding='utf-8',newline='').write(s)
print('patched')
