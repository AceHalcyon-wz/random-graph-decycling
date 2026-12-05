
import sys
sys.stdout.reconfigure(encoding='utf-8')
p='research/gen_r1651.py'; s=open(p,encoding='utf-8').read()
a='简单化对二阶矩只是常数因子 | 两条引理'
n=s.count(a); s=s.replace(a,'简单化对二阶矩只是常数因子：两条引理')
open(p,'w',encoding='utf-8').write(s); print('replaced',n)
