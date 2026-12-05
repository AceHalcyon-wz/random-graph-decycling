
import sys
sys.stdout.reconfigure(encoding='utf-8')
p='research/gen_r1650.py'
s=open(p,encoding='utf-8').read()
reps=[(r'\{B:|B|=m,e(B)=0\}', r'\{B:\lvert B\rvert=m,e(B)=0\}'),
      (r"t=|B\cap B'|", r"t=\lvert B\cap B'\rvert"),
      (r'|{\rm block}_i|', r'\lvert{\rm block}_i\rvert')]
for a,b in reps:
    n=s.count(a); s=s.replace(a,b); print('replaced',n,a[:30])
open(p,'w',encoding='utf-8').write(s)
