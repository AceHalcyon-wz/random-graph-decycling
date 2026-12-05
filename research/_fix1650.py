
import sys
sys.stdout.reconfigure(encoding='utf-8')
p='research/gen_r1650.py'
s=open(p,encoding='utf-8').read()
n=s.count('二阶矩的重叠 Laplace 骨架 | CM 下双副本')
s=s.replace('二阶矩的重叠 Laplace 骨架 | CM 下双副本','二阶矩的重叠 Laplace 骨架：CM 下双副本')
open(p,'w',encoding='utf-8').write(s); print('replaced',n)
