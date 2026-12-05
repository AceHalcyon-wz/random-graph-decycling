
import io,sys
sys.stdout.reconfigure(encoding='utf-8')
p='research/gen_r1646.py'
s=open(p,encoding='utf-8').read()
a='$n\\ge27$ 十点'
b='$n\\ge27$ 九点'
print('count',s.count(a))
s=s.replace(a,b)
open(p,'w',encoding='utf-8',newline='').write(s)
print('done')
