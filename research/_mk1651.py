
import sys
sys.stdout.reconfigure(encoding='utf-8')
s=open('research/write_r1650.py',encoding='utf-8').read()
n1=s.count('R1649'); n2=s.count('r1650_text')
s=s.replace('R1649','R1650').replace('r1650_text','r1651_text')
open('research/write_r1651.py','w',encoding='utf-8').write(s)
v=open('research/verify_r1650.py',encoding='utf-8').read().replace('R1650','R1651').replace('R1649','R1650')
open('research/verify_r1651.py','w',encoding='utf-8').write(v)
print('derived',n1,n2)
