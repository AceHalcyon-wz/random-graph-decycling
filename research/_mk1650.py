
import sys
sys.stdout.reconfigure(encoding='utf-8')
s=open('research/write_r1649.py',encoding='utf-8').read()
n1=s.count('R1648'); n2=s.count('r1649_text')
s=s.replace('R1648','R1649').replace('r1649_text','r1650_text')
open('research/write_r1650.py','w',encoding='utf-8').write(s)
print('derived: R1648->R1649 x',n1,' r1649_text->r1650_text x',n2)
v=open('research/verify_r1649.py',encoding='utf-8').read()
v=v.replace('R1649','R1650').replace('R1648','R1649')
open('research/verify_r1650.py','w',encoding='utf-8').write(v)
print('verify derived')
