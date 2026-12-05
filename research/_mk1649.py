
import sys
sys.stdout.reconfigure(encoding='utf-8')
s=open('research/write_r1648.py',encoding='utf-8').read()
n1=s.count('R1647'); n2=s.count('r1648_text')
s=s.replace('R1647','R1648').replace('r1648_text','r1649_text')
open('research/write_r1649.py','w',encoding='utf-8').write(s)
print('derived write_r1649.py  R1647->R1648 x',n1,' r1648_text->r1649_text x',n2)
print([l for l in s.split(chr(10)) if 'R1648' in l])
