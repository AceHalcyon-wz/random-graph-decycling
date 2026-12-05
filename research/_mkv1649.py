
import sys
sys.stdout.reconfigure(encoding='utf-8')
s=open('research/verify_r1648.py',encoding='utf-8').read()
s=s.replace('R1648','R1649').replace('R1647','R1648')
open('research/verify_r1649.py','w',encoding='utf-8').write(s)
print(s)
