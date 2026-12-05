
import sys
sys.stdout.reconfigure(encoding='utf-8')
p='research/r1730_edge2mom.py'
s=open(p,encoding='utf-8').read()
s=s.replace("""        c0=n-2*m+t; c1=m-t; c2=t
        groups=[d*c0,d*c1,d*c2]
        cnt=count_avoid(groups,N,{1,2})""","""        c0=n-2*m+t; c1=m-t; c2=t
        groups=[d*c0,d*c1,d*c2,d*c1]
        cnt=count_avoid(groups,N,{1,2,3})""")
open(p,'w',encoding='utf-8').write(s)
print('patched')
