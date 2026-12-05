import sys
sys.stdout.reconfigure(encoding='utf-8')
sys.path.insert(0,'research')
import r1655_theory as T
from math import log
for (d,n) in [(5,8),(5,16),(5,24),(6,10),(6,15),(6,20),(6,25),(6,30),(4,12),(3,12)]:
    if (d*n)%(2*d-2)!=0: print('skip',d,n); continue
    k=(d*n)//(2*d-2); m=n-k
    E=T.EX_CM(d,n); U=T.U_exact(d,n)
    print('d=%d n=%2d k=%2d m=%2d  E_CM=%.5g  U=%.5g  E_CM_pf=%.4g'%(d,n,k,m,E,U,E*U))
