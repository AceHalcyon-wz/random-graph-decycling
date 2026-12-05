import sys, math
sys.path.insert(0,'research')
sys.stdout.reconfigure(encoding='utf-8')
from r1671_exactR import cnt_deg
from math import factorial
def dfact(m):
    r=1
    for k in range(m,0,-2): r*=k
    return r
lam_CM={4:3.75,3:2.0,5:6.0,6:8.75}
lam_cond={4:3.5625,3:1.7777777777777777,5:6.24,6:9.329192975780784}
Rs={(4,12):1.185763,(4,15):1.191581,(4,18):1.197764,(4,21):1.210468,(4,24):1.236912,(3,8):1.300595,(3,12):1.279048,(3,16):1.270291,(3,20):1.266667,(3,24):1.268203,(5,8):0.270927,(5,16):0.616471,(6,10):0.022658,(6,15):0.118675}
mcpi={(4,12):0.014839,(4,15):0.016155,(4,18):0.017495,(4,21):0.018408,(4,24):0.018878,(5,16):0.001205,(4,30):0.019863}
print('d  n   pi_exact      mc_pi      -ln(pi)  lam_CM   -ln(P1)  lam_cond    R_n       Rinf      (1-R/Rinf)*n',flush=True)
for (d,n),R in sorted(Rs.items()):
    N=cnt_deg(tuple([d]*n)); pi=N*factorial(d)**n/dfact(d*n-1); P1=R*pi
    Rinf=math.exp(lam_CM[d]-lam_cond[d])
    print('%d %2d  %.8f  %8s  %8.5f %6.4f  %8.5f %7.4f  %.6f  %.6f  %8.3f'%(
      d,n,pi,('%.6f'%mcpi[(d,n)]) if (d,n) in mcpi else '-',-math.log(pi),lam_CM[d],-math.log(P1),lam_cond[d],R,Rinf,(1-R/Rinf)*n),flush=True)
print('done',flush=True)
