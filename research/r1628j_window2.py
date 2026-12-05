# r1628j_window2.py : crossing point of the platform with the cancellation floor
import json,math,sys
import numpy as np
sys.stdout.reconfigure(encoding='utf-8')
rows=json.load(open('logs/r1628h_kappa_d4.json')); rows.sort(key=lambda r:r['n'])
def wls(x,y,rel=0.05):
    x=np.asarray(x,float); y=np.asarray(y,float); sy=np.abs(y)*rel+1e-9
    w=1/sy**2; A=np.column_stack([np.ones(len(x)),x]); Wc=np.diag(w)
    b=np.linalg.solve(A.T@Wc@A,A.T@Wc@y)
    return b
main=[r for r in rows if r['n']>=15]
x=np.log([r['n'] for r in main])
for key in ('vr','vp','v','kappa','exc'):
    b=wls(x,np.log([r[key] for r in main]))
    print('%-6s log-log slope %+.3f  intercept %.4f'%(key,b[1],b[0]))
# ratio exc/v
print('exc/v :','/'.join('%.2f'%(r['exc']/r['v']) for r in main))
bvr=wls(x,np.log([r['vr'] for r in main])); bvp=wls(x,np.log([r['vp'] for r in main]))
pvr=bvr[1]; pvp=bvp[1]
vr0=0.1307; vp0=0.0608; n0=51.0; Cv=1.15*0.2033
print()
print('exponents used: vr~n^%+.3f  vp~n^%+.3f  Cv=%.4f'%(pvr,pvp,Cv))
def kap_req(n):
    vr=vr0*(n/n0)**pvr; vp=vp0*(n/n0)**pvp
    base=(math.sqrt(vr)-math.sqrt(vp))**2
    v=Cv/math.sqrt(n)
    return vr,vp,base,v,(v-base)/(2*math.sqrt(vr*vp))
print('%5s %9s %9s %9s %9s %10s'%('n','vr','vp','base','v_plat','kappa_req'))
for n in (100,200,300,400,500,600,700,800,1000,1500):
    vr,vp,base,v,k=kap_req(n)
    print('%5d %9.4f %9.4f %9.5f %9.5f %10.4f'%(n,vr,vp,base,v,k))
lo,hi=100.0,3000.0
for _ in range(80):
    mid=(lo+hi)/2
    if kap_req(mid)[4]>0: lo=mid
    else: hi=mid
print('crossing n* = %.0f'%lo)
json.dump(dict(pvr=pvr,pvp=pvp,nstar=lo),open('logs/r1628j_window.json','w'),indent=1)
