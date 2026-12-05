# r1628_tokens2.py : add-on tokens (exponents, windows)
import json,math,sys
import numpy as np
sys.stdout.reconfigure(encoding='utf-8')
T=json.load(open('logs/r1628_tok.json'))
rows=json.load(open('logs/r1628h_kappa_d4.json')); rows.sort(key=lambda r:r['n'])
main=[r for r in rows if r['n']>=15]
def wls(x,y,rel=0.05):
    x=np.asarray(x,float); y=np.asarray(y,float); sy=np.abs(y)*rel+1e-9
    w=1/sy**2; A=np.column_stack([np.ones(len(x)),x]); Wc=np.diag(w)
    b=np.linalg.solve(A.T@Wc@A,A.T@Wc@y); r=y-A@b
    chi=float((w*r*r).sum()); cov=np.linalg.pinv(A.T@Wc@A); se=np.sqrt(np.diag(cov))
    return b,se,chi,len(x)-2
x=np.log([r['n'] for r in main])
for key,tok in (('vr','VR'),('vp','VP'),('v','V'),('kappa','KAP'),('exc','EXC')):
    b,se,chi,dof=wls(x,np.log([r[key] for r in main]))
    T['SLOPE'+tok]='%+.3f\\pm%.3f'%(b[1],se[1])
    T['CHI'+tok]='%.1f/%d'%(chi,dof)
T['EXCOV']='/'.join('%.2f'%(r['exc']/r['v']) for r in main)
# three-regime numbers
vr0=0.1307; vp0=0.0608; n0=51.0; Cv=1.15*0.2033
pvr=-3.0321-0  # recompute properly
bvr=wls(x,np.log([r['vr'] for r in main]))[0]; bvp=wls(x,np.log([r['vp'] for r in main]))[0]
bexc=wls(x,np.log([r['exc'] for r in main]))[0]
pvr,pvp=bvr[1],bvp[1]
def kap_req(n):
    vr=vr0*(n/n0)**pvr; vp=vp0*(n/n0)**pvp
    base=(math.sqrt(vr)-math.sqrt(vp))**2
    v=Cv/math.sqrt(n)
    return vr,vp,base,v,(v-base)/(2*math.sqrt(vr*vp))
lo,hi=100.0,5000.0
for _ in range(120):
    mid=(lo+hi)/2
    if kap_req(mid)[4]>0: lo=mid
    else: hi=mid
T['NSTAR']='%.0f'%lo
# vp/vr crossing
l2,h2=51.0,5000.0
for _ in range(120):
    m=(l2+h2)/2
    vr,vp=kap_req(m)[:2]
    if vp<vr: l2=m
    else: h2=m
T['NVCROSS']='%.0f'%l2
T['KAPREQ100']='%.4f'%kap_req(100)[4]; T['KAPREQ300']='%.4f'%kap_req(300)[4]
T['KAPREQ1000']='%.4f'%kap_req(1000)[4]; T['KAPREQ1500']='%.4f'%kap_req(1500)[4]
T['BASE100']='%.4f'%kap_req(100)[2]; T['BASE300']='%.4f'%kap_req(300)[2]
T['BASE1000']='%.5f'%kap_req(1000)[2]
T['VPLAT100']='%.4f'%kap_req(100)[3]; T['VPLAT1000']='%.4f'%kap_req(1000)[3]
T['VR100']='%.4f'%kap_req(100)[0]; T['VP100']='%.4f'%kap_req(100)[1]
T['VR1000']='%.4f'%kap_req(1000)[0]; T['VP1000']='%.4f'%kap_req(1000)[1]
T['KAPNOW']='%.4f'%main[-1]['kappa']; T['BASE0']='%.4f'%((math.sqrt(main[-1]['vr'])-math.sqrt(main[-1]['vp']))**2)
json.dump(T,open('logs/r1628_tok2.json','w'),ensure_ascii=False,indent=1)
print('tokens2',len(T))
for k in ('SLOPEVR','SLOPEVP','SLOPEV','SLOPEKAP','SLOPEEXC','EXCOV','NSTAR','NVCROSS','KAPREQ100','KAPREQ300','KAPREQ1000','KAPREQ1500','BASE100','BASE1000','VPLAT1000','VR1000','VP1000','KAPNOW','BASE0'):
    print('%-12s %s'%(k,T[k]))
