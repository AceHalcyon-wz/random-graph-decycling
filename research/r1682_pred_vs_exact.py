import sys, math, re, json
sys.path.insert(0,'research'); sys.stdout.reconfigure(encoding='utf-8')
from r1671_exactR import log_dfact
def lndfact(x):
    return math.lgamma(x+1)-0.5*x*math.log(2.0)-math.lgamma(x//2+1)
def pi_from_Ntot(d,n,Ntot):
    return math.exp(math.log(Ntot)+n*math.lgamma(d+1)-lndfact(d*n))
# exact big-n values from log
log=open('logs/r1675_exactR_big2.log',encoding='utf-8',errors='replace').read()
rows=[]
for mline in re.finditer(r'd=(\d+) n=(\d+) k=(\d+) m=(\d+) Ntot=(\d+) EXcm=([\d.]+) EXsimple=([\d.]+) R_n=([\d.]+)',log):
    d,n,k,m,Ntot,Ecm,Es,R=int(mline.group(1)),int(mline.group(2)),int(mline.group(3)),int(mline.group(4)),int(mline.group(5)),float(mline.group(6)),float(mline.group(7)),float(mline.group(8))
    rows.append((d,n,m,Ntot,Ecm,Es,R))
for r in rows: print(r[:2],'m=%d'%r[2],'R=%.6f'%r[6],'Ecm=%.4f Es=%.4f'%(r[4],r[5]))

def lamCM(n,d):
    N=d*n
    return n*(d*(d-1)/2)/(N-1) + (n*(n-1)/2)*2*(d*(d-1)/2)**2/((N-1)*(N-3))
def lamcond(n,d):
    N=d*n; al=d/(2*d-2); b=1-al; k=al*n; m=b*n; s=d*m; C2=d*(d-1)/2
    rs=(N-2*s)/((N-s)*(N-s-1))
    raa=(N-2*s)*(N-2*s-2)/((N-s)*(N-s-1)*(N-s-2)*(N-s-3))
    rab=1.0/((N-s)*(N-s-1))
    return k*C2*rs + k*(k-1)/2*2*C2*C2*raa + k*m*2*C2*C2*rab
print()
print('  d   n    R_exact     R_pred    ratio  lnR_exc  lamCM(n) lamcond(n)  lc_3.5625')
for d,n,m,Ntot,Ecm,Es,R in rows:
    pred=math.exp(lamCM(n,d)-lamcond(n,d))
    pi=pi_from_Ntot(d,n,Ntot); P1=R*pi
    print('%3d %3d  %10.6f %10.6f %7.4f  %8.5f %8.4f %8.4f  %8.5f'%(d,n,R,pred,R/pred,math.log(P1/pi),lamCM(n,d),lamcond(n,d),(3.5625 if d==4 else (16/9 if d==3 else 0))))
json.dump([{'d':r[0],'n':r[1],'R':r[6]} for r in rows],open('logs/r1682_exactR_log.json','w'),indent=1)
