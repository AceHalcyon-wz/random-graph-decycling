
import sys, math, json
sys.stdout.reconfigure(encoding='utf-8')
def binprobs(d):
    return [math.comb(d,j)*((2.0/d)**j)*((1-2.0/d)**(d-j)) for j in range(d+1)]
def Gprime(d,u):
    q=binprobs(d); return sum((j+1)*q[j+1]*u**j for j in range(d))
def Gsecond(d,u):
    q=binprobs(d); return sum((j+2)*(j+1)*q[j+2]*u**j for j in range(d-1))
def find_Bstar(d):
    from scipy.optimize import brentq
    f=lambda u: Gprime(d,u)-u*Gsecond(d,u)
    return brentq(f,1e-9,0.999999)
# exact sum of k iid Bin(d,2/d) at 2k
def sumdist_at2k(d,k):
    p=binprobs(d); cur=[1.0]
    for _ in range(k):
        nxt=[0.0]*(len(cur)+d)
        for s,x in enumerate(cur):
            if x==0: continue
            for j,y in enumerate(p):
                if y: nxt[s+j]+=x*y
        cur=nxt
    return cur[2*k] if 2*k<len(cur) else 0.0
def dfact(n):
    r=1
    for i in range(n,0,-2): r*=i
    return r
def egf_float(d,N):
    Gp=[0.0]*(N+1); Gpp=[0.0]*(N+1)
    q=binprobs(d)
    for j in range(d): Gp[j]=(j+1)*q[j+1]
    for j in range(d-1): Gpp[j]=(j+2)*(j+1)*q[j+2]
    def smul(a,b):
        c=[0.0]*(N+1)
        for i,x in enumerate(a):
            if x==0.0: continue
            for j in range(N+1-i):
                y=b[j]
                if y: c[i+j]+=x*y
        return c
    def comp(coef,B):
        out=[0.0]*(N+1); p=[0.0]*(N+1); p[0]=1.0
        for j,cf in enumerate(coef):
            if cf:
                for i in range(N+1): out[i]+=cf*p[i]
            p=smul(p,B)
        return out
    B=[0.0]*(N+1)
    for _ in range(2000):
        ph=comp(Gp,B)
        new=[0.0]*(N+1)
        for i in range(N): new[i+1]=ph[i]
        diff=max(abs(new[i]-B[i]) for i in range(N+1))
        B=new
        if diff<1e-18: break
    phb=comp(Gpp,B)
    phi=[0.0]*(N+1)
    for i in range(N): phi[i+1]=phb[i]
    U=[0.0]*(N+1); cur=[0.0]*(N+1); cur[0]=1.0
    for n in range(1,N+1):
        cur=smul(cur,phi)
        for i in range(N+1): U[i]+=cur[i]/(2*n)
    Fc=[0.0]*(N+1); Fc[0]=1.0
    for n in range(1,N+1):
        Fc[n]=sum(i*U[i]*Fc[n-i] for i in range(1,n+1))/n
    return [Fc[n]*math.factorial(n) for n in range(N+1)]
meas={3:{15:0.339895,21:0.180125,27:0.095115,33:0.04964,39:0.0253,45:0.013325},
      4:{8:0.4894,10:0.3668,12:0.2749,14:0.2030,16:0.1492,18:0.1103,20:0.0799,24:0.0424,28:0.0223,32:0.0118,40:0.0033}}
res={}
for d in (3,4):
    N=max(meas[d])+2
    c=egf_float(d,N)
    Bs=find_Bstar(d); Gpp=Gsecond(d,Bs); rho=1.0/Gpp
    print('=== d=%d  B*=%.10f  G\'\'(B*)=%.6f  2rho=%.6f  ln(2rho)=%.6f  a_per_n=alpha*ln2rho=%.6f'%(
        d,Bs,Gpp,2*rho,math.log(2*rho),math.log(2*rho)*d/(2*d-2)))
    rows=[]
    for k in sorted(meas[d]):
        pr=c[k]/(dfact(2*k-1)*sumdist_at2k(d,k))
        rows.append(dict(k=k,pred=pr,meas=meas[d][k],ratio=pr/meas[d][k],lnpred_k=math.log(pr)/k,lnmeas_k=math.log(meas[d][k])/k))
        print('  k=%2d pred=%.6f meas=%.6f ratio=%.4f  ln/k: pred %.5f meas %.5f'%(k,pr,meas[d][k],pr/meas[d][k],math.log(pr)/k,math.log(meas[d][k])/k))
    res[d]=dict(Bstar=Bs,Gpp=Gpp,rho=rho,ln2rho=math.log(2*rho),a_per_n=math.log(2*rho)*d/(2*d-2),rows=rows)
json.dump({str(k):v for k,v in res.items()},open('logs/r1772_egf_pred.json','w'),indent=1)
# asymptotic predictions for d=3..12
print()
print('=== closed-form filter penalty a_d = alpha_d * ln(2 rho_d) ===')
tab={}
for d in range(3,13):
    Bs=find_Bstar(d); Gpp=Gsecond(d,Bs); rho=1.0/Gpp; al=d/(2*d-2)
    a=al*math.log(2*rho)
    H=-( (1-al)*math.log(1-al) + al*math.log(al) )
    rinf=-(d*(1-al)*math.log(2)+d*al*math.log(d*al)-d*al+(d/2)*math.log(d/2)-d/2-al*math.log(al)+al-d*math.log(d)+d)
    tab[d]=dict(Bstar=Bs,rho=rho,ln2rho=math.log(2*rho),alpha=al,a=a,HminusR=H-rinf,expo=H-rinf-a)
    print('d=%2d B*=%.8f rho=%.8f ln2rho=%.6f alpha=%.4f a=%.6f H-rinf=%.6f EXPO=%.6f'%(d,Bs,rho,math.log(2*rho),al,a,H-rinf,H-rinf-a))
json.dump(tab,open('logs/r1772_a_table.json','w'),indent=1)
