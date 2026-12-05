# -*- coding: utf-8 -*-
# r1987_final.py : R1685 定量表（含三角数 T3、摊薄因子）
import json,sys,math
sys.stdout.reconfigure(encoding='utf-8')
exec(open(r'D:/Users/15272/Desktop/AI4MATH/research/r1930_olap.py',encoding='utf-8').read().split('def pair_hist')[0])
rows=json.load(open('D:/Users/15272/Desktop/AI4MATH/logs/r1983_carriers.json'))
BINS=rows[0]['BINS']; NB=len(BINS)
def tcount(adj,n):
    c=0
    for a in range(n):
        w=adj[a]&~((1<<(a+1))-1)
        u=w
        while u:
            l=u&(-u); b=l.bit_length()-1; u^=l
            c+=bin(adj[b]&w&~((1<<(b+1))-1)).count('1')
    return c
# 三角数（与 r1983 不同种子，但 T3 是 n-无关常数，够用）
PC={(12,4):(300,91012),(15,4):(300,91015),(18,4):(200,91018),(21,4):(100,91021),(24,4):(60,91024),
    (27,4):(40,91027),(30,4):(25,91030),(33,4):(16,91033),(36,4):(10,91036),(39,4):(14,91039),
    (45,4):(8,91045),(48,4):(6,91048),(12,3):(300,92012),(16,3):(200,92016),(20,3):(60,92020),
    (24,3):(25,92024),(28,3):(12,92028),(32,3):(6,92032)}
T3map={}
for (n,d),(G,seed) in PC.items():
    rng=Rng(seed); tot=0; m=0
    while m<G:
        e=sample_dregular(n,d,rng,500)
        if e is None: continue
        adj=[0]*n
        for a,b in e: adj[a]|=1<<b; adj[b]|=1<<a
        tot+=tcount(adj,n); m+=1
    T3map[(n,d)]=tot/m
def fit(xs,ys):
    n=len(xs); mx=sum(xs)/n; my=sum(ys)/n
    sxx=sum((x-mx)**2 for x in xs); sxy=sum((x-mx)*(y-my) for x,y in zip(xs,ys))
    p=sxy/sxx; c=my-p*mx
    rms=math.sqrt(sum((y-(c+p*x))**2 for x,y in zip(xs,ys))/n)
    return p,rms
res={}
for d in (4,3):
    S=[r for r in rows if r['d']==d]
    print('\n==== d=%d ===='%d)
    print('  n    T3  EKC3  KC3/T3  share3   cv2_3   rho3    A_3      A      A3/A   EKCtot  shared?')
    tab=[]
    for r in S:
        n=r['n']; m=r['G']; E2=r['EX1']**2
        EK=[sum(p[4][b] for p in r['pairs'])/m for b in range(NB)]
        EX2=[sum(p[3][b] for p in r['pairs'])/m for b in range(NB)]
        A=sum(r['S2b'])/E2
        share3=r['Y'][0]/r['EX1']
        lam=r['Y'][0]/EK[0] if EK[0]>0 else 0
        cv2=(EX2[0]/EK[0])/(lam*lam)-1 if EK[0]>0 and lam>0 else 0
        rho=r['S2b'][0]/(r['Y'][0]**2) if r['Y'][0]>0 else 0
        T3=T3map[(n,d)]
        EKtot=sum(EK)
        print('%3d %6.2f %5.2f %7.3f %8.4f %+8.4f %7.4f %8.5f %8.5f %6.3f %7.2f'%(
            n,T3,EK[0],(EK[0]/T3 if T3>0 else 0),share3,cv2,rho,r['S2b'][0]/E2,A,(r['S2b'][0]/E2)/A if A>0 else 0,EKtot))
        tab.append(dict(n=n,T3=T3,EKC3=EK[0],share3=share3,cv2_3=cv2,rho3=rho,A3=r['S2b'][0]/E2,A=A,
                        EKtot=EKtot,ratio=(r['S2b'][0]/E2)/A if A>0 else 0))
    res[d]=tab
    xs=[math.log(t['n']) for t in tab]
    def ex(key):
        ys=[t[key] for t in tab]
        if any(y<=0 for y in ys): return None
        p,rms=fit(xs,[math.log(y) for y in ys]); return (p,rms)
    for key in ('A','A3','share3','rho3','EKC3','cv2_3','T3'):
        if key=='cv2_3': continue
        e=ex(key)
        print('   exponent %-7s %+.3f (rms %.3f)'%(key,e[0],e[1]) if e else '   %s has nonpositive'%key)
    # 预测指数 2p(share3)+p(rho3)
    p1=ex('share3')[0]; p2=ex('rho3')[0]; p3=ex('A3')[0]
    print('   2p(share3)+p(rho3) = %+.3f   实测 p(A3) = %+.3f'%(2*p1+p2,p3))
json.dump({'T3':{('%d_%d'%k):v for k,v in T3map.items()},'tab':{str(d):res[d] for d in res}},
          open('D:/Users/15272/Desktop/AI4MATH/logs/r1987_final.json','w'),ensure_ascii=False)
print('DONE')
