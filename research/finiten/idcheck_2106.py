"""R2106: verify Delta_ef (four-form) == ab+ac+bc+c^2+ce-ne on random graphs."""
import random
from collections import defaultdict
import sys
sys.path.insert(0,'.')
from poly3_2106 import polys, classes

def Zpoly(n,E):
    if n==0: return {0:1}
    f,tree=polys(n,E)
    return f[(1<<n)-1]

def contract(E,n,x,y):
    m={}; nxt=0
    for i in range(n):
        if i!=y: m[i]=nxt; nxt+=1
    m[y]=m[x]
    EE=[]
    for (a,b) in E:
        a2,b2=m[a],m[b]
        if a2!=b2: EE.append((a2,b2))
    return EE,nxt,m

def rem1(EE,a,b):
    out=list(EE); hit=False
    for i,(x,y) in enumerate(out):
        if {x,y}=={a,b}: del out[i]; hit=True; break
    assert hit,(a,b,EE)
    return out

def mul(P,Q):
    R=defaultdict(int)
    for d1,c1 in P.items():
        for d2,c2 in Q.items(): R[d1+d2]+=c1*c2
    return {d:c for d,c in R.items() if c}
def add(*Ps):
    R=defaultdict(int)
    for P in Ps:
        for d,c in P.items(): R[d]+=c
    return {d:c for d,c in R.items() if c}
def sub(P,Q): return add(P,{d:-c for d,c in Q.items()})

def fourform(E,n,u,v,w):
    E1,n1,m1=contract(E,n,u,v)                 # G/e
    fv1,fw1=m1[v],m1[w]
    b_e=Zpoly(n1, rem1(E1,fv1,fw1))            # (G/e)-f
    E2,n2,m2=contract(E,n,v,w)                 # G/f
    eu2,ev2=m2[u],m2[v]
    b_f=Zpoly(n2, rem1(E2,eu2,ev2))            # (G/f)-e
    a=Zpoly(n1, rem1(E1,fv1,fw1))              # placeholder
    # G/ef: contract e then f in the contracted graph
    E12,n12,m12=contract(E1,n1,fv1,fw1)
    a=Zpoly(n12,E12)
    H=[ed for ed in E if ed!=(u,v) and ed!=(v,w)]
    c=Zpoly(n,H)
    return sub(mul(b_e,b_f), mul(a,c)), (b_e,b_f,a,c)

def rand_case(rnd,n):
    allE=[(i,j) for i in range(n) for j in range(i+1,n)]
    rnd.shuffle(allE); E=allE[:rnd.randint(n, min(len(allE),n+4))]
    while True:
        u,v,w=rnd.sample(range(n),3)
        if ({u,v} <= {e for ed in [0] for e in ed}) if False else True:
            pass
        has=lambda x,y: (x,y) in E or (y,x) in E
        if has(u,v) and has(v,w) and u!=w:
            return E,u,v,w
        if rnd.random()<0.02: return None
    return None

if __name__=='__main__':
    rnd=random.Random(2106)
    ok=bad=0; ex=[]; ncase=0
    for trial in range(400):
        n=rnd.choice([5,6,7])
        r=rand_case(rnd,n)
        if not r: continue
        E,u,v,w=r
        H=[ed for ed in E if ed!=(u,v) and ed!=(v,w)]
        fh,th=polys(n,H); cl=classes(n,H,u,v,w,fh,th)
        Z,N,a,b,c,e=cl['Z'],cl['N'],cl['a'],cl['b'],cl['c'],cl['e']
        D1,_=fourform(E,n,u,v,w)
        D2=add(sub(add(mul(a,b),mul(a,c),mul(b,c),mul(c,c),mul(c,e)),mul(N,e)))
        ncase+=1
        if D1==D2: ok+=1
        else:
            bad+=1
            if len(ex)<3: ex.append((n,E,(u,v,w),D1,D2))
    print(f'cases={ncase} identity_ok={ok} mismatch={bad}')
    for t in ex: print('  MISMATCH n=',t[0],'E=',t[1],'tri=',t[2]); print('    D_red=',t[3]); print('    D_exp=',t[4])
