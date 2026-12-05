"""R2106 gate: T_c = ab + c(Z-n) - n e  (and Delta_conn = T_c + c^2) coefficient scan,
true class labels, subset DP.  All graphs n<=5 (all triples); random n=6,7,8."""
import sys, itertools, random
from collections import defaultdict
sys.path.insert(0,'.')
from poly3_2106 import polys, classes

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

def one(n,E,u,v,w):
    f,tree=polys(n,E)
    cl=classes(n,E,u,v,w,f,tree)
    Z,N,a,b,c,e=cl['Z'],cl['N'],cl['a'],cl['b'],cl['c'],cl['e']
    Tc=sub(add(mul(a,b), mul(c,sub(Z,N))), mul(N,e))
    Dc=add(Tc, mul(c,c))
    return [(d,x) for d,x in Tc.items() if x<0], [(d,x) for d,x in Dc.items() if x<0]

def scan(name, graphs):
    tot=0; negc=0; negd=0; ntri=0; worst=None
    for (n,E) in graphs:
        for tri in itertools.combinations(range(n),3):
            ntri+=1
            ng1,ng2=one(n,E,*tri)
            tot+=1
            if ng1:
                negc+=1
                if worst is None or ng1[0][1]<worst[0]: worst=(ng1[0][1],n,E,tri,ng1[:3])
            if ng2: negd+=1
    print(f'{name}: triples={ntri} Tc_negative_triples={negc} Delta_negative={negd} worst={worst}',flush=True)

def all_graphs(n):
    V=[(i,j) for i in range(n) for j in range(i+1,n)]
    for mask in range(1<<len(V)):
        yield n,[V[i] for i in range(len(V)) if (mask>>i)&1]

def rand_graphs(n,cnt,seed):
    rnd=random.Random(seed); V=[(i,j) for i in range(n) for j in range(i+1,n)]
    for _ in range(cnt):
        rnd.shuffle(V); yield n,V[:rnd.randint(n-1,len(V))]

if __name__=='__main__':
    for n in (3,4,5):
        scan(f'all n={n}', all_graphs(n))
    scan('random n=6 (400)', rand_graphs(6,400,66))
    scan('random n=7 (150)', rand_graphs(7,150,77))
    scan('random n=8 (60)', rand_graphs(8,60,88))
