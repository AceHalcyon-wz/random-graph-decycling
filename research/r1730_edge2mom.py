
import sys,math
from math import comb,factorial
from fractions import Fraction
sys.stdout.reconfigure(encoding='utf-8')
def dfact(m):  # (m-1)!! for odd m
    assert m%2==1 and m>=1
    return factorial(m)//(2**((m-1)//2)*factorial((m-1)//2))
def count_avoid(groups, N, forbidden):
    """#pairings of N labelled stubs such that no pair lies inside group i for i in forbidden.
    groups: list of stub counts (must sum to N). exact IE."""
    ng=len(groups)
    # IE over matchings inside forbidden groups
    terms=[]
    from itertools import product
    ranges=[range(0,(groups[i]//2)+1) for i in range(ng) if i in forbidden]
    idxs=[i for i in range(ng) if i in forbidden]
    tot=0
    for ks in product(*ranges):
        sign=(-1)**sum(ks)
        prod=1; used=0
        for i,k in zip(idxs,ks):
            s=groups[i]
            prod*=factorial(s)//(2**k*factorial(k)*factorial(s-2*k))
            used+=k
        rest=N-2*used
        assert rest%2==0 and rest>=0
        tot+=sign*prod*dfact(rest-1 if rest>0 else -1) if rest>0 else sign*prod*1
    return tot
def p_noforb(n,d,m):
    """P(no edge inside a fixed m-set) in CM(n,d)"""
    N=d*n; s=d*m; k=n-m
    assert N%2==0 and s<=N and (N-s)%2==0
    return Fraction(2**s*factorial(d*k)*factorial(N//2),(factorial(k)*factorial(N)))
def ratio_exact(n,d):
    assert d*n%(2*d-2)==0
    k=d*n//(2*d-2); m=n-k; N=d*n
    pm=p_noforb(n,d,m)
    EX=comb(n,m)*pm
    print('  n=%d k=%d m=%d EX=%.6f'%(n,k,m,float(EX)))
    tot=Fraction(0)
    for t in range(max(0,2*m-n),m+1):
        nt=comb(n,m)*comb(m,t)*comb(n-m,m-t)
        if nt==0: continue
        c0=n-2*m+t; c1=m-t; c2=t
        groups=[d*c0,d*c1,d*c2,d*c1]
        cnt=count_avoid(groups,N,{1,2,3})
        Q=Fraction(cnt,dfact(N-1))
        tot+=nt*Q
    R=tot/EX**2
    return R
for d,ns in ((4,[12,15,18,21]),):
    for n in ns:
        R=ratio_exact(n,d)
        print('d=%d n=%d  exact ratio_e = %.8f'%(d,n,float(R)))
