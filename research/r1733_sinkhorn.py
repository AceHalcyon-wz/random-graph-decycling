
import sys,math,itertools
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np
# 4-block pairing model: blocks 0=R,1=B\B',2=BnB',3=B'\B
# allowed pair types: (0,0),(0,1),(0,2),(0,3),(1,3);  forbidden: (1,1),(1,2),(2,2),(2,3),(3,3)
# q_ij = m_ij/(N/2); p_ij = 2 f_i f_j (i!=j), p_ii = f_i^2 ; constraints sum_j q_ij + 2 q_ii = 2 f_i
# minimizer: q_ij = p_ij a_i a_j (allowed); solve for a_i by Sinkhorn.
def rate_pair(d,u,b=None):
    a_ = d/(2*d-2); b=1-a_
    f0=1-2*b+u; f1=b-u; f2=u; f3=b-u
    assert f0>=-1e-12 and f1>=-1e-12 and f2>=-1e-12
    f=np.array([f0,f1,f2,f3])
    allowed=[(0,0),(0,1),(0,2),(0,3),(1,3)]
    p={}
    for (i,j) in allowed:
        p[(i,j)] = (2*f[i]*f[j]) if i!=j else f[i]**2
    # Sinkhorn: iterate a_i <- 2f_i / (sum_j p_ij a_j  + 2 p_ii a_i)  (careful for i=j: q_ii=p_ii a_i^2; constraint sum_{j}q_ij+2q_ii = 2f_i where sum includes j=i? define S_i=sum_{j: (i,j) allowed} q_ij with q_ii counted once)
    # Use constraint: 2q_ii + sum_{j!=i} q_ij = 2 f_i
    a=np.ones(4)
    for it in range(20000):
        S=np.zeros(4)
        for (i,j) in allowed:
            q=p[(i,j)]*a[i]*a[j]
            if i==j: S[i]+=2*q
            else: S[i]+=q; S[j]+=q
        a=a*np.sqrt(2*f/np.maximum(S,1e-300))
        a=np.clip(a,1e-12,1e12)
        if np.max(np.abs(S-2*f))<1e-15: break
    D=0.0
    for (i,j) in allowed:
        q=p[(i,j)]*a[i]*a[j]
        if q>0: D+=q*math.log(q/p[(i,j)])
    return 0.5*d*D, D, a
def r_single(d,beta):
    # P(no edges inside a beta-set): 2-block model blocks 0=A(1-beta), 1=B(beta); allowed (0,0),(0,1); constraint q_01=2f1
    a_=d/(2*d-2); f0=1-beta; f1=beta
    # q01 = 2 f1 ; q00 = f0-f1
    q01=2*f1; q00=f0-f1
    assert q00>=0
    D=q01*math.log(q01/(2*f0*f1))+q00*math.log(q00/f0**2)
    return 0.5*d*D
d=4; a_=d/(2*d-2); b=1-a_
print('r_single(b)=%.9f   R1648 r_inf(4)=0.348832'%r_single(d,b))
print('2*r_single=%.9f'%(2*r_single(d,b)))
for u in [0.0,0.02,0.05,1/9,0.15,0.2,0.25,0.3,b]:
    rp,_,_=rate_pair(d,u)
    print('u=%.4f  r_pair=%.9f  r_pair-2r_inf=%+.6f'%(u,rp,rp-2*r_single(d,b)))
