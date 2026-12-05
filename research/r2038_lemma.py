# -*- coding: utf-8 -*-
# r2038_lemma.py : 系数恒等式 + 块塌缩 与 分裂求和恒等式 的数值验证
import sys,itertools
from math import factorial
sys.stdout.reconfigure(encoding='utf-8')
def dblfact_odd(m):
    r=1
    for x in range(m,0,-2): r*=x
    return r

# (1) 系数恒等式: sum over multigraphs on U with degrees (d_u) of prod 1/m! * prod 1/(2^m m!) = (D-1)!!/prod d_u!
def enum_multigraphs(dv):
    m=len(dv)
    pairs=[(u,v) for u in range(m) for v in range(u,m)]
    target=list(dv); tot=[0.0]
    def rec(i,cur,deg):
        if i==len(pairs):
            if deg==target:
                w=1.0
                for (u,v),mm in cur.items():
                    if u==v: w/= (2**mm)*factorial(mm)
                    else: w/=factorial(mm)
                tot[0]+=w
            return
        u,v=pairs[i]
        lim=(min(target[u]-deg[u],target[v]-deg[v]) if u!=v else (target[u]-deg[u])//2)
        for mm in range(lim+1):
            if mm: cur[(u,v)]=mm; deg[u]+=mm; deg[v]+=mm
            rec(i+1,cur,deg)
            if mm: deg[u]-=mm; deg[v]-=mm; del cur[(u,v)]
    rec(0,{},[0]*m)
    return tot[0]
print('== 系数恒等式 R1694-A 验证 ==')
for dv in [(2,2,2),(2,2,1,1),(1,1),(4,2),(3,3,1,1),(2,2,2,2)]:
    D=sum(dv)
    lhs=enum_multigraphs(dv)
    rhs=dblfact_odd(D-1)/1.0
    for x in dv: rhs/=factorial(x)
    print(dv,'enum=%.10f  closed=%.10f  rel=%.2e'%(lhs,rhs,abs(lhs-rhs)/rhs))

# (2) 二分块塌缩: 给定 P-侧度 a_u, Q-侧度 b_v (等和) 的带权多重图数 = A!/prod a! prod b!
def enum_bip(a,b):
    P=len(a); Q=len(b); tot=[0.0]
    cells=[(u,v) for u in range(P) for v in range(Q)]
    def rec(i,cur,da,db):
        if i==len(cells):
            if da==list(a) and db==list(b):
                w=1.0
                for mm in cur.values(): w/=factorial(mm)
                tot[0]+=w
            return
        u,v=cells[i]
        lim=min(a[u]-da[u], b[v]-db[v])
        for mm in range(lim+1):
            if mm: cur[(u,v)]=mm; da[u]+=mm; db[v]+=mm
            rec(i+1,cur,da,db)
            if mm: da[u]-=mm; db[v]-=mm; del cur[(u,v)]
    rec(0,{},[0]*P,[0]*Q)
    return tot[0]
print('== 二分块塌缩 R1694-B 验证 ==')
for (a,b) in [((2,1),(1,1,1)),((2,2),(1,1,1,1)),((3,1,1),(2,1,1,1)),((2,2,2),(3,3))]:
    A=sum(a); assert A==sum(b)
    lhs=enum_bip(a,b); rhs=factorial(A)
    for x in a: rhs/=factorial(x)
    for x in b: rhs/=factorial(x)
    print(a,b,'enum=%.10f closed=%.10f rel=%.2e'%(lhs,rhs,abs(lhs-rhs)/rhs))

# (3) 分裂求和恒等式: sum_{a+b+s=m_u 各 u} 1/(prod a! b! s!) = M!/(A! B! (dt)! prod m_u!)
print('== 分裂求和恒等式 R1694-B2 验证 ==')
def split_sum(ms,A,B,S):
    M=sum(ms); assert A+B+S==M
    tot=0.0
    def rec(i,sa,sb,ss,w):
        nonlocal tot
        if i==len(ms):
            if sa==A and sb==B and ss==S: tot+=w
            return
        for a in range(ms[i]+1):
            for b in range(ms[i]-a+1):
                s=ms[i]-a-b
                rec(i+1,sa+a,sb+b,ss+s,w/(factorial(a)*factorial(b)*factorial(s)))
    rec(0,0,0,0,1.0)
    return tot
for (ms,A,B,S) in [((2,1),1,1,1),((3,2),2,1,2),((2,2,2),3,1,2),((4,1,1),2,2,2)]:
    lhs=split_sum(ms,A,B,S)
    M=sum(ms)
    rhs=factorial(M)/(factorial(A)*factorial(B)*factorial(S)*1.0)
    for m in ms: rhs/=factorial(m)
    print(ms,A,B,S,'enum=%.10f closed=%.10f rel=%.2e'%(lhs,rhs,abs(lhs-rhs)/rhs))

# (4) 精确比率表
print('== 精确比率 ==')
data=[(4,3,2.80519481,9.16363636),(6,4,2.09772943,7.53367310),(8,3,9.70584564,112.70952464),(9,4,3.2536764270381573,18.814553411294174)]
for (n,d,ex,ex2) in data:
    print('n=%d d=%d EX=%.8f EX2=%.8f ratio=%.6f'%(n,d,ex,ex2,ex2/(ex*ex)))
