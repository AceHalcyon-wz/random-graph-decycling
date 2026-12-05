# -*- coding: utf-8 -*-
"""R1563: Delta 的路径/剥离引理（GPL 型）+ 边界归约（修正版：无终端-终端边生成 + 删除顶点重标号）。"""
import sys, random
from collections import Counter
sys.path.insert(0,'research')
from r1560c_bijection2 import label, forest, typeof

def F(tA,tB):
    v=0
    if tA=="S" and tB=="I": v+=1
    if tA=="P" and tB=="T1": v-=1
    if tA=="P" and tB=="T2": v-=1
    if tA=="T1" and tB=="T2": v-=1
    return v

def Delta(n,E,g,a,b):
    m=len(E); full=(1<<m)-1; tot=0
    for mask in range(1<<m):
        if not forest(n,E,mask) or not forest(n,E,full^mask): continue
        tA=typeof(label(n,E,mask),g,a,b); tB=typeof(label(n,E,full^mask),g,a,b)
        tot+=F(tA,tB)
    return tot

def pool_noTT(n):
    return [(i,j) for i in range(n) for j in range(i+1,n) if not (i<3 and j<3)]

def rand_graph(rng,n,m):
    p=pool_noTT(n); rng.shuffle(p); return p[:m]

def addpath(n,E,h):
    """g=0 与 a=1 之间插入 h-边路径（h-1 新顶点）。"""
    cur=0; E2=list(E); nn=n
    for i in range(h-1):
        E2.append((cur,nn)); cur=nn; nn+=1
    E2.append((cur,1))
    return nn,E2

def del_vertex(n,E,z):
    """删除顶点 z，返回 (n-1, 重标号后的边集, 新标签映射)，标签 0,1,2 保持不变（z>=3）。"""
    mp={}; nxt=0
    for v in range(n):
        if v==z: continue
        mp[v]=nxt; nxt+=1
    E2=[(mp[u],mp[v]) for (u,v) in E if z not in (u,v)]
    g2,a2,b2=mp[0],mp[1],mp[2]
    return n-1,E2,g2,a2,b2

if __name__=="__main__":
    rng=random.Random(20261023)
    # ---- GATE1: Delta(U + P_h) = (2^h-2) Delta(U) + Delta(U + ga)
    for h in (2,3):
        tot=0; fails=[]
        for trial in range(400):
            n=rng.choice([4,5,6,7]); m=rng.randint(1, min(9, len(pool_noTT(n))))
            E=rand_graph(rng,n,m)
            nn,EE=addpath(n,E,h)
            if len(EE)>11: continue
            Eg=list(E)+[(0,1)]
            if len(Eg)>11: continue
            tot+=1
            lhs=Delta(nn,EE,0,1,2); rhs=(2**h-2)*Delta(n,E,0,1,2)+Delta(n,Eg,0,1,2)
            if lhs!=rhs: fails.append((n,E,lhs,rhs))
        print("GATE1 h=%d cases %d fails %d"%(h,tot,len(fails)))
        for f in fails[:3]: print("   FAIL",f)
    # ---- GATE2: 边界 m=2n-4 上 Delta==0；剥离 Delta(U)=2Delta(U-z)+Delta(U-z+xy)
    dist=Counter(); tot=0; fails=[]
    for trial in range(400):
        n=rng.choice([5,6,7,8]); m=2*n-4
        if m>min(11,len(pool_noTT(n))): continue
        E=rand_graph(rng,n,m)
        d0=Delta(n,E,0,1,2); dist[d0]+=1
        deg=Counter()
        for (u,v) in E: deg[u]+=1; deg[v]+=1
        for z in range(3,n):
            if deg[z]!=2: continue
            nbrs=[]
            for (u,v) in E:
                if v==z: nbrs.append(u)
                elif u==z: nbrs.append(v)
            if len(nbrs)!=2 or nbrs[0]==nbrs[1]: continue
            x,y=sorted(nbrs)
            nR,ER,g2,a2,b2=del_vertex(n,E,z)
            # 在重标号后的图上加边 (x,y) 的重标号
            mp={}; nxt=0
            for v in range(n):
                if v==z: continue
                mp[v]=nxt; nxt+=1
            Eadd=ER+[tuple(sorted((mp[x],mp[y])))]
            tot+=1
            lhs=d0; rhs=2*Delta(nR,ER,g2,a2,b2)+Delta(nR,Eadd,g2,a2,b2)
            if lhs!=rhs: fails.append((n,E,z,lhs,rhs))
    print("GATE2 boundary Delta dist:",dict(sorted(dist.items())))
    print("GATE2 peel cases",tot,"fails",len(fails))
    for f in fails[:3]: print("   FAIL",f)

