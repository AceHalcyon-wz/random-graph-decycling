# -*- coding: utf-8 -*-
# r1962_cycles.py : 出度 1 定向 = 置换/环覆盖 的加权恒等式数值验证
import json,sys,time
sys.stdout.reconfigure(encoding='utf-8')
exec(open(r'D:/Users/15272/Desktop/AI4MATH/research/r1930_olap.py',encoding='utf-8').read().split('def pair_hist')[0])

def cycles_all(n,edges,maxlen):
    adj=[set() for _ in range(n)]
    for a,b in edges: adj[a].add(b); adj[b].add(a)
    out=[]
    # 规范化枚举：从最小顶点开始，只走比起点大的顶点，剪枝在半程处（长度<=maxlen）
    for start in range(n):
        stack=[(start,[start],1<<start)]
        while stack:
            v,path,mask=stack.pop()
            for w in adj[v]:
                if w==start and len(path)>=3:
                    out.append((mask,tuple(path)))
                    continue
                if w<=start or (mask>>w)&1: continue
                if len(path)>=maxlen: continue
                stack.append((w,path+[w],mask|(1<<w)))
    return out

def comps_count(n,edges,A):
    m=1<<n; adj=[0]*n
    for a,b in edges: adj[a]|=1<<b; adj[b]|=1<<a
    rem=A; c=0
    while rem:
        c+=1; lb=rem&-rem; v=lb.bit_length()-1; rem^=lb; st=[v]
        while st:
            x=st.pop(); w=adj[x]&rem
            while w:
                l2=w&(-w); u=l2.bit_length()-1; w^=l2; rem^=1<<u; st.append(u)
    return c

def test(n,d,G,seed):
    rng=Rng(seed); k=n*d//(2*d-2)
    tot_c={}; rows=[]
    for gi in range(G):
        e=sample_dregular(n,d,rng,500)
        if e is None: continue
        Xr,pfm=scan_pf(n,d,e,k)
        # (a) 直接由 pf 集算 sum 2^{c(A)} 与 c 分布
        S1=0; cs=[]
        for A in pfm:
            c=comps_count(n,e,A); cs.append(c); S1+=2**c
        # (b) 独立枚举环覆盖
        cyc=cycles_all(n,e,k)
        # 每个 A 的边数
        def ecount(A):
            cnt=0
            for a,b in e:
                if (A>>a)&1 and (A>>b)&1: cnt+=1
            return cnt
        S2=0; S2raw=0
        # DFS 按最小顶点递增选不相交环
        cyc_sorted=sorted(cyc,key=lambda c: c[0].bit_length()-1)
        # 预排序：按 (min vertex, length)
        cache={}
        def dfs(idx_floor,covered,total,weight):
            nonlocal S2,S2raw
            if total==k:
                if ecount(covered)==k: S2+=weight; S2raw+=1
                return
            for j,(mask,path) in enumerate(cyc):
                if mask<0: continue
                mn=(mask&-mask).bit_length()-1
                if mn<idx_floor: continue
                if mask&covered: continue
                if total+len(path)>k: continue
                dfs(mn+1,covered|mask,total+len(path),weight*2)
        # 用递归（注意 S2 需按 collections 计数 weighted by 2^{#cycles}，weight 已乘 2 每环）
        S2=0; S2raw=0
        def rec(floor,covered,total,weight):
            nonlocal S2,S2raw
            if total==k:
                if ecount(covered)==k: S2+=weight; S2raw+=1
                return
            # 剪枝：剩余可用顶点数
            for mask,path in cyc:
                mn=(mask&-mask).bit_length()-1
                if mn<floor or (mask&covered) or total+len(path)>k: continue
                rec(mn+1,covered|mask,total+len(path),weight*2)
        rec(0,0,0,1)
        rows.append(dict(n=n,X=Xr,Xpf=len(pfm),S1=S1,S2=S2,S2raw=S2raw,cs=cs,ok=(S1==S2)))
        for c in cs: tot_c[c]=tot_c.get(c,0)+1
    return rows,tot_c

for (n,d,G,seed) in [(12,4,12,41012),(15,4,8,41015)]:
    t0=time.time(); rows,tc=test(n,d,G,seed)
    ok=sum(1 for r in rows if r['ok'])
    print('n=%d d=%d G=%d  identity ok %d/%d   %.1fs'%(n,d,len(rows),ok,len(rows),time.time()-t0))
    print('  S1/S2 sample:',[(r['S1'],r['S2']) for r in rows[:5]])
    print('  2^{c(A)} factor: mean 2^c = %.3f'%(sum(r['S1']/2/max(1,r['Xpf']) for r in rows)/max(1,len(rows))))
    print('  c 分布:',tc)
