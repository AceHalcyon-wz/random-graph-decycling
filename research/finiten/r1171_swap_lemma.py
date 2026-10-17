# -*- coding: utf-8 -*-
"""R1171-A 门：单交换引理（swap lemma）全枚举核验。
引理：A 为拟森林、u∉A、N_A(u)={y1,y2} 且 y1,y2 落在 G[A] 的**不同**分量 ⟹ A\{yi}∪{u} (i=1,2) 均为拟森林。
      若 y1,y2 落在**同一**分量 Y 且至少一个落在 Y 的圈上 ⟹ 删该圈上邻居亦成立。
门：n<=6 全部图 × 全部 A（拟森林）× 全部 u，逐例枚举，统计违例。
"""
import itertools, sys

def pf_ok(n, adj, S):
    Sset = set(S); seen = set()
    for s in S:
        if s in seen: continue
        comp = []; st=[s]; seen.add(s)
        while st:
            x=st.pop(); comp.append(x)
            for y in adj[x]:
                if y in Sset and y not in seen: seen.add(y); st.append(y)
        cs = sum(1 for u in comp for v in adj[u] if v in Sset and u<v)
        if cs > len(comp): return False
    return True

def comps_and_cyc(n, adj, S):
    """返回 {vertex: comp_id} 与每个分量的圈顶点集合。"""
    Sset=set(S); cid={}; cyc={}; k=0
    for s in S:
        if s in cid: continue
        comp=[]; st=[s]; cid[s]=k
        while st:
            x=st.pop(); comp.append(x)
            for y in adj[x]:
                if y in Sset and y not in cid: cid[y]=k; st.append(y)
        # 圈顶点 = 该分量中删去后仍连通 且 e-1 = v-1 的? 简化：用 2-核
        core=set(comp)
        changed=True
        while changed:
            changed=False
            for x in list(core):
                d=sum(1 for y in adj[x] if y in core)
                if d<=1: core.discard(x); changed=True
        cyc[k]=core
        k+=1
    return cid, cyc

def run(nmax):
    bad_div=0; bad_same=0; tested_div=0; tested_same=0; examples=[]
    for n in range(3, nmax+1):
        edges=list(itertools.combinations(range(n),2))
        for mask in range(1<<len(edges)):
            adj=[set() for _ in range(n)]
            for i,(u,v) in enumerate(edges):
                if mask>>i&1: adj[u].add(v); adj[v].add(u)
            pf=[S for k in range(n+1) for S in itertools.combinations(range(n),k) if pf_ok(n,adj,S)]
            kmax=max(len(S) for S in pf)
            for A in pf:
                if len(A)!=kmax: continue
                Aset=set(A)
                cid,cyc=comps_and_cyc(n,adj,A)
                for u in range(n):
                    if u in Aset: continue
                    nb=[y for y in adj[u] if y in Aset]
                    if len(nb)!=2: continue
                    y1,y2=nb
                    if cid[y1]!=cid[y2]:
                        tested_div+=1
                        for y in nb:
                            Ap=[x for x in A if x!=y]+[u]
                            if not pf_ok(n,adj,Ap):
                                bad_div+=1
                                if len(examples)<3: examples.append((n,sorted(A),u,nb,y,'div'))
                    else:
                        oncyc=[y for y in nb if y in cyc[cid[y]]]
                        if oncyc:
                            tested_same+=1
                            y=oncyc[0]
                            Ap=[x for x in A if x!=y]+[u]
                            if not pf_ok(n,adj,Ap):
                                bad_same+=1
                                if len(examples)<3: examples.append((n,sorted(A),u,nb,y,'same'))
    print('divergent-component swaps: tested %d, violations %d'%(tested_div,bad_div))
    print('same-component(cycle) swaps: tested %d, violations %d'%(tested_same,bad_same))
    print('examples:',examples)

if __name__=='__main__':
    run(int(sys.argv[1]) if len(sys.argv)>1 else 6)
