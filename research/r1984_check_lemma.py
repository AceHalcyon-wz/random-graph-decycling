# -*- coding: utf-8 -*-
# r1984_check_lemma.py : 直接验证「三角块结构引理」
# 引理：固定三角 T，X_T := #{A∈PF_k: 唯一环=T} = #{S ⊂ V\T : |S|=k-3, G[S] 是森林,
#        且 G[S] 每个连通分量恰有一条边接到 T}（附着边总数=分量数 c，e(A)=|A| 自动成立）
import json,sys,itertools,time
sys.stdout.reconfigure(encoding='utf-8')
exec(open(r'D:/Users/15272/Desktop/AI4MATH/research/r1930_olap.py',encoding='utf-8').read().split('def pair_hist')[0])

def comps_of(A,adj):
    rem=A; c=0; cyc=0
    while rem:
        c+=1; lb=rem&-rem; v=lb.bit_length()-1; rem^=lb; st=[v]
        while st:
            x=st.pop(); w=adj[x]&rem
            while w:
                l2=w&(-w); u=l2.bit_length()-1; w^=l2; rem^=1<<u; st.append(u)
    if c==1:
        rem2=A; changed=True
        while changed:
            changed=False
            w=rem2
            while w:
                l2=w&(-w); x=l2.bit_length()-1; w^=l2
                if bin(adj[x]&rem2).count('1')<=1: rem2^=1<<x; changed=True
        cyc=rem2
    return c,cyc

def triangles(adj,n):
    out=[]
    for a in range(n):
        for b in range(a+1,n):
            if not (adj[a]>>b)&1: continue
            for c in range(b+1,n):
                if (adj[a]>>c)&1 and (adj[b]>>c)&1: out.append((a,b,c))
    return out

def attached_forest_count(adj,n,T,k,tmask):
    rest=[v for v in range(n) if not (tmask>>v)&1]
    need=k-3
    if need<0: return 0
    cnt=0
    for S in itertools.combinations(rest,need):
        sm=0
        for v in S: sm|=1<<v
        parent=list(range(n))
        def find(x):
            while parent[x]!=x:
                parent[x]=parent[parent[x]]; x=parent[x]
            return x
        ok=True
        for i,u in enumerate(S):
            for v in S[i+1:]:
                if (adj[u]>>v)&1:
                    ru,rv=find(u),find(v)
                    if ru==rv: ok=False; break
                    parent[ru]=rv
            if not ok: break
        if not ok: continue
        comp={}
        for v in S: comp.setdefault(find(v),[]).append(v)
        good=True
        for r,vs in comp.items():
            ec=sum(bin(adj[v]&tmask).count('1') for v in vs)
            if ec!=1: good=False; break
        if good: cnt+=1
    return cnt

def main():
    PTS=[(12,4,60,77012),(15,4,60,77015),(18,4,40,77018),(21,4,25,77021)]
    out=[]
    for n,d,G,seed in PTS:
        rng=Rng(seed); k=n*d//(2*d-2); t0=time.time()
        nchk=0; bad=0; maxdiff=0; nontri=0; zs=[]; gdone=0; misses=0
        while gdone<G:
            e=sample_dregular(n,d,rng,500)
            if e is None: continue
            Xr,pfm=scan_pf(n,d,e,k)
            adj=[0]*n
            for a,b in e: adj[a]|=1<<b; adj[b]|=1<<a
            blocks={}
            for A in pfm:
                c,cyc=comps_of(A,adj)
                if c==1: blocks[cyc]=blocks.get(cyc,0)+1
            tris=triangles(adj,n); trmasks={sum(1<<v for v in T):T for T in tris}
            for v in blocks:
                if v not in trmasks: nontri+=1
            for tm in trmasks:
                if bin(tm).count('1')!=3: continue
                got=blocks.get(tm,0)
                if got==0:
                    zs.append(0); misses+=1
                    continue
                zs.append(got)
            gdone+=1
        # 只对非零点做完整 lemma 验证（零点的 pred 需完整枚举，这里也抽 12 个零点验证）
        gdone=0; checked=0; badn=0; maxd=0; zero_checked=0; zero_bad=0
        rng2=Rng(seed+90000)
        while gdone<G:
            e=sample_dregular(n,d,rng2,500)
            if e is None: continue
            Xr,pfm=scan_pf(n,d,e,k)
            adj=[0]*n
            for a,b in e: adj[a]|=1<<b; adj[b]|=1<<a
            blocks={}
            for A in pfm:
                c,cyc=comps_of(A,adj)
                if c==1: blocks[cyc]=blocks.get(cyc,0)+1
            tris=triangles(adj,n)
            for T in tris:
                tm=sum(1<<v for v in T)
                got=blocks.get(tm,0); pred=attached_forest_count(adj,n,T,k,tm)
                if got>0:
                    checked+=1
                    if got!=pred: badn+=1; maxd=max(maxd,abs(got-pred))
                elif zero_checked<12:
                    zero_checked+=1
                    if pred!=0: zero_bad+=1; maxd=max(maxd,abs(pred))
            gdone+=1
        rec=dict(n=n,d=d,k=k,G=gdone,nonzero_checked=checked,bad=badn,maxdiff=maxd,
                 zero_checked=zero_checked,zero_bad=zero_bad,
                 nontri_block_keys=nontri,nz=len(zs),mean=(sum(zs)/len(zs) if zs else 0),
                 mx=(max(zs) if zs else 0),secs=round(time.time()-t0,1))
        print(json.dumps(rec,ensure_ascii=False)); out.append(rec)
    json.dump(out,open('D:/Users/15272/Desktop/AI4MATH/logs/r1984_lemma.json','w'),ensure_ascii=False)
main()
