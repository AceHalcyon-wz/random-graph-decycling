# -*- coding: utf-8 -*-
# r1986_check_lemma2.py : 结构引理的一般长度版验证（任意环长 l>=3）
# 命题：X_T = #{S ⊂ V\T : |S|=k-l, G[S] 是森林, 每个分量恰有一条边接到 T}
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
            changed=False; w=rem2
            while w:
                l2=w&(-w); x=l2.bit_length()-1; w^=l2
                if bin(adj[x]&rem2).count('1')<=1: rem2^=1<<x; changed=True
        cyc=rem2
    return c,cyc
def attached(adj,n,tmask,l,k):
    rest=[v for v in range(n) if not (tmask>>v)&1]; need=k-l
    if need<0 or need>len(rest): return 0
    cnt=0
    for S in itertools.combinations(rest,need):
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
            if sum(bin(adj[v]&tmask).count('1') for v in vs)!=1: good=False; break
        if good: cnt+=1
    return cnt
PTS=[(12,4,40,88012,6),(15,4,40,88015,6),(18,4,25,88018,5)]
out=[]
for n,d,G,seed,lmax in PTS:
    rng=Rng(seed); k=n*d//(2*d-2); t0=time.time()
    checked=0; bad=0; maxd=0; zeros=0; zbad=0
    gdone=0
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
        for tm,got in blocks.items():
            l=bin(tm).count('1')
            if l>lmax: continue
            pred=attached(adj,n,tm,l,k)
            checked+=1
            if got!=pred: bad+=1; maxd=max(maxd,abs(got-pred))
        gdone+=1
    print(json.dumps(dict(n=n,d=d,k=k,G=gdone,checked=checked,bad=bad,maxdiff=maxd,secs=round(time.time()-t0,1)),ensure_ascii=False))
    out.append(dict(n=n,d=d,k=k,G=gdone,checked=checked,bad=bad,maxdiff=maxd))
json.dump(out,open('D:/Users/15272/Desktop/AI4MATH/logs/r1986_lemma2.json','w'),ensure_ascii=False)
print('DONE')
