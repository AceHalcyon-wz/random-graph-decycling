# -*- coding: utf-8 -*-
# r1591a_climb_probe.py : GAP-61 probe -- structural characterisation of
# "good" climbing edges (S(U+e) >= S(U)) on level D>=5 three-terminal multigraphs.
# Outputs: per-level sign stats of S; per-graph good-edge feature table; failure
# rates of candidate structural rules R1..R5. Deterministic xorshift PRNG.
# Result JSON printed on stdout (caller redirects to logs/ for archival).
import itertools, json

class Rng:
    def __init__(self, seed): self.s = (seed & 0xFFFFFFFF) or 1
    def next(self):
        x = self.s
        x ^= (x << 13) & 0xFFFFFFFF; x ^= x >> 17; x ^= (x << 5) & 0xFFFFFFFF
        self.s = x; return x
    def below(self, k): return self.next() % k
    def choice(self, seq): return seq[self.below(len(seq))]

SGN = {('S','I'):1,('P','T1'):-1,('P','T2'):-1,('T1','T2'):-1}

def labels_of(n, edges, mask):
    par = list(range(n))
    def find(a):
        while par[a] != a:
            par[a] = par[par[a]]; a = par[a]
        return a
    for i,(u,v) in enumerate(edges):
        if (mask>>i)&1:
            ru,rv = find(u),find(v)
            if ru==rv: return None
            par[ru]=rv
    mp={}; out=[0]*n
    for x in range(n):
        r=find(x)
        if r not in mp: mp[r]=len(mp)
        out[x]=mp[r]
    return out

def t3(la):
    a,b,c = la[0],la[1],la[2]
    if a==b==c: return 'I'
    if a==b: return 'T1'
    if a==c: return 'T2'
    if b==c: return 'P'
    return 'S'

def Sval(n, edges):
    """§9 S-functional: signed sum over double-forest colourings (typed sgn)."""
    m=len(edges); full=(1<<m)-1; s=0
    for mask in range(1<<m):
        la=labels_of(n,edges,mask)
        if la is None: continue
        lb=labels_of(n,edges,full^mask)
        if lb is None: continue
        s+=SGN.get((t3(la),t3(lb)),0)
    return s

def degrees(n, edges):
    d=[0]*n
    for a,b in edges: d[a]+=1; d[b]+=1
    return d

def main():
    rng=Rng(20261024)
    log=dict(graphs=0, S_le0=0, S_gt0=0, S_max=0)
    feat={'TT':0,'TN':0,'NN':0}
    rules={k:dict(graphs=0,fail=0) for k in
           ('all_good','R_minterm','R_NN','R_TN','R_maxdegsum','R_common','R_nocommon')}
    samples=[]
    for n in (5,6,7,8):
        for D in (5,6,7):
            m=2*n-D
            if m<0 or m>n*(n-1)//2: continue
            for rep in range(30):
                pool=[(i,j) for i in range(n) for j in range(i+1,n)]
                E=[rng.choice(pool) for _ in range(m)]
                if any(a==b for (a,b) in E): continue
                SU=Sval(n,E)
                log['graphs']+=1
                if SU<=0: log['S_le0']+=1
                else: log['S_gt0']+=1
                log['S_max']=max(log['S_max'],SU)
                d=degrees(n,E)
                eset=set(E)
                nonedges=[(i,j) for i in range(n) for j in range(i+1,n) if (i,j) not in eset]
                if not nonedges: continue
                good=[]
                for e in nonedges:
                    S2=Sval(n,E+[e])
                    if S2>=SU: good.append(e)
                if not good:
                    samples.append(('NOGOOD',n,D,E,SU)); continue
                for (i,j) in good[:1]:
                    t=(('T' if i<3 else 'N')+('T' if j<3 else 'N'))
                    feat[t]+=1
                # rule checks
                def check(sel):
                    return any(e in good for e in sel(nonedges))
                rules['all_good']['graphs']+=1
                if len(good)!=len(nonedges): rules['all_good']['fail']+=1
                mt=[t for t in (0,1,2) if d[t]==min(d[0],d[1],d[2])]
                sel_R1=[e for e in nonedges if e[0] in mt or e[1] in mt]
                rules['R_minterm']['graphs']+=1
                if sel_R1 and not check(lambda _,s=sel_R1: s): rules['R_minterm']['fail']+=1
                sel_R2=[e for e in nonedges if e[0]>=3 and e[1]>=3]
                rules['R_NN']['graphs']+=1
                if sel_R2 and not check(lambda _,s=sel_R2: s): rules['R_NN']['fail']+=1
                sel_R3=[e for e in nonedges if (e[0]<3)!=(e[1]<3)]
                rules['R_TN']['graphs']+=1
                if sel_R3 and not check(lambda _,s=sel_R3: s): rules['R_TN']['fail']+=1
                mx=max(d[i]+d[j] for (i,j) in nonedges)
                sel_R4=[e for e in nonedges if d[e[0]]+d[e[1]]==mx]
                rules['R_maxdegsum']['graphs']+=1
                if sel_R4 and not check(lambda _,s=sel_R4: s): rules['R_maxdegsum']['fail']+=1
                nbr=[set() for _ in range(n)]
                for (a,b) in E: nbr[a].add(b); nbr[b].add(a)
                com=[e for e in nonedges if nbr[e[0]]&nbr[e[1]]]
                nocom=[e for e in nonedges if not (nbr[e[0]]&nbr[e[1]])]
                rules['R_common']['graphs']+=1
                if com and not check(lambda _,s=com: s): rules['R_common']['fail']+=1
                rules['R_nocommon']['graphs']+=1
                if nocom and not check(lambda _,s=nocom: s): rules['R_nocommon']['fail']+=1
    log['first_good_feature']=feat
    log['rules']=rules
    log['no_good_samples']=samples[:10]
    print('JSON_BEGIN')
    print(json.dumps(log,ensure_ascii=False))
    print('JSON_END')

if __name__=='__main__':
    main()
