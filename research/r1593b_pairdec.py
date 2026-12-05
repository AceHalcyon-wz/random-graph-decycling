# -*- coding: utf-8 -*-
# r1593b_pairdec.py : verify the pair decomposition
#   S_q = N_SI - K - A_q - 2 B_q      (q = distinguished pairing ab/ga/gb)
# where colourings are grouped into colour-swap pairs; N_SI = #{(S,I)-pairs},
# K = #{pairs with two distinct nontrivial pairings}, A_q = #{pairs {q,S}},
# B_q = #{pairs {q,q}}. Test vs direct S6 for all three labellings, and test
# the stronger conjecture N_SI <= K. Levels 4..8, n=4..8, simple+multi.
import json

class Rng:
    def __init__(self, seed): self.s = (seed & 0xFFFFFFFF) or 1
    def next(self):
        x = self.s
        x ^= (x << 13) & 0xFFFFFFFF; x ^= x >> 17; x ^= (x << 5) & 0xFFFFFFFF
        self.s = x; return x
    def below(self, k): return self.next() % k
    def choice(self, seq): return seq[self.below(len(seq))]

SGN6 = {('S','I'):1,('P','T1'):-1,('P','T2'):-1,('T1','T2'):-1,('P','S'):-1,('P','P'):-1}
SGN6b = {('I','S'):0,('T1','P'):0,('T2','P'):0,('T2','T1'):0,('S','P'):0,('P','P'):-1}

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

def S6(n, edges):
    m=len(edges); full=(1<<m)-1; s=0
    for mask in range(1<<m):
        la=labels_of(n,edges,mask)
        if la is None: continue
        lb=labels_of(n,edges,full^mask)
        if lb is None: continue
        s+=SGN6.get((t3(la),t3(lb)),0)
    return s

def pair_classes(n, edges):
    """count colour-swap pairs by unordered type-pair (tA,tB) with tA<=tB lexicographic on canonical order; return dict."""
    m=len(edges); full=(1<<m)-1
    order={'I':0,'S':1,'T1':2,'T2':3,'P':4}
    seen=set(); cnt={}
    for mask in range(1<<m):
        if mask in seen: continue
        la=labels_of(n,edges,mask)
        if la is None: continue
        lb=labels_of(n,edges,full^mask)
        if lb is None: continue
        seen.add(mask); seen.add(full^mask)
        ta,tb=t3(la),t3(lb)
        key=tuple(sorted((ta,tb),key=lambda x:order[x]))
        cnt[key]=cnt.get(key,0)+1
    return cnt

def main():
    rng=Rng(20261107)
    out=dict(tests=0,dec_fail=0,strong_fail=0,strong_margin_min=None)
    NSI_le_K=0; NSI_gt_K=0
    for n in (4,5,6,7,8):
        for D in (4,5,6,7,8):
            m=2*n-D
            if m<1 or m>n*(n-1)//2: continue
            for rep in range(16):
                pool=[(i,j) for i in range(n) for j in range(i+1,n)]
                E=[rng.choice(pool) for _ in range(m)]
                if any(a==b for (a,b) in E): continue
                pc=pair_classes(n,E)
                NSI=pc.get(('I','S'),0)
                K=(pc.get(('T1','P'),0)+pc.get(('T2','P'),0)+pc.get(('T1','T2'),0))
                A={'P':pc.get(('S','P'),0),'T1':pc.get(('S','T1'),0),'T2':pc.get(('S','T2'),0)}
                B={'P':pc.get(('P','P'),0),'T1':pc.get(('T1','T1'),0),'T2':pc.get(('T2','T2'),0)}
                # S with distinguished pairing q: q='P' -> terminals (g,a,b)=(0,1,2)
                out['tests']+=1
                if NSI>K: NSI_gt_K+=1
                else: NSI_le_K+=1
                mg=K-NSI
                if out['strong_margin_min'] is None or mg<out['strong_margin_min']:
                    out['strong_margin_min']=mg
                # labelling 1: (g,a,b)=(0,1,2): distinguished pairing = ab = P
                S1=S6(n,E)
                pred1=NSI-K-A['P']-2*B['P']
                # labelling 2: (g,a,b)=(0,2,1): a<->b: pairings rename: ab->ab? roles: g=0,a=2,b=1:
                #   P={a,b}={2,1}=same pair {1,2}: P stays P?? pair {a,b} = {2,1} same as {1,2}!
                #   T1={g,a}={0,2} (was T2), T2={g,b}={0,1} (was T1)
                #   -> distinguished pairing for labelling2 = 'P' again!
                # labelling with g=1: (g,a,b)=(1,0,2): P={0,2}=old T2; T1={1,0}=old? pair {0,1}; T2={1,2}
                #   distinguished q = old 'T2'
                # permute terminals via relabel map: compute S directly for two extra labellings
                def S_with(g,a,b):
                    # relabel so that vertex g->0, a->1, b->2
                    mp={g:0,a:1,b:2}
                    rest=[v for v in range(n) if v not in (g,a,b)]
                    for i,v in enumerate(rest): mp[v]=3+i
                    E2=[(min(mp[x],mp[y]),max(mp[x],mp[y])) for (x,y) in E]
                    return S6(n,E2)
                # q = P corresponds to labelling (0,1,2); q=T1 (distinguished {g,a}) -> need pairing
                # {a,b} = {0,2}... choose labelling g=1,a=0,b=2: {a,b}={0,2} = old T2 pairing
                S2=S_with(1,0,2)   # distinguished pairing = {0,2} = 'T2' in original labels
                pred2=NSI-K-A['T2']-2*B['T2']
                S3=S_with(1,2,0)   # {a,b}={2,0} = 'T2'? a=2,b=0 -> {0,2} again.. use g=2,a=0,b=1: {a,b}={0,1}='T1'
                S3=S_with(2,0,1)
                pred3=NSI-K-A['T1']-2*B['T1']
                if (S1,S2,S3)!=(pred1,pred2,pred3):
                    out['dec_fail']+=1
                    if out['dec_fail']<=4:
                        print('DECFAIL',n,E,(S1,S2,S3),(pred1,pred2,pred3),pc)
    out['NSI_le_K']=NSI_le_K; out['NSI_gt_K']=NSI_gt_K
    print(out)
    print('JSON_BEGIN')
    print(json.dumps(out,ensure_ascii=False))
    print('JSON_END')

if __name__=='__main__':
    main()
