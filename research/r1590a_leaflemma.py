# -*- coding: utf-8 -*-
# r1590a_leaflemma.py : R1590-A/B gates (terminal-leaf lemma + full shape pipeline).
#  G1 terminal-leaf lemma: u(G)=C(G'), v(G)=-C(G') with
#     C(G') := #{DF colourings (A',B') of G'=G-leaf: (c_A',c_B')=(2,1), the two
#              non-leaf terminals separated in A'}; role-specific pieces checked.
#  G2 isolated terminal -> (u,v)=(0,0); G3 nonterminal leaf -> (0,0)
#  G4 nonterminal deg2 -> S=2S(G-z) (parallel nb included)
#  G5 nonterminal deg3 -> distinct: sum of 3 smooth graphs; repeated {x,x,y}: 2S((G-z)+xy)
#  G6 pipeline == direct; u+v==0 everywhere (exhaustive n=5 simple + random n=6..9)
#  G7 discrimination (teeth); G8 engine cross-check
# Deterministic xorshift PRNG (fixed seed; non-crypto; reproducibility protocol).
# Result JSON is printed on stdout (caller redirects to logs/ for archival).
import itertools, json, sys

class Rng:
    def __init__(self, seed): self.s = (seed & 0xFFFFFFFF) or 1
    def next(self):
        x = self.s
        x ^= (x << 13) & 0xFFFFFFFF; x ^= x >> 17; x ^= (x << 5) & 0xFFFFFFFF
        self.s = x; return x
    def below(self, k): return self.next() % k
    def choice(self, seq): return seq[self.below(len(seq))]
    def sample(self, seq, k):
        pool=list(seq); out=[]
        for _ in range(k):
            i=self.below(len(pool)); out.append(pool[i]); pool[i]=pool[-1]; pool.pop()
        return out
    def choices(self, seq, k): return [self.choice(seq) for _ in range(k)]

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

def spoly(n, edges):
    """engine 1: (u,v) of S_both on a level-4 graph; edges may repeat (labelled)."""
    m=len(edges); full=(1<<m)-1; u=v=0
    for mask in range(1<<m):
        la=labels_of(n,edges,mask)
        if la is None: continue
        lb=labels_of(n,edges,full^mask)
        if lb is None: continue
        s=SGN.get((t3(la),t3(lb)),0)
        if s==0: continue
        cA=len(set(la)); cB=len(set(lb))
        if (cA,cB)==(3,1): u+=s
        elif (cA,cB)==(2,2): v+=s
        elif (cA,cB)!=(1,3): return None
    return (u,v)

def spoly2(n, edges):
    """engine 2 (independent): recursive edge-by-edge colour enumeration."""
    m=len(edges); full=(1<<m)-1; acc=[0,0]
    def rec(i, mask):
        if i==m:
            la=labels_of(n,edges,mask); lb=labels_of(n,edges,full^mask)
            if la is None or lb is None: return
            s=SGN.get((t3(la),t3(lb)),0)
            if not s: return
            cA=len(set(la)); cB=len(set(lb))
            if (cA,cB)==(3,1): acc[0]+=s
            elif (cA,cB)==(2,2): acc[1]+=s
            elif (cA,cB)!=(1,3): raise AssertionError('layer')
            return
        rec(i+1, mask)
        rec(i+1, mask | (1<<i))
    rec(0,0)
    return (acc[0],acc[1])

def delv(n, edges, z):
    mp=[x for x in range(n) if x!=z]; remap={old:i for i,old in enumerate(mp)}
    return len(mp), [(min(remap[a],remap[b]),max(remap[a],remap[b]))
                     for (a,b) in edges if a!=z and b!=z], remap

def degrees(n, edges):
    d=[0]*n
    for a,b in edges: d[a]+=1; d[b]+=1
    return d

def gen_level4(rng, n, multi=False, force_leaf_at=None):
    m=2*n-4
    pool=[(i,j) for i in range(n) for j in range(i+1,n)]
    for _ in range(600):
        E=rng.choices(pool,k=m) if multi else rng.sample(pool,m)
        if force_leaf_at is not None:
            if degrees(n,E)[force_leaf_at]!=1: continue
        return E
    return None

def leaf_counts(n, edges, leaf):
    """G'=G-leaf (leaf has degree 1). Uniform count C plus role-specific pieces."""
    d=degrees(n,edges); assert d[leaf]==1
    nb=None
    for (a,b) in edges:
        if a==leaf: nb=b
        elif b==leaf: nb=a
    assert nb is not None
    n2,E2,remap=delv(n,edges,leaf)
    p2=remap[nb]
    if leaf==2: U,W=remap[0],remap[1]     # leaf=b -> (u,w)=(g,a)
    elif leaf==1: U,W=remap[0],remap[2]   # leaf=a -> (u,w)=(g,b)
    else: U,W=remap[2],remap[1]           # leaf=g -> (u,w)=(b,a)
    m2=len(E2); C=Pw=Pu=Cu=Cw=Cab=0
    for mask in range(1<<m2):
        la=labels_of(n2,E2,mask)
        if la is None: continue
        lb=labels_of(n2,E2,((1<<m2)-1)^mask)
        if lb is None: continue
        cA=len(set(la)); cB=len(set(lb))
        if (cA,cB)==(2,1):
            if la[U]!=la[W]: C+=1
            if la[p2]==la[W] and la[p2]!=la[U]: Pw+=1
            if la[p2]==la[U] and la[p2]!=la[W]: Pu+=1
        elif (cA,cB)==(1,2):
            if lb[p2]==lb[U] and lb[p2]!=lb[W]: Cu+=1
            if lb[p2]==lb[W] and lb[p2]!=lb[U]: Cw+=1
            if lb[p2]==lb[U] and lb[p2]==lb[W]: Cab+=1
    return dict(C=C,Pw=Pw,Pu=Pu,Cu=Cu,Cw=Cw,Cab=Cab)

def pipeline_shape(n, edges):
    """full reduction chain; every level-4 graph hits exactly one closed case."""
    if any(a==b for (a,b) in edges): return (0,0)   # self-loop: no DF colouring
    d=degrees(n,edges)
    for t in (0,1,2):
        if d[t]==0: return (0,0)                    # isolated terminal
    for t in (0,1,2):
        if d[t]==1:                                 # terminal leaf: direct lemma
            r=leaf_counts(n,edges,t)
            return (r['C'], -r['C'])
    for z in range(3,n):
        if d[z]<=1: return (0,0)                    # non-terminal leaf/isolated
    for z in range(3,n):
        if d[z]==2:
            n2,E2,_=delv(n,edges,z)
            u,v=pipeline_shape(n2,E2)
            return (2*u,2*v)
    for z in range(3,n):
        if d[z]==3:
            zs=sorted([(a if b==z else b) for (a,b) in edges if a==z or b==z])
            n2,E2,remap=delv(n,edges,z)
            if len(set(zs))==3:
                tu=tv=0
                for i,j in itertools.combinations(sorted(set(zs)),2):
                    E3=E2+[(min(remap[i],remap[j]),max(remap[i],remap[j]))]
                    u,v=pipeline_shape(n2,E3)
                    tu+=u; tv+=v
                return (tu,tv)
            if len(set(zs))==1:
                return (0,0)   # 3 parallel edges: pigeonhole cycle, no DF colouring
            xs=[x for x in set(zs) if zs.count(x)==2]
            ys=[x for x in set(zs) if zs.count(x)==1]
            E3=E2+[(min(remap[xs[0]],remap[ys[0]]),max(remap[xs[0]],remap[ys[0]]))]
            u,v=pipeline_shape(n2,E3)
            return (2*u,2*v)
    raise AssertionError('no reduction applied: n=%d E=%s d=%s'%(n,edges,d))

def main():
    rng=Rng(20261023)
    log={}
    g1=dict(tests=0,fail=0,rolefail=0)
    for leaf in (0,1,2):
        for n in (4,5,6,7,8):
            for multi in (False,True):
                for rep in range(12):
                    E=gen_level4(rng,n,multi=multi,force_leaf_at=leaf)
                    if E is None: continue
                    uv=spoly(n,E)
                    if uv is None: continue
                    r=leaf_counts(n,E,leaf)
                    g1['tests']+=1
                    if not (uv[0]==r['C'] and uv[1]==-r['C']):
                        g1['fail']+=1
                        if g1['fail']<=3: print('G1 FAIL',n,leaf,E,uv,r)
                    if leaf==2:   ok2=(-uv[1]==r['Pw']+r['Cu'])
                    elif leaf==1: ok2=(-uv[1]==r['Pw']+r['Pu'])
                    else:         ok2=(-uv[1]==r['Cu']+r['Cw'])
                    if not (ok2 and uv[0]==r['C']):
                        g1['rolefail']+=1
                        if g1['rolefail']<=3: print('G1 ROLE FAIL',n,leaf,E,uv,r)
    log['G1']=g1; print('G1 leaf lemma:',g1)

    g2=dict(tests=0,fail=0); g3=dict(tests=0,fail=0)
    for n in (4,5,6):
        for rep in range(60):
            E=gen_level4(rng,n,multi=True)
            if E is None: continue
            d=degrees(n,E)
            if any(d[t]==0 for t in (0,1,2)):
                g2['tests']+=1
                if spoly(n,E)!=(0,0): g2['fail']+=1
            if any(d[z]==1 for z in range(3,n)):
                g3['tests']+=1
                if spoly(n,E)!=(0,0): g3['fail']+=1
    log['G2']=g2; log['G3']=g3
    print('G2 isolated terminal:',g2); print('G3 nonterminal leaf:',g3)

    g4=dict(tests=0,fail=0); g5=dict(tests=0,fail=0,fail_rep=0)
    for n in (5,6,7):
        for rep in range(200):
            E=gen_level4(rng,n,multi=True)
            if E is None: continue
            d=degrees(n,E)
            for z in range(3,n):
                if d[z]==2:
                    n2,E2,_=delv(n,E,z)
                    w=spoly(n2,E2)
                    if w is None: continue
                    g4['tests']+=1
                    if spoly(n,E)!=(2*w[0],2*w[1]): g4['fail']+=1
                elif d[z]==3:
                    zs=sorted([(a if b==z else b) for (a,b) in E if a==z or b==z])
                    n2,E2,remap=delv(n,E,z)
                    if len(set(zs))==3:
                        tu=tv=0; okk=True
                        for i,j in itertools.combinations(sorted(set(zs)),2):
                            E3=E2+[(min(remap[i],remap[j]),max(remap[i],remap[j]))]
                            w=spoly(n2,E3)
                            if w is None: okk=False; break
                            tu+=w[0]; tv+=w[1]
                        if not okk: continue
                        g5['tests']+=1
                        if spoly(n,E)!=(tu,tv): g5['fail']+=1
                    elif len(set(zs))==1:
                        g5['tests']+=1
                        if spoly(n,E)!=(0,0): g5['fail_rep']+=1
                    else:
                        xs=[x for x in set(zs) if zs.count(x)==2]
                        ys=[x for x in set(zs) if zs.count(x)==1]
                        E3=E2+[(min(remap[xs[0]],remap[ys[0]]),
                                max(remap[xs[0]],remap[ys[0]]))]
                        w=spoly(n2,E3)
                        if w is None: continue
                        g5['tests']+=1
                        if spoly(n,E)!=(2*w[0],2*w[1]): g5['fail_rep']+=1
    log['G4']=g4; log['G5']=g5
    print('G4 deg2:',g4); print('G5 deg3 (distinct/repeated):',g5)

    g6=dict(tests=0,shape_fail=0,pipe_fail=0)
    pool=[(i,j) for i in range(5) for j in range(i+1,5)]
    for E in itertools.combinations(pool,6):
        uv=spoly(5,list(E)); assert uv is not None
        g6['tests']+=1
        if uv[0]+uv[1]!=0: g6['shape_fail']+=1
        if pipeline_shape(5,list(E))!=uv: g6['pipe_fail']+=1
    for n in (6,7,8,9):
        for rep in range(60):
            E=gen_level4(rng,n,multi=(rep%2==0))
            if E is None: continue
            uv=spoly(n,E)
            if uv is None: continue
            g6['tests']+=1
            if uv[0]+uv[1]!=0:
                g6['shape_fail']+=1; print('SHAPE FAIL',n,E,uv)
            if pipeline_shape(n,E)!=uv:
                g6['pipe_fail']+=1; print('PIPE FAIL',n,E)
    log['G6']=g6; print('G6 pipeline/exhaustive:',g6)

    disc=0; mism=0
    for rep in range(300):
        n=rng.choice([4,5,6])
        E=gen_level4(rng,n,multi=True,force_leaf_at=2)
        if E is None or degrees(n,E)[2]!=1: continue
        uv=spoly(n,E)
        if uv is None: continue
        nb=None
        for (a,b) in E:
            if a==2: nb=b
            elif b==2: nb=a
        n2,E2,remap=delv(n,E,2); U,W=remap[0],remap[1]
        m2=len(E2); wrong=0
        for mask in range(1<<m2):
            la=labels_of(n2,E2,mask); lb=labels_of(n2,E2,((1<<m2)-1)^mask)
            if la is None or lb is None: continue
            if len(set(la))==2 and len(set(lb))==1 and la[U]==la[W]: wrong+=1
        if wrong!=uv[0]: mism+=1
        disc+=1
    log['G7']=dict(tests=disc,wrong_counter_mismatches=mism)
    print('G7 discrimination:',log['G7'])

    g8=dict(tests=0,fail=0)
    for rep in range(150):
        n=rng.choice([4,5,6,7])
        E=gen_level4(rng,n,multi=True)
        if E is None: continue
        a=spoly(n,E); b=spoly2(n,E)
        g8['tests']+=1
        if a!=b: g8['fail']+=1
    log['G8']=g8; print('G8 engine cross-check:',g8)

    ok=(g1['fail']==0 and g1['rolefail']==0 and g2['fail']==0 and g3['fail']==0
        and g4['fail']==0 and g5['fail']==0 and g5['fail_rep']==0
        and g6['shape_fail']==0 and g6['pipe_fail']==0
        and log['G7']['wrong_counter_mismatches']>0 and g8['fail']==0)
    log['verdict']='PASS' if ok else 'FAIL'
    print('VERDICT:',log['verdict'])
    print('JSON_BEGIN')
    print(json.dumps(log,ensure_ascii=False))
    print('JSON_END')

if __name__=='__main__':
    main()
