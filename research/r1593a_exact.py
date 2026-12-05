# -*- coding: utf-8 -*-
# r1593a_exact.py : verify the exact identity N2 == M1 (leaf at g) via the
# color-swap involution, and S == -M3; probe analogous exact identities for
# leaf=a / leaf=b pieces (report all piece counts). Levels 5..8, n=4..8.
# Deterministic xorshift; JSON on stdout.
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

def delv(n, edges, z):
    mp=[x for x in range(n) if x!=z]; remap={old:i for i,old in enumerate(mp)}
    return len(mp), [(min(remap[a],remap[b]),max(remap[a],remap[b]))
                     for (a,b) in edges if a!=z and b!=z], remap

def degrees(n, edges):
    d=[0]*n
    for a,b in edges: d[a]+=1; d[b]+=1
    return d

def pieces(n, edges, leaf):
    d=degrees(n,edges); assert d[leaf]==1
    nb=None
    for (a,b) in edges:
        if a==leaf: nb=b
        elif b==leaf: nb=a
    n2,E2,rm=delv(n,edges,leaf)
    p=rm[nb]
    if leaf==2: U,W=rm[0],rm[1]
    elif leaf==1: U,W=rm[0],rm[2]
    else:        U,W=rm[2],rm[1]
    m2=len(E2)
    P=dict(pos=0, M1=0, M3=0, N1=0, N1u=0, N1w=0, N3=0,
           tau_pos=0, tau_M1=0, extra=0)
    for mask in range(1<<m2):
        la=labels_of(n2,E2,mask)
        if la is None: continue
        lb=labels_of(n2,E2,((1<<m2)-1)^mask)
        if lb is None: continue
        pa_u=la[p]==la[U]; pa_w=la[p]==la[W]
        pb_u=lb[p]==lb[U]; pb_w=lb[p]==lb[W]
        sepA=la[U]!=la[W]; togA=not sepA
        togB=lb[U]==lb[W]
        # uniform pos
        if sepA and pb_u and pb_w: P['pos']+=1
        # leaf=g pieces
        if togA and not pa_u: P['M1']+=1
        if togA and not (pb_u and pb_w): P['M3']+=1
        # leaf=a pieces (u=g,w=b)
        if pa_u and not pa_w and togB: P['N1u']+=1
        if pa_w and not pa_u: P['N1w']+=1
        # leaf=b pieces (u=g,w=a)
        if pa_w and not pa_u: P['N1']+=1
        if togA and pb_u and not pb_w: P['N3']+=1
        # tau check for leaf=g: tau(pos) == M1 as SETS
        # tau(mask) = complement; verify membership directly
        comp=((1<<m2)-1)^mask
        lac=labels_of(n2,E2,comp); lbc=labels_of(n2,E2,mask)
        if lac is not None and lbc is not None:
            ta = lac[U]==lac[W]
            np = not (lbc[p]==lbc[U]==lbc[W])
            if sepA and pb_u and pb_w:
                if ta and np: P['tau_pos']+=1
                else: P['extra']+=1
    return P

def main():
    rng=Rng(20261106)
    out=dict(tests=0, id_pos_M1_fail=0, id_S_fail=0, role_note={})
    role_stats={0:dict(t=0,f1=0,fS=0),1:dict(t=0,f1=0,fS=0),2:dict(t=0,f1=0,fS=0)}
    for leaf in (0,1,2):
        for n in (4,5,6,7,8):
            for D in (5,6,7,8):
                m=2*n-D
                if m<1: continue
                for rep in range(14):
                    pool=[(i,j) for i in range(n) for j in range(i+1,n)]
                    E=[rng.choice(pool) for _ in range(m)]
                    d=degrees(n,E)
                    if d[leaf]!=1 or any(a==b for (a,b) in E): continue
                    S=S6(n,E)
                    P=pieces(n,E,leaf)
                    out['tests']+=1
                    role_stats[leaf]['t']+=1
                    # exact identity checks
                    if leaf==0:
                        ok1 = P['pos']==P['M1']
                        okS = S == -P['M3']
                    elif leaf==1:
                        ok1 = P['pos']==P['N1u']+P['N1w']
                        okS = S == P['pos']-P['N1u']-P['N1w']
                    else:
                        ok1 = P['pos']==P['N1']+P['N3']
                        okS = S == P['pos']-P['N1']-P['N3']
                    if not ok1:
                        role_stats[leaf]['f1']+=1
                        if role_stats[leaf]['f1']<=3:
                            print('POS!=NEGPIECES',leaf,n,E,S,P)
                    if not okS:
                        role_stats[leaf]['fS']+=1
                        if role_stats[leaf]['fS']<=3:
                            print('S MISMATCH',leaf,n,E,S,P)
                    # tau-set check (leaf=g): tau(pos) == M1 exactly
                    if leaf==0 and (P['tau_pos']!=P['pos'] or P['extra']!=0):
                        if role_stats[leaf]['f1']<=3:
                            print('TAU SET FAIL',n,E,P)
    print('tests',out['tests'])
    print('role stats',role_stats)
    print('JSON_BEGIN')
    print(json.dumps(dict(tests=out['tests'],role_stats=role_stats),ensure_ascii=False))
    print('JSON_END')

if __name__=='__main__':
    main()
