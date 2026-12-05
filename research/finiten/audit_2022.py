"""R2022 audit: doc integrity + re-verification of the MTP-arc gates."""
import io, random, sys
from collections import defaultdict
sys.path.insert(0, '.')
import mtp_2012 as M
import port_2014 as PP
import monotone_2021 as MO

import glob, os as _os
_cands = sorted(glob.glob(_os.path.join('..','..','*.md')), key=_os.path.getsize)
DOC = _cands[-1]

def doc_checks():
    t = io.open(DOC, 'r', encoding='utf-8', newline='').read()
    out = {}
    out['lines'] = t.count('\n') + 1
    out['bytes'] = len(t.encode('utf-8'))
    out['pipes'] = t.count('|')
    out['dd_parity'] = t.count('$$') % 2
    out['at'] = t.count('@@')
    out['cr'] = t.count('\r')
    out['latest'] = t.split('\n')[6][:40]
    out['stats_line_ok'] = ('文档统计：%d 行 / %d B。' % (out['lines'], out['bytes'])) in t
    out['n_block'] = t.count('**R2')
    out['D320'] = t.count('D-320')
    out['R2021'] = t.count('R2021-A')
    return out, t

def deg2_case(n, E, ie, jf):
    D = M.delta_multivar(n, E, ie, jf)
    # H = G - v
    e1, e2 = E[ie], E[jf]
    com = set(e1) & set(e2)
    v = next(iter(com))
    u = e1[0] if e1[1] == v else e1[1]
    w = e2[0] if e2[1] == v else e2[1]
    remap = [x for x in range(n) if x != v]; idx = {x: i for i, x in enumerate(remap)}
    H = [(idx[a], idx[b]) for (a, b) in E if a != v and b != v]
    nH = len(remap)
    def Zp(nn, EE):
        o = defaultdict(int)
        for m in M.forests_masks(nn, EE):
            o[tuple((m >> i) & 1 for i in range(len(EE)))] += 1
        return dict(o)
    ZH = Zp(nH, H)
    RH = defaultdict(int)
    for m in M.forests_masks(nH, H):
        par = list(range(nH))
        def find(z):
            while par[z] != z:
                par[z] = par[par[z]]; z = par[z]
            return z
        for i, (a, b) in enumerate(H):
            if (m >> i) & 1:
                ra, rb = find(a), find(b)
                if ra != rb: par[ra] = rb
        if find(idx[u]) == find(idx[w]):
            RH[tuple((m >> i) & 1 for i in range(len(H)))] += 1
    pred = defaultdict(int)
    for ka, va in ZH.items():
        for kb, vb in RH.items():
            pred[tuple(x + y for x, y in zip(ka, kb))] += va * vb
    return dict(D) == dict(pred)

def main():
    out, t = doc_checks()
    print('doc:', {k: out[k] for k in ['lines','bytes','pipes','dd_parity','at','cr','stats_line_ok','n_block']})
    print('latest:', out['latest'], '| D-320 count', out['D320'], '| R2021-A', out['R2021'])
    # deg-2 theorem
    tests = [('C4', 4, [(0,1),(1,2),(2,3),(3,0)]), ('C5', 5, [(i,(i+1)%5) for i in range(5)]),
             ('C6', 6, [(i,(i+1)%6) for i in range(6)]),
             ('K4+2', 5, [(0,1),(0,2),(0,3),(1,2),(1,3),(2,3),(0,4),(1,4)])]
    ok = tot = 0
    for nm, n, E in tests:
        deg = defaultdict(int)
        for (a,b) in E: deg[a]+=1; deg[b]+=1
        for v in range(n):
            if deg[v]!=2: continue
            inc=[i for i,(a,b) in enumerate(E) if a==v or b==v]
            tot += 1
            ok += deg2_case(n,E,inc[0],inc[1])
    print('deg-2 closed form:', ok, '/', tot)
    # quotient identity (reuse quick inline)
    def Zpoly(n,E):
        o=defaultdict(int)
        for m in M.forests_masks(n,E): o[tuple((m>>i)&1 for i in range(len(E)))]+=1
        return dict(o)
    rng=random.Random(31); qok=qtot=0
    for _ in range(40):
        n=rng.randint(4,6)
        allp=[(a,b) for a in range(n) for b in range(a+1,n)]
        E=rng.sample(allp, rng.randint(n-1,min(len(allp),n+2)))
        u,w=rng.sample(range(n),2)
        if (min(u,w),max(u,w)) in E: continue
        par=list(range(n)); par[u]=w
        def f(z):
            while par[z]!=z: z=par[z]
            return z
        verts=sorted(set(f(x) for x in range(n))); idx={v2:i for i,v2 in enumerate(verts)}
        Eq=[]
        for (a,b) in E:
            x,y=idx[f(a)],idx[f(b)]
            if x!=y: Eq.append((x,y))
        Z=Zpoly(n,E); Zq=Zpoly(len(verts),Eq)
        R=defaultdict(int)
        for m in M.forests_masks(n,E):
            par2=list(range(n))
            def f2(z):
                while par2[z]!=z: par2[z]=par2[par2[z]]; z=par2[z]
                return z
            for i,(a,b) in enumerate(E):
                if (m>>i)&1:
                    ra,rb=f2(a),f2(b)
                    if ra!=rb: par2[ra]=rb
            if f2(u)==f2(w): R[tuple((m>>i)&1 for i in range(len(E)))]+=1
        dif=dict(Z)
        for k,v in R.items(): dif[k]=dif.get(k,0)-v
        dif={k:v for k,v in dif.items() if v}
        qtot+=1; qok += (dif==Zq)
    print('quotient identity:', qok, '/', qtot)
    # port (i)
    rng=random.Random(555); pok=ptot=0
    for trial in range(60):
        n=rng.randint(5,6)
        allp=[(a,b) for a in range(n) for b in range(a+1,n)]
        E=rng.sample(allp, rng.randint(n-1,min(len(allp),n+3)))
        for v in range(n):
            inc=[i for i,(a,b) in enumerate(E) if a==v or b==v]
            if len(inc)<2 or len(inc)>4: continue
            for x in range(len(inc)):
                for y in range(x+1,len(inc)):
                    ie,jf=inc[x],inc[y]
                    a,b=E[ie]; c,d=E[jf]
                    if len({a,b,c,d})!=3: continue
                    nvar=len(E)-2; slot={}; cnt=0
                    for i in range(len(E)):
                        if i not in (ie,jf): slot[i]=cnt; cnt+=1
                    g1,g2,g3 = PP.test(n,E,ie,jf)[0]
                    ptot+=1; pok+=g1
    print('port (i):', pok, '/', ptot)
    # D-320 counterexample: coefficientwise monotonicity fails
    n=5; E=[(1,4),(2,4),(0,4),(3,4),(0,1),(2,3)]
    v=4; ie,jf,s=0,1,2
    E2=[e for i,e in enumerate(E) if i!=s]
    pos_of_orig={(p if p<s else p+1):p for p in range(len(E2))}
    Xf=MO.defect(MO.port_sums(n,E,ie,jf))
    Xs=MO.defect(MO.port_sums(n,E2,pos_of_orig[ie],pos_of_orig[jf]))
    diff=MO.psub(Xf,Xs)
    neg=[(k,val) for k,val in diff.items() if val<0]
    print('D-320 counterexample: negative coefficients', len(neg), 'example', neg[:2])

if __name__=='__main__':
    main()
