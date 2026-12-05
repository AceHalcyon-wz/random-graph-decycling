# -*- coding: utf-8 -*-
import sys
sys.path.insert(0,'research')
from r1560c_bijection2 import label, forest, typeof, phi
from collections import Counter

def analyze(n,E,g,a,b,verbose=True):
    m=len(E); full=(1<<m)-1
    SIs=[]; tg={}
    for mask in range(1<<m):
        if not forest(n,E,mask): continue
        if not forest(n,E,full^mask): continue
        tA=typeof(label(n,E,mask),g,a,b); tB=typeof(label(n,E,full^mask),g,a,b)
        if (tA,tB)==("S","I"): SIs.append(mask)
        elif (tA,tB) in (("T1","T2"),("P","T1"),("P","T2")): tg[mask]=(tA,tB)
    img={}; dups=[]; badtype=[]; nones=[]; types=Counter()
    for mask in SIs:
        A=mask; B=full^mask
        r=phi(n,E,A,B,g,a,b)
        if r is None: nones.append(A); continue
        A2,B2,tA2,tB2=r
        types[(tA2,tB2)]+=1
        if A2 in img: dups.append((img[A2][0],mask))
        img[A2]=(mask,(tA2,tB2))
        if (tA2,tB2) not in (("T1","T2"),("P","T1"),("P","T2")): badtype.append((mask,A2,(tA2,tB2)))
    return dict(SI=len(SIs),tgt=len(tg),dup=len(dups),badtype=len(badtype),none=len(nones),
                types=dict(types),cover=set(img)==set(tg),extra=len(set(img)-set(tg)),missing=len(set(tg)-set(img)))

if __name__=="__main__":
    cases=[("C5+chord",5,[(0,1),(1,2),(2,3),(3,4),(4,0),(0,2)]),
           ("K23+1",5,[(0,2),(0,3),(1,2),(1,3),(2,4),(3,4)])]
    for name,n,E in cases:
        print("==",name)
        agg=Counter()
        for g in range(n):
            for a in range(n):
                for b in range(n):
                    if len({g,a,b})<3: continue
                    r=analyze(n,E,g,a,b)
                    if r['SI']==0: continue
                    for k in ('SI','tgt','dup','badtype','none','extra','missing'): agg[k]+=r[k]
                    if r['dup'] or r['badtype'] or r['none'] or not r['cover']:
                        print("  triple",(g,a,b),r['SI'],r['tgt'],"dup",r['dup'],"badtype",r['badtype'],"none",r['none'],"cover",r['cover'],"types",r['types'])
        print("  AGG",dict(agg))

