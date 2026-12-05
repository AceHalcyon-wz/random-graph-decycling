# -*- coding: utf-8 -*-
"""Fast class-count polynomials via mask DP over connectivity partitions."""
import sympy as sp
t=sp.symbols('t')

def fast_classes(H,nv,terms=(0,1,2)):
    m=len(H)
    size=1<<m
    forest=bytearray(size)
    roots=[None]*size
    forest[0]=1
    roots[0]=tuple(range(nv))
    cnt={c:[0]*(m+1) for c in 'nabce'}
    u,v,w=terms
    def cls(rt):
        uv=rt[u]==rt[v]; vw=rt[v]==rt[w]; uw=rt[u]==rt[w]
        if uv and vw: return 'e'
        if uv: return 'a'
        if vw: return 'b'
        if uw: return 'c'
        return 'n'
    cnt['n'][0]+=1
    for mask in range(1,size):
        low=mask & (-mask)
        e=low.bit_length()-1
        mask2=mask^low
        if not forest[mask2]: continue
        rt=roots[mask2]
        i,j=H[e]
        ri,rj=rt[i],rt[j]
        if ri==rj: continue
        new=[x for x in rt]
        # merge rj into ri (keep canonical min)
        a,b=min(ri,rj),max(ri,rj)
        for k in range(nv):
            if new[k]==b: new[k]=a
        rt2=tuple(new)
        forest[mask]=1
        roots[mask]=rt2
        cnt[cls(rt2)][mask.bit_count()]+=1
    return {c:sum(cnt[c][k]*t**k for k in range(m+1)) for c in cnt}

if __name__=='__main__':
    from deficit_struct import classes, named
    for name,(H,nv) in named().items():
        c1=classes(H,nv); c2=fast_classes(H,nv)
        ok=all(sp.expand(c1[k]-c2[k])==0 for k in 'nabce')
        print(name,ok)
