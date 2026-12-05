"""Exhaustive-by-layer gate: MTP on ALL 3-connected graphs on 7 vertices with m in {11,12,13}."""
import itertools, time, sys
import mtp_2012 as M
n=7
pairs=[(a,b) for a in range(n) for b in range(a+1,n)]
adj=[0]*n; inc=[0]*n
for i,(a,b) in enumerate(pairs):
    adj[a]|=1<<i; adj[b]|=1<<i
    inc[a]|=1<<i; inc[b]|=1<<i
full=(1<<n)-1
def conn_after(mask, removed):
    rems=full & ~removed
    if rems==0: return True
    start=(rems & -rems).bit_length()-1
    seen=1<<start; stack=[start]
    while stack:
        v=stack.pop()
        e=adj[v]&mask
        while e:
            low=e&-e; i=low.bit_length()-1; e^=low
            a,b=pairs[i]; w=b if a==v else a
            if (rems>>w)&1 and not ((seen>>w)&1):
                seen|=1<<w; stack.append(w)
    return seen==rems
def is3conn(mask):
    for v in range(n):
        if bin(inc[v]&mask).count('1')<3: return False
    if not conn_after(mask,0): return False
    for v in range(n):
        if not conn_after(mask,1<<v): return False
    for v in range(n):
        for w in range(v+1,n):
            if not conn_after(mask,(1<<v)|(1<<w)): return False
    return True
out=open('exh7m_2030.log','a',encoding='utf-8')
t0=time.time()
cap=float(sys.argv[1]) if len(sys.argv)>1 else 500
for m in (11,12,13):
    graphs=0; pt=0; viol=0; capped=False
    for comb in itertools.combinations(range(21), m):
        if time.time()-t0>cap:
            capped=True; break
        mask=0
        for i in comb: mask|=1<<i
        if not is3conn(mask): continue
        E=[pairs[i] for i in comb]
        graphs+=1
        done=0
        for ie in range(len(E)):
            if done>=2: break
            for jf in range(ie+1,len(E)):
                a,b=E[ie]; c,d=E[jf]
                if len({a,b,c,d})!=3: continue
                D=M.delta_multivar(n,E,ie,jf); pt+=1; done+=1
                if any(v<0 for v in D.values()):
                    viol+=1; out.write('VIOL m=%d mask=%d e=%s f=%s\n'%(m,mask,E[ie],E[jf])); out.flush()
                break
        if graphs%100==0:
            out.write('m=%d progress graphs=%d pairs=%d viol=%d t=%.0f\n'%(m,graphs,pt,viol,time.time()-t0)); out.flush()
    out.write('LAYER m=%d graphs=%d pairs=%d viol=%d capped=%s t=%.0f\n'%(m,graphs,pt,viol,capped,time.time()-t0)); out.flush()
    if capped: break
out.write('DONE t=%.0f\n'%(time.time()-t0)); out.flush(); out.close()
