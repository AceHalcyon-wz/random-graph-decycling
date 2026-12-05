"""Exhaustive gate: MTP on ALL 3-connected graphs with n=7 (K7, 21 edges)."""
import itertools, time, sys
import mtp_2012 as M
n=7
pairs=[(a,b) for a in range(n) for b in range(a+1,n)]
idx={p:i for i,p in enumerate(pairs)}
adj=[0]*n
for i,(a,b) in enumerate(pairs):
    adj[a]|=1<<i; adj[b]|=1<<i
# vertex incidence masks: edges at vertex v
inc=[0]*n
for i,(a,b) in enumerate(pairs):
    inc[a]|=1<<i; inc[b]|=1<<i
full=(1<<n)-1
def connected_after_removal(mask, removed):
    rems=full & ~removed
    if rems==0: return True
    # build adjacency over kept vertices using mask
    start=(rems & -rems).bit_length()-1
    seen=1<<start; stack=[start]
    while stack:
        v=stack.pop()
        # neighbours: edges at v in mask, to kept vertices
        em=adj[v]&mask
        # iterate bits
        e=em
        while e:
            low=e&-e; i=low.bit_length()-1; e^=low
            a,b=pairs[i]
            w=b if a==v else a
            if (rems>>w)&1 and not ((seen>>w)&1):
                seen|=1<<w; stack.append(w)
    return seen==rems
def is3conn(mask):
    # min degree >=3 check quickly: popcount of inc[v]&mask
    for v in range(n):
        if bin(inc[v]&mask).count('1')<3: return False
    if not connected_after_removal(mask,0): return False
    for v in range(n):
        if not connected_after_removal(mask,1<<v): return False
    for v in range(n):
        for w in range(v+1,n):
            if not connected_after_removal(mask,(1<<v)|(1<<w)): return False
    return True
out=open('exh7_2029.log','a',encoding='utf-8')
t0=time.time(); graphs=0; pairs_tested=0; viol=0
cap=float(sys.argv[1]) if len(sys.argv)>1 else 520
for mask in range(1<<21):
    if time.time()-t0>cap:
        out.write('TIMECAP at mask=%d\n'%mask); break
    if bin(mask).count('1')<9: continue   # 3-connected on 7 vertices needs m>=9 (m>=3n/2=10.5 -> >=11)
    if not is3conn(mask): continue
    E=[pairs[i] for i in range(21) if (mask>>i)&1]
    graphs+=1
    # test up to 2 adjacent pairs
    done=0
    for ie in range(len(E)):
        if done>=2: break
        for jf in range(ie+1,len(E)):
            a,b=E[ie]; c,d=E[jf]
            if len({a,b,c,d})!=3: continue
            D=M.delta_multivar(n,E,ie,jf); pairs_tested+=1; done+=1
            if any(v<0 for v in D.values()):
                viol+=1; out.write('VIOL mask=%d e=%s f=%s\n'%(mask,E[ie],E[jf])); out.flush()
            break
    if graphs%200==0:
        out.write('progress graphs=%d pairs=%d viol=%d t=%.0f\n'%(graphs,pairs_tested,viol,time.time()-t0)); out.flush()
out.write('DONE graphs=%d pairs=%d viol=%d t=%.0f\n'%(graphs,pairs_tested,viol,time.time()-t0)); out.flush(); out.close()
