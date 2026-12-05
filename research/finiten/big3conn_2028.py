"""Background gate: MTP on many 3-connected graphs (n=8..10, m=12..13)."""
import random, json, time, sys
import mtp_2012 as M
def is3conn(n,E):
    adj=[set() for _ in range(n)]
    for a,b in E: adj[a].add(b); adj[b].add(a)
    allv=set(range(n))
    def comp(rem):
        rem=set(rem); rems=allv-rem
        if not rems: return 0
        s=next(iter(rems)); seen={s}; st=[s]
        while st:
            x=st.pop()
            for y in adj[x]:
                if y in rems and y not in seen: seen.add(y); st.append(y)
        return len(seen)
    if comp([])!=n: return False
    for a in range(n):
        if comp([a])!=n-1: return False
        for b in range(a+1,n):
            if comp([a,b])!=n-2: return False
    return True
rng=random.Random(int(sys.argv[1]) if len(sys.argv)>1 else 7)
out=open('big3conn_2028.log','a',encoding='utf-8')
tot=bad=graphs=0; t0=time.time()
while time.time()-t0 < 540:
    n=rng.randint(8,10)
    allp=[(a,b) for a in range(n) for b in range(a+1,n)]
    m=rng.choice([12,12,13])
    if m> len(allp): continue
    E=rng.sample(allp,m)
    if not is3conn(n,E): continue
    cand=[(ie,jf) for ie in range(m) for jf in range(ie+1,m) if len({*E[ie],*E[jf]})==3]
    rng.shuffle(cand)
    cnt=0; bcount=0
    for (ie,jf) in cand[:6]:
        D=M.delta_multivar(n,E,ie,jf)
        tot+=1; cnt+=1
        if any(v<0 for v in D.values()):
            bad+=1; bcount+=1
            out.write('VIOL %s %d %d\n'%(E,ie,jf)); out.flush()
    graphs+=1
    out.write('graph %d n=%d m=%d pairs=%d viol=%d\n'%(graphs,n,m,cnt,bcount)); out.flush()
out.write('DONE graphs=%d pairs=%d viol=%d\n'%(graphs,tot,bad)); out.flush(); out.close()
