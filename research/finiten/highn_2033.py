"""Background: MTP at high n (n=11,12; m=13,14) - sparse regime."""
import random, time, sys
import mtp_2012 as M
def is2conn(n,E):
    adj=[set() for _ in range(n)]
    for a,b in E: adj[a].add(b); adj[b].add(a)
    def comp(rem):
        rems=set(range(n))-set(rem)
        if not rems: return 0
        s=next(iter(rems)); seen={s}; st=[s]
        while st:
            x=st.pop()
            for y in adj[x]:
                if y in rems and y not in seen: seen.add(y); st.append(y)
        return len(seen)
    if comp([])!=n: return False
    for v in range(n):
        if comp([v])!=n-1: return False
    return True
rng=random.Random(int(sys.argv[1]) if len(sys.argv)>1 else 11)
out=open('highn_2033.log','a',encoding='utf-8')
t0=time.time(); cap=float(sys.argv[2]) if len(sys.argv)>2 else 480
tot=0; bad=0; graphs=0
while time.time()-t0<cap:
    n=rng.choice([11,12]); m=rng.choice([13,14])
    allp=[(a,b) for a in range(n) for b in range(a+1,n)]
    E=rng.sample(allp,m)
    if not is2conn(n,E): continue
    cand=[(ie,jf) for ie in range(m) for jf in range(ie+1,m) if len({*E[ie],*E[jf]})==3]
    if not cand: continue
    rng.shuffle(cand); graphs+=1; cnt=0
    for (ie,jf) in cand[:2]:
        try:
            D=M.delta_multivar(n,E,ie,jf)
        except Exception as ex:
            out.write('ERR %s\n'%ex); out.flush(); continue
        tot+=1; cnt+=1
        if any(v<0 for v in D.values()):
            bad+=1; out.write('VIOL n=%d E=%s ie=%d jf=%d\n'%(n,E,ie,jf)); out.flush()
    out.write('graph %d n=%d m=%d pairs=%d\n'%(graphs,n,m,cnt)); out.flush()
out.write('DONE graphs=%d pairs=%d viol=%d t=%.0f\n'%(graphs,tot,bad,time.time()-t0)); out.flush(); out.close()
