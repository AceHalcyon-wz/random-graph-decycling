def comp_info(n, edges, mask):
    par=list(range(n))
    def find(x):
        while par[x]!=x: par[x]=par[par[x]]; x=par[x]
        return x
    for i,(u,v) in enumerate(edges):
        if not (mask>>i)&1: continue
        ru,rv=find(u),find(v)
        if ru==rv: return None
        par[ru]=rv
    return [find(v) for v in range(n)]

def typ(lab, T):
    g,a,b=T; lg,la,lb=lab[g],lab[a],lab[b]
    if lg==la==lb: return 'I'
    if lg==la: return 'T1'
    if lg==lb: return 'T2'
    if la==lb: return 'P'
    return 'S'

def cube():
    E=[(i,i^d) for i in range(8) for d in (1,2,4) if i<(i^d)]
    return (8,sorted(E))

n,E=cube(); T=(0,3,5); m=len(E); full=(1<<m)-1
info={}; labs={}
for mask in range(1<<m):
    A=comp_info(n,E,mask)
    if A is None: continue
    B=comp_info(n,E,full^mask)
    if B is None: continue
    info[mask]=(typ(A,T),typ(B,T)); labs[mask]=(A,B)
src=[k for k,v in info.items() if v==('S','I')]
ORD={('T1','T2'),('P','T1'),('P','T2')}; SWAP={('T2','T1'),('T1','P'),('T2','P')}
for s in src[:5]:
    A,B=labs[s]; blocks={}
    for v in range(n): blocks.setdefault(A[v],[]).append(v)
    print('--- src',s,'Ablocks',sorted(blocks.values()),'Bedges',[E[i] for i in range(m) if not (s>>i)&1])
    out=[]
    for i in range(m):
        nm=s^(1<<i)
        if nm not in info: continue
        ty=info[nm]
        tgt = nm if ty in ORD else (full^nm if ty in SWAP else None)
        if tgt is not None: out.append((i,E[i],ty))
    print('   flips',out,'deg',len(out))