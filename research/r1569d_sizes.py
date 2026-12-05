import random
exec(open('research/r1569c_match.py').read().split('n,E=cube()')[0])

def sizes(n, edges, T):
    m=len(edges); full=(1<<m)-1
    cnt={}
    for mask in range(1<<m):
        A=comp_info(n,edges,mask)
        if A is None: continue
        B=comp_info(n,edges,full^mask)
        if B is None: continue
        k=(typ(A,T),typ(B,T)); cnt[k]=cnt.get(k,0)+1
    return cnt

def randD4(n, m, T, seed):
    rng=random.Random(seed)
    allE=[(i,j) for i in range(n) for j in range(i+1,n)]
    rng.shuffle(allE)
    return sorted(allE[:m])

print('n m | S,I | Nsum | Zsum | delta | S==Zsum?')
for (n,m,T) in [(5,6,(0,1,2)),(6,8,(0,1,2)),(7,10,(0,1,2))]:
    for s in range(5):
        E=randD4(n,m,T,s*101+n)
        cnt=sizes(n,E,T)
        S=cnt.get(('S','I'),0)
        N1=cnt.get(('P','T1'),0); N2=cnt.get(('P','T2'),0); N3=cnt.get(('T1','T2'),0)
        Z1=cnt.get(('T1','T1'),0); Z2=cnt.get(('T2','T2'),0); Z3=cnt.get(('P','P'),0)
        print(n,m,'|',S,'|',N1+N2+N3,'|',Z1+Z2+Z3,'|',S-N1-N2-N3,'|', S==Z1+Z2+Z3, (N1,N2,N3),(Z1,Z2,Z3))