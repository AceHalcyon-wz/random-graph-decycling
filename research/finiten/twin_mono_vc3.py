import numpy as np, random, json
# VC-3: does adding a twin B-vertex (type S) never decrease Delta (coefficient-wise)?
# states: 0=A 1=B(uv) 2=B'(vw) 3=E(uw) 4=D ; delta = Q = BB'+BE+B'E+E^2+AE-AD

PARTS = [(0,1,2),(0,0,1),(0,1,1),(0,1,0),(0,0,0)]
IDX = {p:i for i,p in enumerate(PARTS)}
def canon(p):
    d={}; out=[]
    for x in p:
        if x not in d: d[x]=len(d)
        out.append(d[x])
    return tuple(out)

def mat_for(S):
    M=[[[0] for _ in range(5)] for _ in range(5)]
    for pi,part in enumerate(PARTS):
        for Tmask in range(8):
            T=[k for k in range(3) if (Tmask>>k)&1]
            if any(k not in S for k in T): continue
            blocks=[part[k] for k in T]
            if len(blocks)!=len(set(blocks)): continue
            rep=part[T[0]] if T else None
            newp=list(part)
            for k in T: newp=[rep if x==part[k] else x for x in newp]
            q=IDX[canon(tuple(newp))]
            a=M[pi][q]; L=max(len(a),len(T)+1); a+=[0]*(L-len(a))
            a[len(T)]+=1
    return M

def matvec(M,v):
    out=[]
    for j in range(5):
        acc=[0]
        for i in range(5):
            p=M[i][j]; q=v[i]
            if all(x==0 for x in q): continue
            r=[0]*(len(p)+len(q)-1)
            for a,x in enumerate(p):
                if x:
                    for b,y in enumerate(q): r[a+b]+=x*y
            L=max(len(acc),len(r)); acc+=[0]*(L-len(acc))
            for k,x in enumerate(r): acc[k]+=x
        out.append(acc)
    return out

def delta(v):
    v=[list(x) for x in v]
    def add(p,q,s=1):
        L=max(len(p),len(q)); p=p+[0]*(L-len(p)); q=q+[0]*(L-len(q))
        return [x+s*y for x,y in zip(p,q)]
    def mul(p,q):
        r=[0]*(len(p)+len(q)-1)
        for i,x in enumerate(p):
            if x:
                for j,y in enumerate(q): r[i+j]+=x*y
        return r
    A,B,Bp,E,D=v
    return add(add(mul(B,Bp),mul(B,E)),add(mul(Bp,E),add(mul(E,E),add(mul(A,E),mul(A,D),-1))))

rng=random.Random(7)
types=[(0,1),(1,2),(0,2),(0,1,2)]
bad=0; tested=0; ex=None
for _ in range(300):
    prof=[rng.randint(0,3) for _ in range(4)]
    v=[[1] if i==0 else [0] for i in range(5)]
    for t_,cnt in enumerate(prof):
        M=mat_for(set(types[t_]))
        for _ in range(cnt): v=matvec(M,v)
    d0=delta(v)
    for S in types:
        M=mat_for(set(S))
        v1=matvec(M,v)
        d1=delta(v1)
        L=max(len(d0),len(d1))
        diff=[ (d1+[0]*(L-len(d1)))[k]-(d0+[0]*(L-len(d0)))[k] for k in range(L)]
        tested+=1
        if any(x<0 for x in diff):
            bad+=1
            if ex is None: ex={'prof':prof,'S':S,'diff_first_neg':[ (k,x) for k,x in enumerate(diff) if x<0][:5]}
print(json.dumps({'tested':tested,'bad':bad,'ex':ex}))
