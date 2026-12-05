
import itertools, random
from collections import Counter
def lab(n,edges,mask):
    p=list(range(n))
    def f(x):
        while p[x]!=x:
            p[x]=p[p[x]]; x=p[x]
        return x
    for i,(u,v) in enumerate(edges):
        if mask>>i&1:
            a,b=f(u),f(v)
            if a!=b: p[a]=b
    return [f(i) for i in range(n)]
def forest(n,edges,mask):
    p=list(range(n))
    def f(x):
        while p[x]!=x:
            p[x]=p[p[x]]; x=p[x]
        return x
    for i,(u,v) in enumerate(edges):
        if mask>>i&1:
            a,b=f(u),f(v)
            if a==b: return False
            p[a]=b
    return True
# n=5, m=6 = 2n-4, terminals 0,1,2
random.seed(7)
graphs=[]
allpairs=[(i,j) for i in range(5) for j in range(i+1,5)]
cnt_tight=0; cnt_both=0; viol=0; ngraph=0
for _ in range(300):
    E=random.sample(allpairs,6)
    ngraph+=1
    for mask in range(1<<6):
        la=lab(5,E,mask); lb=lab(5,E,((1<<6)-1)^mask)
        cA=len(set(la)); cB=len(set(lb))
        if cA+cB==4: cnt_tight+=1
        if forest(5,E,mask) and forest(5,E,((1<<6)-1)^mask): cnt_both+=1
        if (cA+cB==4)!=(forest(5,E,mask) and forest(5,E,((1<<6)-1)^mask)): viol+=1
print("graphs",ngraph,"tight",cnt_tight,"bothforest",cnt_both,"viol",viol)
