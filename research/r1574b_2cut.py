import sys, itertools, json
sys.path.insert(0,'.')
from r1574b_search import is_core
from r1574b_indep import analyze_dfs
# core counts for tally
pairs5=[(i,j) for i in range(5) for j in range(i+1,5)]
c5=sum(1 for E in itertools.combinations(pairs5,6) if is_core(5,list(E)))
c5m=sum(1 for E in itertools.combinations_with_replacement(pairs5,6) if is_core(5,list(E)))
pairs6=[(i,j) for i in range(6) for j in range(i+1,6)]
c6=sum(1 for E in itertools.combinations(pairs6,8) if is_core(6,list(E)))
print("cores n=5 simple",c5,"n=5 multi",c5m,"n=6 simple",c6)
# 2-cut family fixed: relabel 2<->7 in the construction
fixed=[(3,0),(4,0),(3,1),(4,1),(3,7),(4,7),(5,7),(6,7),(5,4),(6,4),(5,2),(6,2)]
print("2cut core?", is_core(8,fixed), "delta", analyze_dfs(8,fixed)["delta"])
# variants: all terminal choices by relabeling the same graph
bad=0; tot=0
for terms in itertools.permutations(range(8),3):
    t=tuple(terms)
    if any(u in t and v in t for u,v in fixed): continue
    lab={v:k for k,v in enumerate(t)}
    rest=[v for v in range(8) if v not in t]
    for k,v in enumerate(rest): lab[v]=3+k
    F=sorted((lab[u],lab[v]) for u,v in fixed)
    if not is_core(8,F): continue
    tot+=1
    if analyze_dfs(8,F)["delta"]!=0: bad+=1
print("2cut variants cores",tot,"nonzero",bad)
