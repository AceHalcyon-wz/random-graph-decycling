import sys
sys.path.insert(0,'.')
from r1574b_indep import analyze_dfs, analyze_mask
E=[(3,4),(0,4),(3,5),(1,5),(3,6),(2,6),(0,3),(1,6),(2,4),(4,5)]
r=analyze_dfs(7,E)
print("nSI",r["nSI"],"neg",r["neg"],"delta",r["delta"],"nt",r["nt"],"asym",r["asym"])
print("M:")
for a in ("S","T1","T2","P","I"):
    print(a, [r["M"][a+"|"+b] for b in ("S","T1","T2","P","I")])
