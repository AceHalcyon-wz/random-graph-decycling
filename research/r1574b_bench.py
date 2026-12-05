import time, random, sys, os
sys.path.insert(0,'.')
from r1574b_indep import analyze_dfs, analyze_mask
from r1574b_search import rand_core_simple, is_core, cube_terminals_all, degs
rng=random.Random(1)
# Q3
E=cube_terminals_all()[0]
t=time.time(); r=analyze_dfs(8,E); print("Q3 dfs", time.time()-t, r["delta"], r["nt"])
t=time.time(); r2=analyze_mask(8,E); print("Q3 mask", time.time()-t, r2["delta"], r2["nt"])
# random core n=11
E=rand_core_simple(11,rng,200)
print("n11 core ok", E is not None, degs(11,E) if E else None)
t=time.time(); r=analyze_dfs(11,E); print("n11 dfs", time.time()-t, r["delta"], r["nt"])
t=time.time(); r=analyze_mask(11,E); print("n11 mask", time.time()-t, r["delta"], r["nt"])
# random core n=10
E=rand_core_simple(10,rng,200)
t=time.time(); r=analyze_dfs(10,E); print("n10 dfs", time.time()-t, r["delta"], r["nt"])
