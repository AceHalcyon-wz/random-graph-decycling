import sys, random, time
sys.path.insert(0,'.')
from r1574b_indep import analyze_dfs
from r1574b_search import rand_core_simple, rand_core_multi, is_core, cube_terminals_all
rng=random.Random(7)
# rand_core_simple acceptance
for n in (6,7,8,9,10,11):
    ok=0; t=time.time()
    for _ in range(50):
        E=rand_core_simple(n,rng)
        if E is not None: ok+=1
    print("simple core", n, "ok", ok, "/50", round(time.time()-t,2),"s")
# multi
for n in (7,8,9,10,11):
    ok=0; t=time.time(); dup=0
    for _ in range(50):
        E=rand_core_multi(n,rng)
        if E is not None:
            ok+=1
            if len(set(E))<len(E): dup+=1
    print("multi core", n, "ok", ok, "/50 dup",dup, round(time.time()-t,2),"s")
# cube all terminal choices
E=cube_terminals_all()
print("cube graphs", len(E), "first", E[0])
print("delta", analyze_dfs(8,E[0])["delta"], "core?", is_core(8,E[0]))
E2=cube_terminals_all()[100]
print("delta2", analyze_dfs(8,E2)["delta"], "core?", is_core(8,E2))
