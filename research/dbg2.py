import sys
sys.path.insert(0,'research')
import importlib.util
spec = importlib.util.spec_from_file_location("far","research/r1624a_far.py")
far = importlib.util.module_from_spec(spec); spec.loader.exec_module(far)
rr = far.run(12,4,4,20,990012)
print("res is None:", rr is None)
# manual count
rng = far.Rng(990012)
tot=0
for g in range(5):
    e = far.sample_dregular(12,4,rng,800)
    adj=[0]*12
    for (a,b) in e: adj[a]|=1<<b; adj[b]|=1<<a
    ms = far.indep_sets(12,adj,4)
    print("g",g,"N",len(ms))
