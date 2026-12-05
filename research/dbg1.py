import sys
sys.path.insert(0,'research')
import importlib.util
spec = importlib.util.spec_from_file_location("far","research/r1624a_far.py")
far = importlib.util.module_from_spec(spec); spec.loader.exec_module(far)
rng = far.Rng(990012)
for g in range(3):
    e = far.sample_dregular(12,4,rng,800)
    print("g",g,"edges",None if e is None else len(e))
rng2 = far.Rng(20261024+101*12+7*4)
for g in range(3):
    e = far.sample_dregular(12,4,rng2,800)
    print("orig-seed g",g,"edges",None if e is None else len(e))
