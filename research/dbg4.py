import importlib.util, inspect, difflib
def load(name,path):
    spec = importlib.util.spec_from_file_location(name,path); m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m); return m
far = load("far","research/r1624a_far.py")
sec = load("sec","research/r1623b_sectors.py")
ka=[k for k in sec.__dict__ if not k.startswith("__")]; kb=[k for k in far.__dict__ if not k.startswith("__")]
print("keys only in orig:", [k for k in ka if k not in kb])
print("keys only in new:", [k for k in kb if k not in ka])
d = list(difflib.unified_diff(inspect.getsource(sec.run).split(chr(10)), inspect.getsource(far.run).split(chr(10)), lineterm=""))
print(chr(10).join(d[:40]))
for f in ("sample_dregular","indep_sets"):
    print("---",f)
    print(chr(10).join([x for x in difflib.unified_diff(inspect.getsource(getattr(sec,f)).split(chr(10)), inspect.getsource(getattr(far,f)).split(chr(10)), lineterm="")][:20]))
