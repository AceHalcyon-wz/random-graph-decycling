import sys, importlib.util
def load(name,path):
    spec = importlib.util.spec_from_file_location(name,path); m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m); return m
far = load("far","research/r1624a_far.py")
sec = load("sec","research/r1623b_sectors.py")
for G in (20, 800):
    print("=== G",G)
    for mod,tag in ((sec,"orig"),(far,"new")):
        rr = mod.run(12,4,4,G,990012)
        print(tag,"None?",rr is None,"EX",None if rr is None else rr["EX"])
