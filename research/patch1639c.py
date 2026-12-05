import sys
sys.stdout.reconfigure(encoding="utf-8")
p="research/r1639a_swapint.py"
s=open(p,encoding="utf-8").read()
n=s.count("        rng.shuffle(stubs)")
print("occurrences:",n)
s=s.replace("        rng.shuffle(stubs)","        stubs = rng.shuffle(stubs)")
open(p,"w",encoding="utf-8").write(s)
print("patched")
