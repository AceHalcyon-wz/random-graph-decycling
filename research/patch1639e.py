import sys
sys.stdout.reconfigure(encoding="utf-8")
p="research/r1639a_swapint.py"
s=open(p,encoding="utf-8").read()
s=s.replace("        return [x for x in self.s.permutation(np.asarray(a))]",
            "        return [int(x) for x in self.s.permutation(np.asarray(a))]")
open(p,"w",encoding="utf-8").write(s)
print("shuffle now returns python ints")
