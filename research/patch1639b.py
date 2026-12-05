import re,sys
sys.stdout.reconfigure(encoding="utf-8")
p="research/r1639a_swapint.py"
s=open(p,encoding="utf-8").read()
old="""    def shuffle(self, a):
        a = list(a)
        self.s.shuffle(a)
        return a"""
new="""    def shuffle(self, a):
        return [x for x in self.s.permutation(np.asarray(a))]"""
assert old in s
s=s.replace(old,new)
# remove the broken sample_dregular stub entirely (unused, kept only as a trap)
i=s.find("def sample_dregular(")
j=s.find("def build_regular(")
assert 0<i<j
s=s[:i]+s[j:]
open(p,"w",encoding="utf-8").write(s)
print("patched: shuffle uses permutation, dropped unused stub; len=%d"%len(s))
