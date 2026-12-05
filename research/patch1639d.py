import sys
sys.stdout.reconfigure(encoding="utf-8")
p="research/r1639a_swapint.py"
s=open(p,encoding="utf-8").read()
add='''def edges_of(adj, n):
    E = []
    for v in range(n):
        m = adj[v]
        while m:
            low = m & -m
            u = low.bit_length() - 1
            if u > v: E.append((v, u))
            m ^= low
    return E

'''
assert "def edges_of" not in s
s=s.replace("def build_regular(", add+"def build_regular(",1)
open(p,"w",encoding="utf-8").write(s)
print("re-added edges_of")
