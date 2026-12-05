import io, sys
p = "research/r1624a_far.py"
s = io.open(p, encoding="utf-8").read()
old = """    d = int(sys.argv[5]) if len(sys.argv) > 5 else 4
    if d == 4:"""
new = """    d = int(sys.argv[5]) if len(sys.argv) > 5 else 4
    swaps = int(sys.argv[6]) if len(sys.argv) > 6 else 800
    if d == 4:"""
assert s.count(old) == 1
s = s.replace(old, new)
old2 = "    rr = run(n, d, m, G, seed)"
assert s.count(old2) == 1
s = s.replace(old2, "    rr = run(n, d, m, G, seed, swaps=swaps)\n    if rr is not None:\n        rr[\"swaps\"] = swaps")
io.open(p, "w", encoding="utf-8").write(s)
print("patched; swaps arg added")
