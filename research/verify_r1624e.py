# -*- coding: utf-8 -*-
import sys, re
sys.stdout.reconfigure(encoding="utf-8")
raw = open("随机图去环数.md", "rb").read()
L = raw.split(b"\n")
s = L[1062].decode("utf-8")
print("binary line 1063 len", len(s))
for tag in ("R1618", "R1619", "R1620", "R1621", "R1622", "R1623", "R1624"):
    idxs = [m.start() for m in re.finditer(tag, s)]
    print(tag, "occurrences on hardstep:", idxs, "count:", s.count(tag))
print()
# where do the other R16xx appear?
for tag in ("R1618", "R1622"):
    locs = [(i + 1, L[i].decode("utf-8")[:50]) for i in range(len(L)) if tag.encode() in L[i]]
    print(tag, "lines:", locs[:6])
