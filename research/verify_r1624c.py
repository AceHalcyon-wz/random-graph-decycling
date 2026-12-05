# -*- coding: utf-8 -*-
import sys, re
sys.stdout.reconfigure(encoding="utf-8")
raw = open("随机图去环数.md", "rb").read()
txt = raw.decode("utf-8")
L = txt.split("\n")
print("=== occurrences of @ ===")
for i, ln in enumerate(L):
    if "@" in ln:
        idxs = [m.start() for m in re.finditer("@", ln)]
        print("line %d len %d :" % (i + 1, len(ln)), [ln[max(0, j-25):j+12] for j in idxs][:4])
print("=== hardstep line 1063 (segments) ===")
s = L[1062]
print("len", len(s))
print(s[:400])
print("...")
print(s[-500:])
print("=== append notes count ===")
for tag in ("R1618：", "R1619：", "R1620：", "R1621：", "R1622：", "R1623：", "R1624："):
    print(tag, txt.count("（" + tag), [i+1 for i,ln in enumerate(L) if ("（"+tag) in ln][:3])
