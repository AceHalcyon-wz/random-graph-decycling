# -*- coding: utf-8 -*-
import sys, re
sys.stdout.reconfigure(encoding="utf-8")
txt = open("随机图去环数.md", encoding="utf-8").read()
L = txt.split("\n")
s = L[1062]
for tag in ("R1618", "R1619", "R1620", "R1621", "R1622", "R1623", "R1624"):
    idxs = [m.start() for m in re.finditer(tag, s)]
    print(tag, "on hardstep:", idxs)
print()
for i, ln in enumerate(L):
    if ("R1622" in ln and "R1622" not in ln[:0]) and i != 1062 and ("（R1622" in ln or "（ R1622" in ln):
        print("line", i + 1, "contains （R1622:", ln[:80])
print("--- tail of doc lines with R1622 ---")
n = 0
for i, ln in enumerate(L):
    if "R1622" in ln and "（R1622" in ln:
        n += 1
        print("line", i + 1, "len", len(ln), ln[:60])
print("total", n)
