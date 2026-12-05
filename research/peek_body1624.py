# -*- coding: utf-8 -*-
import sys, re
sys.stdout.reconfigure(encoding="utf-8")
raw = open("随机图去环数.md", "rb").read(); L = raw.split(b"\n")
s = L[1120].decode("utf-8")
print("body len", len(s), "has@@:", "@@" in s, "has MIX:", "MIX" in s, "has R42B:", "R42B" in s, "has TRIMVI:", "TRIMVI" in s)
i = s.find("(vi)")
print("---- (vi) segment ----")
print(s[i:i+1100])
print("---- (viii) segment ----")
j = s.find("(viii)")
print(s[j:])
