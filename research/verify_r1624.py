# -*- coding: utf-8 -*-
import sys, re
sys.stdout.reconfigure(encoding="utf-8")
raw = open("随机图去环数.md", "rb").read()
L = raw.split(b"\n")
print("bytes=%d lines=%d CR=%d" % (len(raw), len(L), raw.count(b"\r")))
for ln in (1063, 1121, 1495, 2006):
    s = L[ln - 1].decode("utf-8")
    print("line %d len=%d head=%s" % (ln, len(s), s[:60]))
    print("      tail=%s" % s[-60:])
# R numbers in body region
txt = raw.decode("utf-8")
nums = re.findall(r"\*\*R(\d{4})（", txt)
print("body R count=%d uniq=%d max=%s dup=%s" % (len(nums), len(set(nums)), max(nums), [x for x in set(nums) if nums.count(x) > 1]))
print("R1624 occurrences=%d" % txt.count("R1624"))
print("stray @ :", txt.count("@"), " backticks:", txt.count(chr(96)))
i = txt.find("R1624")
print("ctx:", txt[i-40:i+80].replace(chr(10), "|"))
