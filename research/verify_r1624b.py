# -*- coding: utf-8 -*-
import sys, glob
sys.stdout.reconfigure(encoding="utf-8")
raw = open("随机图去环数.md", "rb").read(); L = raw.split(b"\n")
for ln in (1120, 1121, 1122, 1494, 1495, 1496, 2005, 2006, 2007, 2008):
    s = L[ln - 1].decode("utf-8")
    print("%4d len=%4d %s" % (ln, len(s), s[:48]))
bak = sorted(glob.glob("logs/backups/随机图去环数.*.md"))[-1]
b = open(bak, "rb").read()
print("backup:", bak, "bytes:", len(b), "@ count:", b.decode('utf-8').count("@"), "doc @ :", raw.decode('utf-8').count("@"))
