# -*- coding: utf-8 -*-
import sys
sys.stdout.reconfigure(encoding="utf-8")
raw = open("随机图去环数.md", "rb").read(); L = raw.split(b"\n")
s = L[1062].decode("utf-8")
for a in range(400, min(len(s), 2135), 620):
    print("----[%d:%d]----" % (a, min(a + 620, len(s))))
    print(s[a:min(a + 620, len(s))])
