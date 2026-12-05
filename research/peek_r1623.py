import sys, re
sys.stdout.reconfigure(encoding="utf-8")
L = open("随机图去环数.md","rb").read().split(b"\n")
s = L[1120-1].decode("utf-8")
for kw in ("0.37", "不集中", "集中化", "意义"):
    for m in re.finditer(re.escape(kw), s):
        print("["+kw+"] ...", s[max(0,m.start()-260):m.start()+220], "...\n")
