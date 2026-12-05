import sys, re
sys.stdout.reconfigure(encoding="utf-8")
L = open("随机图去环数.md","rb").read().split(b"\n")
for i in (1115,1116,1117,1118,1119,1120):
    s = L[i-1].decode("utf-8")
    print("---", i, len(s), s[:80])
s21 = L[1118-1].decode("utf-8")
s23 = L[1120-1].decode("utf-8")
for kw in ("f_1", "f_{1}", "渐近"):
    for m in re.finditer(kw, s21):
        print("[R1621]", kw, "->", s21[max(0,m.start()-160):m.start()+160].replace("\n"," "))
for kw in ("环境", "不集中", "集中"):
    for m in re.finditer(kw, s23):
        print("[R1623]", kw, "->", s23[max(0,m.start()-150):m.start()+150])
