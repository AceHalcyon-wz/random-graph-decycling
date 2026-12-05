import re, sys
sys.stdout.reconfigure(encoding="utf-8")
raw = open("随机图去环数.md", "rb").read()
L = raw.split(b"\n")
print("bytes %d lines %d CR %d" % (len(raw), len(L), raw.count(b"\r")))
txt = [l.decode("utf-8") for l in L]
ids = []
for i, s in enumerate(txt):
    m = re.match(r"^\*\*(R\d+)（", s)
    if m: ids.append((m.group(1), i + 1))
print("R body titles %d unique %d max %s" % (len(ids), len(set(k for k, _ in ids)), max(ids, key=lambda t: int(t[0][1:]))[0]))
print("R1630 occurrences:", sum(s.count("R1630") for s in txt))
for i, s in enumerate(txt):
    if "R1630" in s:
        print("  line %d len %d pipes %d" % (i + 1, len(s), s.count("|")))
t = txt[1062]
print("hardstep line 1063 len %d, contains R1630: %s" % (len(t), "R1630" in t))
import glob
bad = [s for s in txt if "@@" in s or "«BT»" in s]
print("residual @@ lines:", len(bad))
for want in (1127, 1508, 2026):
    print("line %d: %s" % (want, txt[want - 1][:110]))