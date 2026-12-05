import io, sys
sys.stdout.reconfigure(encoding='utf-8')
b = open("随机图去环数.md","rb").read()
lines = b.split(b"\n")
print("bytes", len(b), "lines", len(lines), "CR", b.count(b"\r"))
for i,l in enumerate(lines, 1):
    t = l.decode("utf-8")
    if t.startswith("**R1622（") or t.startswith("| R1622 |") or (t.startswith("| R16") and "见正文" in t and i>1990):
        print(i, len(t), t[:120])
print("--- last R numbers present")
import re
rs = []
for i,l in enumerate(lines,1):
    m = re.match(r"\*\*R(\d{4})（", l.decode("utf-8"))
    if m: rs.append((i,int(m.group(1))))
print(rs[-6:])
