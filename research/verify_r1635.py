import re, sys
sys.stdout.reconfigure(encoding="utf-8")
raw = open("随机图去环数.md","rb").read()
L = raw.split(b"\n")
print("bytes=%d lines=%d CR=%d" % (len(raw), len(L), raw.count(b"\r")))
txt = [l.decode("utf-8") for l in L]
titles = [(i+1, m.group(1)) for i,l in enumerate(txt) for m in [re.match(r"^\*\*(R\d+)（", l)] if m]
print("R titles:", len(titles), "unique", len(set(t[1] for t in titles)), "max", max(int(t[1][1:]) for t in titles))
occ = [i+1 for i,l in enumerate(txt) if "R1635" in l]
print("R1635 occurrences:", occ)
for i in occ:
    print("  line %d len %d: %s" % (i, len(txt[i-1]), txt[i-1][:90]))
b = [l for i,l in enumerate(txt) if i+1==occ[0]]
print("body $ count:", b[0].count("$") if b else None)
print("@@ leftover:", raw.count(b"@@"), " @TOKEN@:", len(re.findall(r"@[A-Z0-9_]+@", raw.decode("utf-8"))))
led = txt[occ[1]-1]; app = txt[occ[2]-1] if len(occ)>2 else ""
print("ledger pipes %d appendix pipes %d" % (led.count("|"), app.count("|")))
print("hardstep line len:", len(txt[1062]), "chars")
