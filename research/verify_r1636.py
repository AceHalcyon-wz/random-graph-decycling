import re, sys
sys.stdout.reconfigure(encoding="utf-8")
raw = open("随机图去环数.md","rb").read()
L = raw.split(b"\n")
print("bytes=%d lines=%d CR=%d" % (len(raw), len(L), raw.count(b"\r")))
txt=[l.decode("utf-8") for l in L]
titles=[(i+1,m.group(1)) for i,l in enumerate(txt) for m in [re.match(r"^\*\*(R\d+)（",l)] if m]
print("R titles:",len(titles),"unique",len(set(t[1] for t in titles)),"max",max(int(t[1][1:]) for t in titles))
occ=[i+1 for i,l in enumerate(txt) if "R1636" in l]
print("R1636 occurrences:",occ)
for i in occ: print("  line %d len %d pipes %d $ %d : %s"%(i,len(txt[i-1]),txt[i-1].count("|"),txt[i-1].count("$"),txt[i-1][:70]))
print("body pipes:",txt[occ[1]-1].count("|") if len(occ)>1 else None)
print("ledger pipes:",txt[occ[2]-1].count("|") if len(occ)>2 else None,"appendix pipes:",txt[occ[3]-1].count("|") if len(occ)>3 else None)
print("body $ parity:",txt[occ[1]-1].count("$")%2==0 if len(occ)>1 else None)
print("@@ leftover:",raw.count(b"@@")," @TOKEN@:",len(re.findall(r"@[A-Z0-9_]+@",raw.decode("utf-8"))))
print("hardstep len:",len(txt[1062]))
