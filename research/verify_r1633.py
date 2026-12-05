import re, sys
sys.stdout.reconfigure(encoding="utf-8")
DOC="随机图去环数.md"
raw=open(DOC,"rb").read(); L=raw.split(b"\n")
print("bytes=%d lines=%d CR=%d"%(len(raw),len(L),raw.count(b"\r")))
heads=[]
for i,l in enumerate(L):
    s=l.decode("utf-8","replace")
    m=re.match(r"^\*\*(R\d+)（", s)
    if m: heads.append((i+1,m.group(1),len(s)))
print("body titles:",len(heads),"dup:",len(heads)-len(set(h[1] for h in heads)),"max:",max(int(h[1][1:]) for h in heads))
occ=[(i+1,L[i].decode("utf-8","replace")[:50]) for i in range(len(L)) if b"R1633" in L[i]]
print("R1633 occurrences:",len(occ))
for o in occ: print("  ",o)
for name,idx in (("body",1129+1),("ledger",1512+2),("appendix",2032+3)):
    pass
led=[l for l in L if l.startswith("| R1633 | (A4)".encode())][0]
app=[l for l in L if l.startswith("| R1633 | 见正文".encode())][0]
print("ledger pipes",led.decode().count("|"),"appendix pipes",app.decode().count("|"))
print("ledger chars",len(led.decode()),"appendix chars",len(app.decode()))
hard=[l for l in L if l.startswith("- **剩余硬步**".encode())][0].decode()
print("hardstep chars",len(hard),"has R1633:",("R1633" in hard))
allt=raw.decode("utf-8","replace")
print("@@ residual:",allt.count("@@"), "@TOKEN@:",allt.count("@TOKEN@"))
# find R1633 body line number
for i,l in enumerate(L):
    if l.startswith("**R1633（".encode()):
        print("R1633 body at 1-based",i+1,"chars",len(l.decode()))
