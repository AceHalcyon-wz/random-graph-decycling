import re,sys
sys.stdout.reconfigure(encoding="utf-8")
raw=open("随机图去环数.md","rb").read()
L=raw.split(b"\n")
print("bytes=%d lines=%d CR=%d"%(len(raw),len(L),raw.count(b"\r")))
t=raw.decode("utf-8")
titles=re.findall(r"^\*\*(R\d+)（",t,flags=re.M)
print("body titles=%d unique=%d max=%s"%(len(titles),len(set(titles)),max(int(x[1:]) for x in titles)))
print("R1634 occurrences:", t.count("R1634"))
for i,l in enumerate(L):
    if b"R1634" in l:
        s=l.decode("utf-8")
        print("  line %d len=%d pipes=%d : %s"%(i+1,len(s),s.count("|"),s[:90]))
# residue
print("@@ residue:", t.count("@@"), "; @TOKEN@ residue:", len(re.findall(r"@[A-Z0-9_]+@",t)))
# position of new rows
for key,pred in (("body",lambda s:s.startswith("**R1634（")),("ledger",lambda s:s.startswith("| R1634 | (A4)")),("appendix",lambda s:s.startswith("| R1634 | 见正文"))):
    hit=[i+1 for i,l in enumerate(L) if pred(l.decode("utf-8"))]
    print(key,hit)
hs=L[1062].decode("utf-8")
print("hardstep len=%d ; tail: %s"%(len(hs),hs[-160:]))
# check dollars parity in body
b=[l.decode("utf-8") for l in L if l.decode("utf-8").startswith("**R1634（")][0]
print("body len=%d dollars=%d even=%s"%(len(b),b.count("$"),b.count("$")%2==0))
