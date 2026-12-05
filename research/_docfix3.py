# -*- coding: utf-8 -*-
import io, re
BT=chr(96); BS=chr(92)
p="随机图去环数.md"
s=io.open(p,encoding="utf-8").read()
L=s.split("\n")
# 1) locate bare-pipe math
pat = re.compile(r"(?<![A-Za-z0-9_])[|]([ABCT])[|]")
hits=[(i+1,pat.findall(l)) for i,l in enumerate(L) if pat.search(l)]
print("lines with bare |X|:", [(i,f) for i,f in hits])
def rep(m):
    return BS+"vert "+m.group(1)+BS+"vert"
s="\n".join(L)
s2=pat.sub(rep,s)
print("replaced:", len(pat.findall(s)))
L=s2.split("\n")
# 2) merge 4th column into 3rd for new ledger rows
targets=["| R1533 |","| R1534 |","| R1535 |","| R1536 |","| R1537 |","| R1538 |","| R1540 |","| R1541 |"]
for i,l in enumerate(L):
    if any(l.startswith(t) for t in targets):
        parts=l.split("|")
        assert len(parts)==6, (i+1, len(parts), l[:40])
        rid, content, status, script = parts[1], parts[2], parts[3], parts[4]
        L[i]="|"+rid+"|"+content+"|"+status.rstrip()+"｜"+script.strip()+"|"
s="\n".join(L)
io.open(p,"w",encoding="utf-8",newline="\n").write(s)
# verify
L=s.split("\n")
for i,l in enumerate(L):
    if l.startswith("| R153") or l.startswith("| R154"):
        print(i+1,"P%d"%l.count("|"), repr(l[:24]), "...", repr(l[-46:]))
for tag in ["| **H-ak** |","| D-195 |","| GAP-65 |","| GAP-66 |"]:
    for i,l in enumerate(L):
        if l.startswith(tag): print(tag,"P%d"%l.count("|"), repr(l[-40:]))
print("total lines", len(L))
