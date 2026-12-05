import shutil, sys, time
sys.stdout.reconfigure(encoding="utf-8")
DOC="随机图去环数.md"
blocks=open("research/r1631_text.txt",encoding="utf-8").read().split("\n@@@\n")
assert len(blocks)==4
body,ledger,appendix,append=[b.encode("utf-8") for b in blocks]
for nm,t in (("body",body),("ledger",ledger),("appendix",appendix),("append",append)):
    assert b"\n" not in t and b"\r" not in t, nm
raw=open(DOC,"rb").read(); L=raw.split(b"\n")
cr0=raw.count(b"\r"); lf0=raw.count(b"\n")
def one(pred,desc):
    h=[i for i,l in enumerate(L) if pred(l)]
    assert len(h)==1,(desc,h); return h[0]
ib=one(lambda l:l.startswith("**R1631（".encode()),"body")
il=one(lambda l:l.startswith("| R1631 | (A4)".encode()),"ledger")
ia=one(lambda l:l.startswith("| R1631 | 见正文".encode()),"appendix")
ih=one(lambda l:l.startswith("- **剩余硬步**".encode()),"hard")
old=L[ih].decode("utf-8")
mark="（R1631 收窄："
assert mark in old, "marker missing"
new_hard=(old.split(mark)[0]+append.decode("utf-8")).encode("utf-8")
print("hardstep len %d -> %d" % (len(old), len(new_hard.decode("utf-8"))))
L[ib]=body; L[il]=ledger; L[ia]=appendix; L[ih]=new_hard
out=b"\n".join(L)
assert out.count(b"\r")==cr0 and out.count(b"\n")==lf0
stamp=time.strftime("%Y%m%d_%H%M%S"); bak="logs/backups/随机图去环数.%s.md"%stamp
shutil.copy2(DOC,bak); open(DOC,"wb").write(out)
print("patched. bytes",len(out),"lines",len(L),"CR",out.count(b"\r"),"backup",bak)
