import sys
sys.stdout.reconfigure(encoding="utf-8")
L=open("随机图去环数.md","rb").read().split(b"\n")
for i,l in enumerate(L):
    s=l.decode("utf-8"); c=s.count("R1634")
    if c: print("line %d count=%d len=%d"%(i+1,c,len(s)))
