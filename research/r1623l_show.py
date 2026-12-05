import sys
sys.stdout.reconfigure(encoding='utf-8')
b=open("随机图去环数.md","rb").read(); L=b.split(b"\n")
def show(i,n=1500):
    t=L[i-1].decode("utf-8")
    print("---- line %d (len %d)" % (i,len(t)))
    print(t[:n])
show(1119,2100)
print()
show(1492,700)
print()
show(2002,320)
print()
show(1063,1300)
