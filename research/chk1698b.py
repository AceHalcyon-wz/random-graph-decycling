
raw=open('随机图去环数.md','rb').read()
L=raw.split(b'\n')
p1='| R1697 |'.encode('utf-8'); p2='**R1697（'.encode('utf-8')
for i,l in enumerate(L):
    if l.startswith(p1) or l.startswith(p2):
        print(i+1, len(l), l[:90].decode('utf-8','replace'))
print()
b=L[1193].decode('utf-8','replace')
print('R1697 body len',len(b))
print(b[:800]); print('...'); print(b[-600:])
