import sys
sys.stdout.reconfigure(encoding='utf-8')
p=r'D:/Users/15272/Desktop/AI4MATH/随机图去环数.md'
b=open(p,'rb').read()
L=b.split(b'\n')
print('bytes=%d lines=%d CR=%d'%(len(b),len(L),b.count(b'\r')))
for ln in (1526,1527,1528,1529,2053,2054,2055,2056,2057):
    t=L[ln-1].decode('utf-8')
    print('--- line %d (len %d) ---'%(ln,len(t)))
    print(t[:700])
print('=== head of R1640 body line 1137 (first 300) ===')
print(L[1137-1].decode('utf-8')[:300])
