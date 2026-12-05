
import sys
sys.stdout.reconfigure(encoding='utf-8')
raw=open(r'D:/Users/15272/Desktop/AI4MATH/随机图去环数.md','rb').read()
L=raw.split(b'\n')
for i in list(range(1528,1535))+list(range(1540,1548))+list(range(2078,2083)):
    t=L[i].decode('utf-8')
    print(i+1,'pipes',t.count('|'),'len',len(t))
    print('   ',t[:260])
