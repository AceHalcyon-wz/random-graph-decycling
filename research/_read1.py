
import sys
sys.stdout.reconfigure(encoding='utf-8')
raw=open('随机图去环数.md','rb').read()
L=raw.split(b'\n')
for i in list(range(34,42))+list(range(52,60))+list(range(1040,1070)):
    print(i+1, L[i].decode('utf-8')[:400])
