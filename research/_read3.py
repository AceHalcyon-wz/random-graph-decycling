
import sys
sys.stdout.reconfigure(encoding='utf-8')
raw=open('随机图去环数.md','rb').read(); L=raw.split(b'\n')
for i in range(84,100):
    print(i+1, L[i].decode('utf-8')[:600])
