
import sys,re
sys.stdout.reconfigure(encoding='utf-8')
raw=open('随机图去环数.md','rb').read()
L=raw.split(b'\n')
for i,l in enumerate(L):
    t=l.decode('utf-8')
    if ('ratio' in t) and (len(t)>400):
        print(i+1,'len',len(t))
        print('  ',t[:700])
        print()
