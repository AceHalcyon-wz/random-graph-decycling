import glob,sys
sys.stdout.reconfigure(encoding='utf-8')
doc=[p for p in glob.glob('*.md') if p.startswith('随机图')][0]
L=open(doc,'rb').read().split(b'\n')
print('doc',doc,'lines',len(L))
for i in (1492,1502,1503,1504,1505,1506,1507):
    print(i+1,'pipes=%d'%L[i].count(b'|'),L[i].decode()[:260])
    print()
