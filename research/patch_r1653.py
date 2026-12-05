
import sys, shutil, time
sys.stdout.reconfigure(encoding='utf-8')
MD=r'D:/Users/15272/Desktop/AI4MATH/随机图去环数.md'
raw=open(MD,'rb').read()
cr0=raw.count(b'\r'); lf0=raw.count(b'\n')
reps=[
 (r'在 $k\ge15$ 时为 $0.0054$–$0.0119$', r'在 $k\ge20$ 时为 $0.0054$–$0.0119$（$k=10,15$ 两个点升到 $0.0206,0.0186$）'),
 (r'可用的 $12$ 个 $(d,n)$ 点的', r'r1766 的 $11$ 个可用点里（$12$ 个中 $d=4,n=20$ 一点因取整被剔除）'),
]
for old,new in reps:
    ob=old.encode('utf-8'); nb=new.encode('utf-8')
    cnt=raw.count(ob)
    print('replace count',cnt,'for',old[:40])
    assert cnt==1,(cnt,old)
    raw=raw.replace(ob,nb)
assert raw.count(b'\r')==cr0 and raw.count(b'\n')==lf0
ts=time.strftime('%Y%m%d_%H%M%S')
shutil.copy2(MD,'logs/backups/随机图去环数.%s.md'%ts)
open(MD,'wb').write(raw)
print('PATCHED',len(raw),'CR',raw.count(b'\r'),'LF',raw.count(b'\n'),'backup',ts)
lines=raw.split(b'\n')
for i,l in enumerate(lines):
    if b'R1653' in l: print(' line',i+1,'len',len(l),'pipes',l.count(b'|'),'dollars',l.count(b'$'))
