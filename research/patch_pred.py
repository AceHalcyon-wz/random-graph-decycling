# -*- coding: utf-8 -*-
import sys, shutil, time
sys.stdout.reconfigure(encoding='utf-8')
MD='D:/Users/15272/Desktop/AI4MATH/随机图去环数.md'
raw=open(MD,'rb').read(); txt=raw.decode('utf-8')
cr0=raw.count(b'\r'); lf0=raw.count(b'\n')
shutil.copy2(MD,'logs/backups/随机图去环数.%s.md'%time.strftime('%Y%m%d_%H%M%S'))
o1='$d=4$ 有限 $n$ 预言 $2.456(90)/2.511(150)/2.568(300)$'
n1='$d=4$ 有限 $n$ 预言 $2.4556(90)/2.5087(150)/2.5683(300)$（其中 $n=300$ 的 $k=200$ 由 $k^{-1/2}$ 尾拟合外推）'
o2='$d=4$ 的有限 $n$ 预言为 $2.456(90)$、$2.511(150)$、$2.568(300)$'
n2='$d=4$ 的有限 $n$ 预言为 $2.4556(90)$、$2.5087(150)$（EGF 精确）与 $2.5683(300)$（按 $k^{-1/2}$ 尾拟合外推）'
assert txt.count(o1)==1 and txt.count(o2)==1, (txt.count(o1),txt.count(o2))
txt=txt.replace(o1,n1).replace(o2,n2)
b=txt.encode('utf-8')
assert b.count(b'\r')==cr0 and b.count(b'\n')==lf0, (b.count(b'\r'),b.count(b'\n'))
open(MD,'wb').write(b)
print('patched bytes %d -> %d CR %d LF %d'%(len(raw),len(b),b.count(b'\r'),b.count(b'\n')))
print('2.456 left:',txt.count('2.456(90)'),' 2.4556:',txt.count('2.4556(90)'))
