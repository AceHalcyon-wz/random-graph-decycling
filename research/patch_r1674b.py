
import sys,shutil,time,os
sys.stdout.reconfigure(encoding='utf-8')
MD=r'D:/Users/15272/Desktop/AI4MATH/随机图去环数.md'
raw=open(MD,'rb').read()
cr0=raw.count(b'\r'); lf0=raw.count(b'\n')
pairs=[
 (r'；$n\le18$ 时支撑过窄，前三块不可分，故表从 $n=21$ 起有效',
  r'；$n=12,15$ 时支撑过窄使 $\mathrm{core}$ 通道为空，$n=18$ 起四项齐备，表从 $n=21$ 起更稳定'),
 (r'$w_k$ 可忽略，$n=36$ 时 $2.3\times10^{-7}$',
  r'$w_k=1/\binom nk$ 可忽略，$n=36$ 时 $8.0\times10^{-10}$'),
]
for a,b in pairs:
    A=a.encode('utf-8'); B=b.encode('utf-8')
    c=raw.count(A)
    assert c==1,(c,a[:30])
    raw=raw.replace(A,B)
assert raw.count(b'\r')==cr0 and raw.count(b'\n')==lf0
ts=time.strftime('%Y%m%d_%H%M%S')
os.makedirs('logs/backups',exist_ok=True)
shutil.copy2(MD,'logs/backups/随机图去环数.%s.md'%ts)
open(MD,'wb').write(raw)
print('patched bytes',len(raw),'LF',raw.count(b'\n'),'CR',raw.count(b'\r'),'backup',ts)
