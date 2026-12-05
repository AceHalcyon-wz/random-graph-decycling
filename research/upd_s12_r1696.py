# -*- coding: utf-8 -*-
import sys,shutil,time,os
sys.stdout.reconfigure(encoding='utf-8')
P=r'D:/Users/15272/Desktop/AI4MATH/随机图去环数.md'
raw=open(P,'rb').read()
lines=raw.split(b'\n')
anchor=b'### 12.3 '
idx=[i for i,l in enumerate(lines) if l.startswith(anchor)]
assert len(idx)==1, idx
add=(r'**R1696 增量（证据等级）**：$(H1)$ 的 $\sqrt n$ 稀释因子被识别为**载体类计数**：CM 闭式的精确求值（快速 Lagrange 单和，$n\le2880$）给固定长度 $\ln\mathbb E Y_\ell=c_dn-\ln n+O(1)$（$d=3..6$，率与 R1687-B 的精确 $c_d$ 差 $\le3\times10^{-5}$），$\mathrm{share}_\ell\sqrt n$ 在 $\ell/\sqrt n$ 上塌缩 $3$–$8\%$，$N_{\mathrm{eff}}=1/\sum\mathrm{share}_\ell^2$ 的指数 $0.53$–$0.58$（局部 $0.514$–$0.529$，趋向 $1/2$，$d$-普适）；过滤不变性（$f_\ell$ 为 $\ell$-常数、CM 闭式预言简单侧 $N_{\mathrm{eff}}$ 到 $1$–$14\%$）说明该几何律在简单图侧同样成立。对审稿的意义：R1618–R1624 经验律 $Cn^{-1/2}$ 中的 $n^{-1/2}$ 因子不再只是拟合事实，它等于载体长度可行类数 $\asymp\sqrt n$；但载体类计数指数仍属数值证据（局部 $0.514$–$0.529$），不进证明链，$(B)$ 的剩余硬核缩窄为 $(H1b)$ $\bar\rho\propto n^{-1.26}$。升档序（12.4）不变。')
cr0=raw.count(b'\r'); lf0=raw.count(b'\n')
lines.insert(idx[0],add.encode('utf-8'))
out=b'\n'.join(lines)
assert out.count(b'\r')==cr0, (out.count(b'\r'),cr0)
assert out.count(b'\n')==lf0+1
assert out.count(b'$')%2==0, out.count(b'$')
assert add.count('@')==0
ts=time.strftime('%Y%m%d_%H%M%S')
os.makedirs(r'D:/Users/15272/Desktop/AI4MATH/logs/backups',exist_ok=True)
shutil.copy2(P,r'D:/Users/15272/Desktop/AI4MATH/logs/backups/随机图去环数.'+ts+'.md')
open(P,'wb').write(out)
print('OK',len(raw),'->',len(out),'before line',idx[0]+1,'dollars',out.count(b'$'),'backup',ts)
