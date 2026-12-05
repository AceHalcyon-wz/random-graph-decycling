
import sys, shutil, time, os
sys.stdout.reconfigure(encoding='utf-8')
MD=r'D:/Users/15272/Desktop/AI4MATH/随机图去环数.md'
raw=open(MD,'rb').read()
anchor=b'### 12.3 '
i=raw.find(anchor); assert i>0, 'anchor missing'
assert raw.count(anchor)==1, raw.count(anchor)
add1=r'- **R1699 增量（证据等级）**：0-1 割矩阵计数首次给到第六个精确点 $(4,12)$ 与 $(5,8)=32/167$，把 R1698 的 $R\ln d!+O(1)$ 代价钉为 $d=4$ 常数 $2.20$（$\mu$ 修正后 $0.28$）；硬伤：$(4,12)$ 的 $G$ 依赖 OEIS 单点核实，$d=3,5$ 的大 $k$ 仍无独立第二源。'
add2=r'- **R1700 增量（结构）**：彩虹分块把 0-1 约束写成随机分块事件，得到精确边际与无参数乘积式（20 类比值 $0.907$–$2.500$），把 (A) 的严谨化压成单条彩虹正相关不等式；硬伤：乘积式只是经验夹逼，$R\le4$ 无渐近证据。'
add3=r'- **R1701 增量（判决）**：系数形式 $\#\mathcal M=[x^r]e_d^R$ 与双侧 DP 把精确计算推到 $k=320$，六族 31 点定出 $\ln\mathbb P=-\lambda(r)/2+O(1/R)$ 且乘积式渐近精确（$R=160$ 时 $1.00356$），并给一致下界 $\mathbb P\ge e^{-(d-1)^2/2}$；硬伤：定律仍为拟合数值，严格化依赖双边缘 Poisson 零概率逼近引理，尚未写出证明。'
adds=[add1,add2,add3]
for s in adds:
    assert '@' not in s and s.count('$')%2==0, s[:20]
blk=('\n'.join(adds)+'\n').encode('utf-8')
cr0=raw.count(b'\r'); lf0=raw.count(b'\n'); d0=raw.count(b'$')
out=raw[:i]+blk+raw[i:]
assert out.count(b'\r')==cr0, (cr0,out.count(b'\r'))
assert out.count(b'\n')==lf0+3, (lf0,out.count(b'\n'))
assert out.count(b'$')==d0+40, (d0,out.count(b'$'))
ts=time.strftime('%Y%m%d_%H%M%S')
shutil.copy2(MD,'logs/backups/随机图去环数.%s.md'%ts)
open(MD,'wb').write(out)
print('S12 WROTE',len(raw),'->',len(out),'backup',ts)
