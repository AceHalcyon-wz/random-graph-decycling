import sys,shutil,time,os
sys.stdout.reconfigure(encoding='utf-8')
MD=r'D:/Users/15272/Desktop/AI4MATH/随机图去环数.md'
raw=open(MD,'rb').read()
add1=r'**R1697 增量（证据等级）**：载体长度律已由拟合升级为精确闭式（定理 R1697-A/B）：$\mathbb E Y_\ell$ 的 Lagrange 单和经 Vandermonde 收缩成单二项式，指数倾斜 $\ln w-\ln d-\ln\frac{dn/2}{k}=0$ 精确、曲率 $-\frac{2(d-2)}{dn}$，故 $a_{\mathrm{fixed}}=1$、$a_{\mathrm{agg}}=\frac12$、$N_{\mathrm{eff}}/\sqrt n\to\sqrt{\pi d/(2(d-2))}$（**更正 R1696 的 $0.4356$ 与 $\nu=0.56\pm0.03$**），半质量点 $0.71\sqrt n$、模态恒为 $\ell=3$。对审稿的意义：$(H1a)$（载体类数 $\asymp\sqrt n$）从数值律变成可推导的结构事实，$(H1b)$（$\bar\rho\propto n^{-1.26}$）仍是数值；升档序（12.4）不变。'+'\n'+r'**R1698 增量（证据等级 + 结论撤销）**：简单图侧 pf 计数得到精确 stub-双射分解（$A$ 为 pf $\Rightarrow$ $B$ 必独立、割边集是行和 $d$、列和 $d-\deg_H$ 的 0-1 矩阵；四点穷举精确验证），并识别 0-1 约束的指数代价恰为 $(n-k)\ln d!$（配置模型简单性修正）$\Rightarrow$ $h^{\mathrm{simple}}_{\mathrm{pf}}(d)=c_d(d)$ 对一切 $d$（$z_c=d!z_\infty$ 严格）：$(A)$ 在 $d\le4$ 由数值下界 $0.339/0.171$ 升级为解析率 $c_3/c_4$，简单图 pf 悬崖 $d^*_{\mathrm{pf}}=4.7410$ 解析继承；同时**撤销 R1690 的率差 $\delta=-0.00519$ 与 R1692 的 $e^{\delta n}$ 因子**（改为 $Q_n\to Q_\infty=2.847\pm0.029$，$\chi^2=0.24/6$）。对审稿的意义：12.3 里「二阶矩与大偏差率只有数值证据」一条对 $(A)$ 的指数侧不再成立；$(B)$ 的硬核收窄为同一 $c_d$ 的 Laplace/重叠类一致化与 $Q_\infty$ 的解析常数。'+'\n'
anchor='### 12.3 '.encode('utf-8')
idx=[i for i,l in enumerate(raw.split(b'\n')) if l.startswith(anchor)]
assert len(idx)==1, idx
lines=raw.split(b'\n')
i=idx[0]
assert add1.count('@')==0 and chr(13) not in add1 and chr(9) not in add1
cr0=raw.count(b'\r'); lf0=raw.count(b'\n'); d0=raw.count(b'$')
out=b'\n'.join(lines[:i]+[add1.rstrip(chr(10)).encode('utf-8')]+lines[i:])
assert out.count(b'\r')==cr0, (cr0,out.count(b'\r'))
assert out.count(b'\n')==lf0+2, (lf0,out.count(b'\n'))
ts=time.strftime('%Y%m%d_%H%M%S')
shutil.copy2(MD,'logs/backups/随机图去环数.%s.md'%ts)
open(MD,'wb').write(out)
print('S12 WROTE',len(raw),'->',len(out),'backup',ts,'dollars',d0,'->',out.count(b'$'))
