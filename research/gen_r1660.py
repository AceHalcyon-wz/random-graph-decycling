# -*- coding: utf-8 -*-
import re, sys
sys.stdout.reconfigure(encoding='utf-8')
body = r'''**R1660（过滤概率 $U_n$ 的精确前因子：奇异点重合使指数变为 $1/4$，$U_n=C_u(d)\,n^{1/4}e^{-a_d n}(1+O(n^{-1/2}))$，$C_u$ 有闭式且与精确闭式在 $n\le3050$ 吻合到 $10^{-4}$）**
(i) 动机：R1654 用单圈扇区生成函数给出 $U_n$ 的**精确闭式** $U_n=2^{dk}c_k/[\binom{dk}{2k}(2k-1)!!]$（$c_k=k![x^k]F$，$F=\sqrt{(1+B)/(1+(2-d)B)}$，$B=xG'(B)$）与精确指数 $a_d=\frac d2\ln\frac d{d-1}-\frac{d\ln2}{2(d-1)}$，但 $U_n$ 的 $n$ 幂次未知；R1653 的 $a_d$ 拟合系统性偏低也需要解释。本轮做 $F$ 的奇异分析，发现两个奇点**恰在同一点**，从而幂次不是 $O(1)$ 而是 $n^{1/4}$。
(ii) 定理 1（奇异点重合，指数 $-1/4$）：$G(u)=((1+u)/2)^d$、$B=xG'(B)$ 的 Lagrange 分支点由 $G'(B_*)=B_*G''(B_*)$ 给出，即 $B_*=1/(d-2)$（$d=3,4,5,6$ 时 $B_*=1,\frac12,\frac13,\frac14$，对应 $x_*=2^d(d-2)^{d-2}/(d(d-1)^{d-1})=\frac23,\frac{16}{27},\frac{27}{40},\frac{8192}{9375}$）；而分母 $1+(2-d)B$ 的零点**恰是同一个** $B_*$。于是 $\delta=B_*-B\propto(x_*-x)^{1/2}$ 且 $1+(2-d)B=(d-2)\delta$，故
$F\approx a_0\,x_*^{-1/4}(1-x/x_*)^{1/4}$ 的负幂：$F(x)\sim a_0\,x_*^{-1/4}\,(1-x/x_*)^{-1/4}$，$a_0=\sqrt{\frac{1+B_*}{d-2}}\Big(\frac{\lvert x''(B_*)\rvert}{2}\Big)^{1/4}$，
即指数为 $-1/4$（一般情形为 $-1/2$）。数值：$a_0=0.90360200(3),\,0.81649658(4),\,0.81903626(5),\,0.85965595(6)$（与沿实轴的直接极限逐位一致）。
(iii) 定理 2（$U_n$ 的精确前因子）：transfer 定理给 $[x^k]F\sim a_0x_*^{-1/4}x_*^{-k}k^{-3/4}/\Gamma(\frac14)$，代入 $U_n=2^{dk}k![x^k]F/[\binom{dk}{2k}(2k-1)!!]$（$k=\alpha n$）并化掉 $k\ln k$、$k\ln2$、$k$ 项，得
$U_n=C_u(d)\,n^{1/4}\,e^{-a_d n}\big(1+O(n^{-1/2})\big)$，
$\log C_u=\frac14\ln\alpha+\ln a_0-\frac14\ln x_*-\ln\Gamma(\frac14)+\ln(2\pi)+\frac12\ln\frac{2(d-2)}{d}-\frac12\ln2$。
数值：$C_u=0.931115(3),\,1.030449(4),\,1.078504(5),\,1.107289(6)$。注意 $\Gamma(\frac14)=3.6256099\ldots$ 的出现证明前因子不是有理数，也证明此前把 $U_n$ 写成 $e^{-a_dn}$ 乘 $O(1)$ 常数的做法是错的。
(iv) 验证（全用精确闭式，不依赖 Monte Carlo）：在 $n$ 到 $2440/2838/2992/3050$ 处把 $\log U_n+a_dn-\frac14\ln n$ 对 $n^{-1/2}$ 作外推，得 $\log C_u=-0.071451(3),\,0.029926(4),\,0.075508(5),\,0.101847(6)$，与解析值 $-0.071372,\,0.029994,\,0.075575,\,0.101915$ 的差为 $-6.7\times10^{-5}$ 到 $-7.8\times10^{-5}$（四点同号同量级，正是 $O(n^{-1/2})$ 的残余）；若误用 $O(1)$ 前因子，残差会随 $n$ 单调增长约 $\frac14\ln n$，一眼可辨。
(v) 推论 1（$(A)$ 的加强）：$\log\mathbb E X_{\mathrm{pf}}=n\big(H(b)-r_\infty-a_d\big)-\frac14\ln n+c_E+\log C_u+o(1)$；$d=4$ 即 $0.174416\,n-\frac14\ln n+0.209669$，故 $(A)$ 可写成显式的 $\mathbb E X_{\mathrm{pf}}\ge c\,n^{-1/4}e^{0.174416\,n}$（此前只能给出 $e^{(0.174416-o(1))n}$）。
(vi) 推论 2（解释 R1653 的系统偏差）：把 $\log U_n/n$ 对 $1/n$ 拟合时，$\frac14\ln n/n$ 项会把截距抬高，故 $\lvert a_d\rvert$ 系统性低估（$n\approx60$ 时 $\frac14\ln60/60=0.0170$，与 R1653 的 $0.1050$ 对精确 $0.1133$ 的缺口 $0.0083$ 同量级，差额由其他 $1/n$ 项抵消），这解释了 R1654 观察到的「拟合 $a_d$ 全为欠估」。
(vii) 附带（离对角鞍点的定量核对，$d\ge d_c$）：用同一精确求和给 $\mathrm{ratio}/e^{\gamma_dn}$：$d=5$ 在 $n=120,240,480$ 为 $1.650,\,1.537,\,1.521$；$d=6$ 在 $n=60,120,240,480$ 为 $1.813,\,1.745,\,1.722,\,1.712$。指数 $\gamma_d$ 因此被定量确认（相对偏差已稳定在 $10^{-3}$ 量级的 $1/n$ 漂移上），而把连续 Laplace 前因子直接搬过去给 $59.7(d=5)/67.2(d=6)$，与实测差一个 $e^{-3.67}$ 的常数：该处 $w_*$ 靠近 $w\to0$ 边界（$d=6$ 时 $w_*=0.0117$），格点离散与边界层效应不能忽略，列为开放项。
(viii) 意义与下一步：$(A)$ 的幂次结构现在完全解析（速率 $H-r_\infty-a_d$ 精确、前因子 $n^{-1/4}$ 精确、常数含 $\Gamma(\frac14)$）；这也说明**过滤族的 $n$ 幂次非平凡**，两副本量 $\bar V_n$ 与 $U_n^2$ 的幂次组合将决定 R1652 恒等式 (2) 的常数，从而决定 $\sqrt n$ 律常数 $C$（R1618 的 $0.2107\pm0.0084$）——这是下一轮的靶：对 $\bar V_n$ 做同型奇异分析（四块结构下 $G[A]$ 与 $G[A']$ 共享块 0 的边）。'''
ledger = r'''| R1660 | (A4) $U_n$ 精确前因子：Lagrange 分支点 $B_*=1/(d-2)$ 与 $1+(2-d)B$ 零点重合 $\Rightarrow F\sim a_0x_*^{-1/4}(1-x/x_*)^{-1/4}$ $\Rightarrow$ $U_n=C_un^{1/4}e^{-a_dn}(1+O(n^{-1/2}))$，$C_u=0.931115/1.030449/1.078504/1.107289$（$d=3..6$），与精确闭式差 $\le8\times10^{-5}$（$n\le3050$）；另核对 $d\ge d_c$ 的 $\gamma_d$ | `COMPUTATIONALLY_VERIFIED` ｜ research/r1817_Upf_prefactor.py、r1818_Upf_quarter.py、r1819_Upf_final.py、r1816_offdiag.py |'''
appendix = r'''| R1660 | 见正文（$U_n$ 的 $1/4$ 幂次与前因子 $C_u$ 闭式、$(A)$ 的显式下界、R1653 偏差解释、$d\ge d_c$ 的 $\gamma_d$ 核对） | `COMPUTATIONALLY_VERIFIED` ｜ research/r1819_Upf_final.py |'''
append = r'''（R1660 揭出过滤族的幂次结构：$B$ 的 Lagrange 分支点 $B_*=1/(d-2)$ 与 $1+(2-d)B$ 的零点恰重合，使 $F$ 的奇异指数为 $-1/4$ 而非 $-1/2$，故 $[x^k]F\sim k^{-3/4}$、$U_n\propto n^{1/4}$：$U_n=C_u(d)n^{1/4}e^{-a_dn}(1+O(n^{-1/2}))$，$C_u$ 有含 $\Gamma(1/4)$ 的闭式，$d=3..6$ 为 $0.931115/1.030449/1.078504/1.107289$，与精确闭式在 $n\le3050$ 上差 $\le8\times10^{-5}$。$(A)$ 由此加强为 $\mathbb E X_{\mathrm{pf}}\ge c\,n^{-1/4}e^{0.174416n}$（$d=4$），R1653 的 $a_d$ 欠估也由 $\frac14\ln n/n$ 解释。）'''
def flat(s): return re.sub(r'\s*\n\s*',' ',s).strip()
names=['body','ledger','appendix','append']
blocks=[flat(x) for x in [body,ledger,appendix,append]]
for nm,x in zip(names,blocks):
    assert '\n' not in x and '\r' not in x, nm
    assert '@' not in x, nm
    assert x.count('$')%2==0, (nm,x.count('$'))
    print(nm,'len',len(x),'dollars',x.count('$'),'pipes',x.count('|'))
assert blocks[0].startswith('**R1660（')
assert blocks[0].count('|')==0, blocks[0].count('|')
assert blocks[1].count('|')==4 and blocks[2].count('|')==4,(blocks[1].count('|'),blocks[2].count('|'))
open('research/r1660_text.txt','w',encoding='utf-8',newline='').write('\n@@@\n'.join(blocks))
print('WROTE research/r1660_text.txt')
