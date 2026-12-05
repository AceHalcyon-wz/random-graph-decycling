# -*- coding: utf-8 -*-
import re, sys
sys.stdout.reconfigure(encoding='utf-8')
body = r'''**R1659（Laplace 前因子定理：配置模型二阶矩比率的常数项精确求出，$K_4=2$、$K_3=3/\sqrt7$；一阶矩次阶常数闭式 $c_E(d)=\frac12\ln\frac{d}{4\pi b(1-b)}$）**
(i) 动机：R1658 给出指数二分律（$\gamma_d=0$ 当 $d\le d_c$）与「比率 $\to$ 常数」的定性结论，但常数 $K_d$ 只有数值（$K_4\approx2.00\pm0.02$、$K_3=1.1339$）。本轮把显式 Stirling 展开做到 $O(1)$ 并叠加二维格点 Laplace，把常数算成闭式：$d=4$ 恰为 $2$、$d=3$ 恰为 $3/\sqrt7$。
(ii) 一阶矩的次阶（引理）：$p_{\mathrm{CM}}=(dk)_{dm}\,\mathrm{dfact}(dk-dm)/\mathrm{dfact}(dn)$，且 $dk-dm=dn/(d-1)$（因 $\alpha-b=1/(d-1)$）。用 $\log\mathrm{dfact}(M)=\frac M2\ln M-\frac M2+\frac12\ln2+O(1/M)$ 与 $\log(A)_B=A\ln A-(A-B)\ln(A-B)-B+\frac12\ln\frac{A}{A-B}+O(1/A)$，两个 $\frac12\ln2$ 相消，得
$\log p=-r_\infty(d)\,n+\frac12\ln\frac d2+o(1)$（数值：$d=4$ 残差 $0.346558$ 对 $\frac12\ln2=0.346574$；$d=3$ 的 $0.202723$ 对 $\frac12\ln\frac32=0.202733$）。配合 $\log\binom nm=nH(b)-\frac12\ln(2\pi n\,b(1-b))+O(1/n)$，
$\log\mathbb E X=n\big(H(b)-r_\infty\big)-\frac12\ln n+c_E(d)+o(1)$，$c_E(d)=\frac12\ln\frac{d}{4\pi b(1-b)}$；
数值核对：$c_E(3)=0.120782$（预测）对 $0.120697$（$n=4800$ 精确）、$c_E(4)=0.179674$ 对 $0.179598$。此前 R1656 只拟合出 $\ln n$ 系数与常数，本轮给出常数的闭式并解释了它来自「$p$ 的 $\frac12\ln(d/2)$」与「二项式的 $-\frac12\ln(2\pi nb(1-b))$」两项。
(iii) 每项幂次（引理）：单个最大项的 $n$ 幂次。四个二项式（$\binom nm,\binom mt,\binom{n-m}{m-t},\binom{s_3}{j}$）各贡献 $-\frac12\ln n$；其余 $n\ln n$ 系数合计 $w+r+\frac\lambda2-\frac d2=0$（块体积恒等式 $\rho+r=d-2w$）。故
$\max_{(t,j)}\text{项}=n^{-2}e^{n\Psi_d(\tau,w)}\,C_d\,(1+O(1/n))$，$C_d=\Big[\prod_{i\le4}\varphi_i\Big]^{-1/2}\Big(\frac{\sigma}{\sigma-w}\Big)^{1/2}\Big(\frac{\rho}{\lambda}\Big)^{1/2}$，$\varphi=\{b(1-b),\ \tau(1-\tau/b),\ \frac{(b-\tau)(1-2b+\tau)}{1-b},\ w(1-w/\sigma)\}$。
数值验证：$A_d\equiv\text{项}/(n^{-3/2}e^{n\Psi})$ 随 $n$ 按 $n^{-1/2}$ 衰减（$d=4$：$0.176788(300),0.125249(600),0.088730(1200),0.062772(2400)$），即幂次确为 $n^{-2}$。
(iv) 二维格点 Laplace（定理）：$t$ 与 $j$ 两个方向都是 $\sqrt n$ 宽（R1658 实测 $t$ 的标准差纯 $n^{-1/2}$），两个高斯和给出 $\ln(2\pi n)-\frac12\ln\lvert\det H_d\rvert$（$H_d=\nabla^2\Psi_d(b^2,w_*)$），于是
$\log\mathbb E X^2=n\max\Psi_d-\ln n+c_2(d)+o(1)$，$c_2(d)=\ln C_d+\ln(2\pi)-\frac12\ln\lvert\det H_d\rvert$。
数值：$c_2(4)=1.05280$（预测）对 $1.04988$（$n=2400$ 精确和）；$c_2(3)=0.36729$ 对 $0.36664$（$n=1600$）。
(v) 主定理（常数闭式）：合并 (ii)(iv) 得
$\log\mathrm{ratio}^{\mathrm{CM}}=\gamma_d\,n+\ln K_d+o(1)$，$K_d=\exp\big(c_2(d)-2c_E(d)\big)$。
在 $d=3,4$（对角鞍点，一切量均为有理数：$b,\tau=b^2,w_*,\sigma,\rho,r,\lambda,\det$）用 sympy 精确化简得
$K_4=2$（$\ln K_4-\ln2=0$，$50$ 位数值亦给 $1.3\times10^{-51}$），$K_3=3/\sqrt7=1.1338934190276817$（$K_3-3/\sqrt7=0$ 精确）。
所需有理数据：对角 Hessian $d=3$ 为 $(-\frac{568}9,-24,-\frac{40}3)$、$\det=\frac{7168}{27}$；$d=4$ 为 $(-\frac{477}4,-36,-\frac{45}4)$、$\det=\frac{729}{16}$。
(vi) 数值确认：$d=3$ 的比率序列 $1.133262(200)/1.133575(400)/1.133734(800)/1.133813(1600)$，缺口 $(3/\sqrt7-\mathrm{ratio})\cdot n=0.1262/0.1273/0.1275/0.1287$ 近常数 $\Longrightarrow$ 极限 $3/\sqrt7$；$d=4$ 的 $1.960743(300)/1.979027(600)/1.989119(1200)/1.994451(2400)/1.997197(4800)$，缺口乘 $n$ 为 $11.78/12.58/13.06/13.32/13.45$（缓升，含低阶项）$\Longrightarrow$ 外推极限 $2$。两条独立数值路径与解析式一致。
(vii) 意义：$(B)$ 的配置模型侧首次获得**显式常数**——$\mathbb E X^2\le K(\mathbb E X)^2$ 在 $d=3$ 取 $K=3/\sqrt7$、$d=4$ 取 $K=2$（渐近精确，且 $K(n)>K$ 仅 $O(1/n)$），而此前的可用界全是指数级的（R1651 的 $\mathrm{ratio}\le1/(\pi R_n^2)\sim e^{3.75n}$，完全无用）。结合 R1658 的 $\gamma_d=0$（$3\le d\le d_c$），配置模型侧 $(B)$ 在亚临界域内闭合且带显式常数。注意简单图侧的转移不能直接用 R1651 的不等式，必须走 R1652 的三条恒等式（那里 $\pi$ 与 $R_n^2$ 的指数须与 $J^2$、$S_{\mathrm{pf}}$ 相消）。
(viii) 边界与下一步：(a) 唯一未证的技术点是**均匀性**（Stirling 余项一致界 + 格点和与高斯积分的误差项），这是 $(B)$ 严格化的最后一步；(b) $d>d_c$ 时用离对角鞍点，同一机械给出 $\mathrm{ratio}=e^{\gamma_d n}K'_d$，$K'_d$ 未算；(c) 真正的靶是把同一前因子机械搬到**过滤族**：$\mathrm{ratio}^{\mathrm{simple}}_{\mathrm{pf}}=\mathrm{ratio}^{\mathrm{raw}}_{\mathrm{CM}}\cdot\pi\bar S_n/J_n^2$（R1652 恒等式 (3)），其中 $\pi$、$J_n$、$\bar S_n$ 的指数已解析（R1649 的 $\lambda_{\mathrm{CM}},\lambda_{\mathrm{cond}}$ 与 R1654 的 $a_d$），只差三者前因子——这将给出 $\sqrt n$ 律常数 $C$ 的解析预言（R1618 的 $C=0.2107\pm0.0084$），是下一轮靶。
(ix) 附带台账（新精确枚举，job bash-4187aad899954ca3）：$(4,36)$ 给 $\mathbb E_{\mathrm{simple}}X=7462.074681$、$\mathbb E_{\mathrm{CM}}X=6212.654358$、$R_n=1.201109$、$\pi=0.020406940$；$(4,39)$ 给 $17013.454459/14159.584041$、$R_n=1.201550$、$\pi=0.020640729$；$(3,36)$ 给 $R_n=1.257485$、$\pi=0.128019434$；$(3,40)$ 给 $R_n=1.256567$、$\pi=0.128751088$。由此 $c_\pi\equiv(-\ln\pi-\lambda_{\mathrm{CM}})n$ 对 $d=4$ 为 $5.108(36)/5.089(39)$（$\to5.05$）、$c_{P_1}\equiv(-\ln P_1-\lambda_{\mathrm{cond}})n$ 为 $5.261/5.241$（$\to5.24$），$\theta_4=c_\pi-c_{P_1}\approx-0.15$ 与 R1655 一致；$R_n$ 单调逼近 $1.206230$（$n=39$ 差 $0.0047$）与 $1.248849$（$n=40$ 差 $0.0077$），继续支持 R1649 闭式。'''
ledger = r'''| R1659 | (A4) Laplace 前因子定理：$\log p=-r_\infty n+\frac12\ln(d/2)+o(1)$、$c_E=\frac12\ln\frac{d}{4\pi b(1-b)}$、每项幂次 $n^{-2}$、$c_2=\ln C_d+\ln2\pi-\frac12\ln\lvert\det H_d\rvert$、$K_4=2$、$K_3=3/\sqrt7$（sympy 精确零）；另附 $(4,36)/(4,39)/(3,36)/(3,40)$ 精确 $R_n$ 与 $c_\pi,c_{P_1}$ | `COMPUTATIONALLY_VERIFIED` ｜ research/r1809_prefactor.py、r1810_laplace.py、r1811_pieces.py、r1813_Knum.py、r1815_Kexact.py |'''
appendix = r'''| R1659 | 见正文（前因子定理：$c_E$ 闭式、$n^{-2}$ 幂次、$K_4=2$、$K_3=3/\sqrt7$、精确 $R_n$ 补充） | `COMPUTATIONALLY_VERIFIED` ｜ research/r1815_Kexact.py、research/r1889_exactR_big.py |'''
append = r'''（R1659 把 R1658 的常数也算成闭式：一阶矩次阶 $c_E(d)=\frac12\ln\frac{d}{4\pi b(1-b)}$（由 $\log p=-r_\infty n+\frac12\ln\frac d2+o(1)$ 与 Stirling 二项式得出）、每项幂次 $n^{-2}$（四个二项式各 $-\frac12\ln n$，$n\ln n$ 系数由 $\rho+r=d-2w$ 消去）、二维格点 Laplace 给 $c_2=\ln C_d+\ln2\pi-\frac12\ln\lvert\det H_d\rvert$，故 $\log\mathrm{ratio}=\gamma_dn+\ln K_d+o(1)$；在有理鞍点数据下 sympy 精确给出 $K_4=2$、$K_3=3/\sqrt7$。$(B)$ 的配置模型侧至此有显式常数。）'''
def flat(s): return re.sub(r'\s*\n\s*',' ',s).strip()
names=['body','ledger','appendix','append']
blocks=[flat(x) for x in [body,ledger,appendix,append]]
for nm,x in zip(names,blocks):
    assert '\n' not in x and '\r' not in x, nm
    assert '@' not in x, nm
    assert x.count('$')%2==0, (nm,x.count('$'))
    print(nm,'len',len(x),'dollars',x.count('$'),'pipes',x.count('|'))
assert blocks[0].startswith('**R1659（')
assert blocks[0].count('|')==0
assert blocks[1].count('|')==4 and blocks[2].count('|')==4,(blocks[1].count('|'),blocks[2].count('|'))
open('research/r1659_text.txt','w',encoding='utf-8',newline='').write('\n@@@\n'.join(blocks))
print('WROTE research/r1659_text.txt')
