# -*- coding: utf-8 -*-
import re, sys
sys.stdout.reconfigure(encoding='utf-8')
body = r'''**R1658（重叠指数定理与 $(B)$ 的二变量归约：二阶矩比率的指数由显式速率函数 $\Psi_d(\tau,w)$ 承担，对角恒等式 $\Psi_d(b^2,w_*)=2(H(b)-r_\infty)$ 精确成立（$10^{-30}$），临界维数 $d_c=4.382807$ 分离 $(B)$ 的成立与指数失败，$d=5,6$ 的预测速率与 R1656 实测吻合到 $10^{-6}$，$d=7,8$ 的新预言被精确枚举以 $0.05\%$ 验证）**
(i) 动机：R1656 把配置模型二阶矩比率 $\mathrm{ratio}^{\mathrm{CM}}=\mathbb E_{\mathrm{CM}}X^2/(\mathbb E_{\mathrm{CM}}X)^2$ 的指数二分律钉成数值事实（$d\le4$ 收敛到常数 $K_4=2.00$、$K_3=1.1339$；$d\ge5$ 按 $e^{\gamma_d n}$ 发散，$\gamma_5=0.048948$、$\gamma_6=0.237977$），但没有机制解释，也没有任何可检的解析预言，$(B)$ 的解析因此仍未闭合。本轮把「对所有重叠 $t$ 与所有配对型 $j$ 求和」压缩成一个二维变分问题，从而 (1) 给出解析判决，(2) 把 $(B)$ 从 $n$ 维计数问题归约为一个二维微积分不等式。
(ii) 速率函数：R1650 的精确公式 $Q(t)=\frac{1}{(dn-1)!!}\sum_j\frac{s_1!s_3!}{j!(s_1-j)!(s_3-j)!}\frac{s_0!}{(s_0-R_j)!}(s_0-R_j-1)!!$（$s_1=s_3=d(m-t)$、$s_2=dt$、$s_0=d(n-2m+t)$、$R_j=s_1+s_2+s_3-2j$）在 $\tau=t/n$、$w=j/n$ 下逐项 Stirling 展开（记 $b=m/n=1-\alpha$、$\sigma=d(b-\tau)$、$\rho=d(1-2b+\tau)$、$r=2\sigma+d\tau-2w$、$\lambda=\rho-r$，$\alpha=d/(2d-2)$）：
$\frac1n\log Q(t)=\Psi_d(\tau,w)+O(\frac{\log n}{n})$，$\Psi_d=H(b)+bH(\frac{\tau}{b})+(1-b)H(\frac{b-\tau}{1-b})+2\sigma H(\frac{w}{\sigma})+(w\ln w-w)+\rho H(\frac{r}{\rho})+r\ln r-r+\frac{\lambda}{2}(\ln\lambda-1)-\frac d2(\ln d-1)$，$H$ 为二元熵。
关键结构性事实是 $\log n$ 系数的**精确相消**：$j!$ 给 $+w$、$(s_0)_{R_j}=\frac{s_0!}{(s_0-R_j)!}$ 给 $+r$、$(s_0-R_j-1)!!$ 给 $+\lambda/2$、分母 $(dn-1)!!$ 给 $-d/2$，合计 $w+\frac{\rho+r}{2}-\frac d2=w+\frac{d-2w}{2}-\frac d2=0$（用到块体积恒等式 $\rho+r=d-2w$）。故每个 $(t,j)$ 项的 $n$ 幂次只来自 $N_t=\binom nm\binom mt\binom{n-m}{m-t}$ 三个二项式的 Stirling 修正（合计 $n^{-3/2}$），这正是比率 $\Theta(1)$ 的必要条件，也把 R1656 观测到的 $(3/2)\ln n$ 修正解释掉。
(iii) 对角恒等式（本轮主定理）：令 $\tau=b^2$ 并取驻点 $w_*=-\frac{A}{2}+\frac12\sqrt{A^2+4\sigma^2}$（$A=\rho-d\tau$，等价闭式 $w_*=\frac{d}{2(d-1)^2}\big(\frac12\sqrt{4(d-1)^2+d^2(d-2)^2}-(d-1)\big)$，由驻点方程 $(\sigma-w)^2=w\lambda$ 解出，该方程对任意 $\tau$ 成立、是本框架第二个闭式结构），则
$\Psi_d(b^2,w_*)=2\big(H(b(d))-r_\infty(d)\big)$ 恒等成立，$b=\frac{d-2}{2d-2}$。
验证：差式经 $\log$ 与根式合并后在 $d=3,\,3.5,\,4,\,4.38280704,\,4.7,\,5,\,6,\,10$ 处的数值为 $10^{-30}$ 量级（$30$ 位精度算术）；结构解释是：对角点 $\tau=b^2$ 恰是两份**独立随机** $B$ 的期望重叠，此时两份的独立性使指数恰为单份速率的两倍。数值 $w_*$：$d=3$ 给 $3/16$、$d=4$ 给 $4/9$、$d=5$ 给 $45/64$、$d=6$ 给 $24/25$（全为有理数）。
(iv) 临界维数与 $(B)$ 的判决：对角点的局部稳定性由 Hessian $H_d=\nabla^2\Psi_d(b^2,w_*)$ 判定，其较大的特征值在 $d_c=4.3828070398738$ 处过零：$d=4$ 时 $-0.3496$、$4.2$ 时 $-0.1433$、$4.4$ 时 $+0.0117$、$5.0$ 时 $+0.2943$；$d_c$ 处 $H_d\approx(-154.85,\,-42.10;\,-42.10,\,-11.44)$，$\lambda_{\max}=5.1\times10^{-4}$。全局最大化 $\max_{\tau,w}\Psi_d$：$3\le d\le d_c$ 时取在对角点（超额 $\gamma_d\equiv\max\Psi_d-2(H-r_\infty)$ 为零），$d>d_c$ 时离开对角点（$d=5$：$\tau^*=0.3105$ 对 $b^2=0.1406$、$w^*=0.0784$；$d=6$：$0.3802$ 对 $0.1600$、$w^*=0.0117$；$d\to\infty$ 时 $\tau^*\to b$、$w^*\to0$），即「两份副本几乎完全重叠」的团簇构型接管。于是
$\lim_n\frac1n\log\mathrm{ratio}^{\mathrm{CM}}=\gamma_d$，且 $\gamma_d=0\iff d\le d_c$，$(B)$ 在配置模型侧当且仅当 $d\le d_c$ 成立。
数值：$\gamma=0.048949582(d=5)$、$0.132036226(5.5)$、$0.237978069(6)$、$0.488983048(7)$、$0.767272726(8)$、$1.358157771(10)$、$1.969981526(12)$。
(v) 判定性检验（三条独立证据）：(a) 与 R1656 实测指数比对：$\gamma_5$ 预测 $0.0489496$ 对实测 $0.048948$（差 $1.6\times10^{-6}$）、$\gamma_6$ 预测 $0.2379781$ 对实测 $0.237977$（差 $1\times10^{-6}$）。(b) **新预言被独立精确枚举验证**：$d=7$（$n=84,168,336$）给 $\ln\mathrm{ratio}/n=0.501457,0.494872,0.491794$，按 $c/n$ 外推得 $0.488717$（预测 $0.488983$，差 $0.05\%$）；$d=8$（$n=112,224$）给 $0.780686,0.774193$，外推 $0.767699$（预测 $0.767273$，差 $0.06\%$）；重叠率同步收敛到 $\tau^*$（$d=7$：$0.4111$ 对 $0.41033$；$d=8$：$0.4278$ 对 $0.42618$）。(c) **大 $n$ 精确求和**对速率函数本身的验证：$\frac1n\log\mathbb E X^2=\max\Psi_d-\frac{\ln n}{n}+\frac{c_d}{n}+o(n^{-1})$，$d=4$（$n=300,600,1200$）给 $0.559786,0.566437,0.570328$ 对 $\max\Psi_4=0.575364$，偏差乘 $n$ 再减 $\ln n$ 得常数 $c_4=-1.03..-1.05$；$d=3$（$200,400,800$）给 $c_3=-0.363..-0.366$；$d=5,6$ 分别约 $-0.95,-1.23$。重叠宽度的标度是纯 $n^{-1/2}$：$d=4$ 的 $t$ 标准差为 $0.02735,0.01977,0.01415$（$n=300,600,1200$），比值 $1.383,1.397\approx\sqrt2$，故鞍点**非退化**（$\sqrt n$ 个 $t$ 贡献），这与比率维持 $\Theta(1)$ 是同一件事。
(vi) 对证明链的推进：$(B)$ 在配置模型侧现在等价于一个**二维微积分不等式** $\Psi_d(\tau,w)\le2(H(b)-r_\infty)$（$3\le d\le d_c$，$\tau\in(0,b)$、$w\in(0,\sigma)$），而不再是 $n$ 维计数求和——这是 R1647 三条弱目标里的 $(B)$ 第一次获得有限维、可逐点检验的形式（对照 R1651 的 $\mathrm{ratio}^{\mathrm{simple}}\le\mathrm{ratio}^{\mathrm{CM}}/(\pi R_n^2)$ 在 $d=4$ 只给 $e^{3.75n}$，完全无用）。同一框架还给出常数 $K_d=\exp(c_d-2c_{E,d})$ 的算法（$c_{E,d}$ 是 $\mathbb E X$ 的同型常数），实测 $K_4=2.00$、$K_3=1.1339$，与 R1656 的 $K_4=2.00\pm0.02$ 一致。三个临界常数由此分层：$d_c=4.3828$（$(B)$ 的配置模型侧边界）$<d_R=4.5616$（$R_\infty$ 符号翻转）$<d^*=4.7410$（一阶矩指数零点），三者互不重合、各由不同机制控制。
(vii) 局限与下一步：(1) 速率函数是逐点 Stirling 的前导阶结论，其在整个 $(\tau,w)$ 域（尤其 $\tau\to b$ 时 $\sigma\to0$ 的退化边界）的一致有效性需单独论证；对角恒等式目前是 $10^{-30}$ 数值加结构论证，全符号证明待补。(2) 常数 $K_d$ 需要 Gaussian 前因子（$t$ 与 $j$ 两个方向的曲率、三个二项式的 Stirling 常数）的显式计算，这是下一轮靶。(3) 真正的 $(B)$ 对象是**过滤族** $X_{\mathrm{pf}}$：其条件测度把二阶矩换成两个伪森林事件的联合权重，速率函数需叠加「两份沿 $G[A]$ 的伪森林权重」的对数，同一 $(\tau,w)$ 框架可直接推广（把 $Q(t)$ 换成联合计数），这将是 $(A4)$ 最后的解析步。'''
ledger = r'''| R1658 | (A4) 重叠速率函数 $\Psi_d(\tau,w)$ 的显式构造（$\log n$ 系数精确相消，$\rho+r=d-2w$）、对角恒等式 $\Psi_d(b^2,w_*)=2(H(b)-r_\infty)$（$10^{-30}$、8 个 $d$ 值）、临界维数 $d_c=4.3828070398738$（对角 Hessian 退化）、超额 $\gamma_d$ 表（$d=5$：$0.0489496$ 对 R1656 实测 $0.048948$；$d=6$：$0.237978$ 对 $0.237977$）、$d=7,8$ 新预言被精确枚举验证到 $0.05\%$–$0.06\%$；$(B)$ 归约为二维不等式 | `COMPUTATIONALLY_VERIFIED` ｜ research/r1802_psi.py、r1803_exact_bign.py、r1804_psi_excess.py、r1805_critical.py、r1806_identity.py、r1807_d78.py |'''
appendix = r'''| R1658 | 见正文（重叠速率函数、对角恒等式、$d_c=4.382807$、$\gamma_d$ 表与三重检验、$(B)$ 的二变量归约） | `COMPUTATIONALLY_VERIFIED` ｜ research/r1802_psi.py、research/r1805_critical.py |'''
append = r'''（R1658 把配置模型二阶矩的指数压成二维变分问题：显式速率函数 $\Psi_d(\tau,w)$（$\log n$ 系数精确相消）、对角恒等式 $\Psi_d(b^2,w_*)=2(H(b)-r_\infty)$ 精确成立、临界维数 $d_c=4.382807$（对角 Hessian 退化）分离 $(B)$ 的成立域；超额 $\gamma_5=0.048950$、$\gamma_6=0.237978$ 与 R1656 实测吻合到 $10^{-6}$，新预言 $\gamma_7=0.488983$、$\gamma_8=0.767273$ 被 $d=7,8$ 精确枚举以 $0.05\%$ 证实。$(B)$ 因此在 $3\le d\le d_c$ 上归约为不等式 $\Psi_d(\tau,w)\le2(H(b)-r_\infty)$。）'''
def flat(s): return re.sub(r'\s*\n\s*',' ',s).strip()
names=['body','ledger','appendix','append']
blocks=[flat(x) for x in [body,ledger,appendix,append]]
for nm,x in zip(names,blocks):
    assert '\n' not in x and '\r' not in x, nm
    assert '@' not in x, nm
    assert x.count('$')%2==0, (nm,x.count('$'))
    print(nm,'len',len(x),'dollars',x.count('$'),'pipes',x.count('|'))
assert blocks[0].startswith('**R1658（')
assert blocks[0].count('|')==0
assert blocks[1].count('|')==4 and blocks[2].count('|')==4,(blocks[1].count('|'),blocks[2].count('|'))
open('research/r1658_text.txt','w',encoding='utf-8',newline='').write('\n@@@\n'.join(blocks))
print('WROTE research/r1658_text.txt')
