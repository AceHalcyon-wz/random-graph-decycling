# -*- coding: utf-8 -*-
import re, sys
sys.stdout.reconfigure(encoding='utf-8')
BT = chr(96)

BODY = r'''**R1645（(A4) 由「二阶矩不等式」改写为「对数方差有界 $+$ 对数切比雪夫」：两通道地板 $\Phi=(\sqrt{v_r}-\sqrt{v_p})^2$ 是逐图精确下界，在 $n=27$--$42$ 上为常数 $0.0160\pm0.0023$（$\chi^2=0.57/4$）；据此二阶矩界饱和在 $0.9866$ 而**不可能**趋于 $1$，但事件本身远非稀有（$\mathbb E X_{\mathrm{pf}}=e^{0.176n}$，对数涨落仅 $0.185$）；给出初等归约：只需 $\mathbb E\log X_{\mathrm{pf}}\ge cn$ 与 $\operatorname{Var}(\log X_{\mathrm{pf}})\le C$ 即得 $X_{\mathrm{pf}}>0$ whp（数值 $c=0.176$、$C\le0.045$）；相干基的闭合窗口收窄到 $n\approx27$--$30$，$n\ge33$ 时 $15$ 列可观测坐标库全部失败）**
(i) 三条引理。引理 A（初等，一行证明）：同一概率空间上的正随机变量 $U,V$，令 $Y=\log U$、$Z=\log V$，则 $\operatorname{Var}(Y+Z)=\operatorname{Var}Y+\operatorname{Var}Z+2\operatorname{Cov}(Y,Z)\ge(\sqrt{\operatorname{Var}Y}-\sqrt{\operatorname{Var}Z})^2$，等号 $\iff\operatorname{corr}(Y,Z)=-1$。取 $U=X_{\mathrm{raw}}$、$V=p=X_{\mathrm{pf}}/X_{\mathrm{raw}}$ 得**逐图**下界 $\operatorname{Var}(\log X_{\mathrm{pf}})\ge\Phi(G):=(\sqrt{v_r}-\sqrt{v_p})^2$，其中 $v_r=\operatorname{Var}(\log X_{\mathrm{raw}})$、$v_p=\operatorname{Var}(\log p)$；其等号亏损由精确恒等式 $\operatorname{Var}(\log X_{\mathrm{pf}})=\Phi+2\sqrt{v_rv_p}\,\kappa$ 给出，$\kappa=1-\lvert\operatorname{corr}\rvert$（六点残差 $\le1.4\times10^{-16}$）。引理 B（初等，两行证明）：若（a）$\mathbb E\log X_{\mathrm{pf}}\ge cn-O(1)$ 且（b）$\operatorname{Var}(\log X_{\mathrm{pf}})\le C$，则切比雪夫给 $\mathbb P[\log X_{\mathrm{pf}}\le cn-t]\le C/t^2$；取 $t=\sqrt{Cn}$ 得 $\mathbb P[X_{\mathrm{pf}}\ge e^{cn-O(1)-\sqrt{Cn}}]\ge1-1/n$，故 $cn\gg\sqrt{Cn}$ 时 $X_{\mathrm{pf}}>0$ whp。引理 C（观测）：比率 $\mathrm{exc}_{\mathrm{pf}}/\operatorname{Var}(\log X_{\mathrm{pf}})$ 在六点上为 $0.748/0.857/0.796/0.866/0.867/0.892$，近似常数 $\approx0.85$（对数--线性修正，未证）。
(ii) 六点测量（同一估计器，每点 $G=400$；$n=15,27,30,33,39,42$）。$v_r=0.0853/0.1276/0.1214/0.1468/0.1328/0.1307$；$v_p=0.0337/0.0521/0.0511/0.0635/0.0563/0.0564$；$\Phi=0.0118/0.0166/0.0150/0.0172/0.0162/0.0154$；$\operatorname{Var}(\log X_{\mathrm{pf}})=0.0689/0.0441/0.0446/0.0391/0.0392/0.0343$；$\kappa=0.533/0.168/0.188/0.114/0.133/0.111$；$\mathrm{exc}_{\mathrm{pf}}=0.0516/0.0377/0.0355/0.0339/0.0340/0.0306$；$\mathbb E X_{\mathrm{raw}}=27.2/658.9/1405.1/3384.4/16781.0/39889.1$；$\mathbb E X_{\mathrm{pf}}=17.0/129.9/213.1/365.6/990.9/1685.3$；$\log\mathbb E[X_{\mathrm{pf}}]/n=0.189/0.180/0.179/0.179/0.177/0.176$。$\Phi$ 在 $n\ge27$ 上**是常数**：加权均值 $0.0160\pm0.0023$、$\chi^2=0.57/4$（五点散布 sd 只 $0.0008$，小于 $\Phi$ 的 bootstrap 均值 SE），而 $v_r$、$v_p$ 各自近常数（$0.13$ 与 $0.056$）。
(iii) 地板与二阶矩的饱和。由引理 A 与引理 C，$\mathrm{exc}_{\mathrm{pf}}\ge0.748\,\Phi$；取 $n\ge27$ 的 $\Phi=0.0160$ 得 $\mathrm{exc}_{\mathrm{pf}}\ge0.0120$（典型 $0.85\,\Phi=0.0136$）。实测 $\mathrm{exc}_{\mathrm{pf}}$ 只从 $0.0377$（$n=27$）降到 $0.0306$（$n=42$），其中地板项固定贡献 $\approx0.0136$，相干项 $0.85\cdot2\sqrt{v_rv_p}\kappa$ 由 $0.0215$ 降到 $0.0169$。故二阶矩界 $\mathbb P[X_{\mathrm{pf}}>0]\ge1/(1+\mathrm{exc})$ 在 $\kappa\to0$ 的极限也只能到 $1/(1+0.012)=0.988$（典型 $0.9866$）——**二阶矩路线在数值上已被榨干**。但这**不是**因为事件稀有：$\mathbb E X_{\mathrm{pf}}=e^{0.176n}$，对数涨落只有 $\sqrt{0.0343}=0.185$，$12\%$ 的乘性涨落与「是否存在」无关；二阶矩法的饱和只是它无法区分「乘性涨落」与「零质量」。
(iv) 相干基的窗口漂移（R1644 的延续，六点同估计器、同坐标库）。$\mathrm{alg3}=\{T_3,C_4,\lambda_n\}$ 的 $\rho_\varepsilon$：$+0.373(15)$、$-0.044(27)$、$-0.080(30)$、$-0.202(33)$、$-0.331(39)$、$-0.411(42)$ —— 只在 $n=27$--$30$ 与零相容（$0.9\sigma$、$1.2\sigma$），$n\ge33$ 起稳定偏离（$3.7\sigma$、$6.8\sigma$、$8.2\sigma$）；$T_3$ 单列从 $-0.353$ 单调深到 $-0.904$；最宽的十列集（九坐标$+\lambda_n$）在 $n=39/42$ 为 $-0.488\pm0.046/-0.494\pm0.048$，五列 $\mathrm{EMP}_5$ 为 $-0.243\pm0.053/-0.355\pm0.056$ —— 即**在 $15$ 列可观测坐标库内，$n\ge33$ 的残余相干不可闭合**。闭合窗口由 R1631/R1632 的 $27$--$36$ 收窄为 $n\approx27$--$30$：$(A4)$ 的相干在窗口外变成真正的隐藏变量。
(v) 对 (A4) 的改写：把 §8.5 的「(A4) 完整二阶矩不等式（重叠类 Laplace $+$ Hessian，矩阵行列式引理）」改写为 **(A4')**：证（a）$\mathbb E\log X_{\mathrm{pf}}\ge cn$（任一 $c>0$）与（b）$\operatorname{Var}(\log X_{\mathrm{pf}})\le C$（$C$ 与 $n$ 无关）。引理 B 说明这两条**足够**给出 whp 存在性；数据对它们是**支持**的（$c=0.176$、$C\le0.045$，$n\le42$）；而二阶矩路线要求的 $\mathrm{exc}\to0$ 与数据**矛盾**（地板 $\ge0.012$）。(A4') 的 (a) 的解析候选即 R1638 的一阶矩对数速率（$r_\infty=0.3482$ 对 CLT 体部 $0.25$，比值 $1.39$），(b) 是一个**自平均/聚类**估计：$\log X_{\mathrm{pf}}$ 是「许多贡献之和的对数」，只需证其贡献谱没有 $e^{\Theta(n)}$ 量级的单点主导（等价于「无单个构型贡献超过总数的 $e^{-\Omega(n)}$ 份额」）。与既有链的接口：R1637 给体部精确矩（$\mathrm{sd}=\sqrt{d/2}\,\alpha(1-\alpha)\sqrt n$）、R1638 给对数速率、R1641--R1644 给出可解释度 $R^2_r\approx0.98$ 但指出相干在 $n\ge33$ 隐藏 —— 故 (b) 不能靠「可观测坐标条件化」证，必须是内在估计。
(vi) 边界六条。其一，每点 $G=400$，$\Phi$ 的 bootstrap SE 已计入（加权 $\chi^2$ 只有 $0.57/4$，故「常数」是数据事实而非拟合）；其二，$n\le42$，$n=15$ 偏离（$\Phi=0.0118$，因 $\kappa$ 大、$v_r$ 小）不入常数检验；其三，引理 C 的 $0.85$ 是经验比率（对数--线性二次修正未证），故 (iii) 的地板数值是量级陈述，(i) 的引理 A 才是严格部分；其四，(A4') 的 (a)(b) 是**目标**而不是结果，$c$、$C$ 的数值只作标定；其五，「窗口 $n\approx27$--$30$」是就 $15$ 列可观测库而言，不排除更大库；其六，$\Phi$ 的下界是逐图的，但 $\Phi$ 依赖图的 $v_r,v_p$，故「全图族一致有 $\Phi\ge\Phi_0$」需要额外的一致估计（本轮只给典型图的观测值）。'''

LEDGER = r'''| R1645 | (A4) 改写：两通道地板 $\Phi=(\sqrt{v_r}-\sqrt{v_p})^2$ 是逐图下界且在 $n=27$--$42$ 恒为 $0.0160\pm0.0023$（$\chi^2=0.57/4$）⟹ $\mathrm{exc}_{\mathrm{pf}}\ge0.012$、二阶矩界饱和于 $0.9866$；初等归约：(A4') $=\{$证 $\mathbb E\log X_{\mathrm{pf}}\ge cn$ 与 $\operatorname{Var}(\log X_{\mathrm{pf}})\le C\}$（数值 $c=0.176$、$C\le0.045$）；相干基闭合窗口收窄为 $n\approx27$--$30$ | @@BT@@COMPUTATIONALLY_VERIFIED@@BT@@｜research/r1703_drift.py, research/r1704_floor.py |'''

APPN = r'''| R1645 | 见正文（两通道地板 $\Phi$、二阶矩饱和、$X_{\mathrm{pf}}$ 的对数切比雪夫归约、相干基窗口收窄） | @@BT@@COMPUTATIONALLY_VERIFIED@@BT@@｜research/r1703_drift.py, research/r1704_floor.py |'''

APPEND = r'''（R1645 改写：(A4) 应从「二阶矩不等式」改为「对数方差有界 $+$ 对数切比雪夫」——两通道地板 $\Phi=(\sqrt{v_r}-\sqrt{v_p})^2$ 是逐图下界、在 $n=27$--$42$ 恒为 $0.0160\pm0.0023$，故 $\mathrm{exc}_{\mathrm{pf}}\ge0.012$、二阶矩界饱和于 $0.9866$ 不可能趋于 $1$（事件并不稀有：$\mathbb E X_{\mathrm{pf}}=e^{0.176n}$、对数涨落 $0.185$）；(A4') 只需证 $\mathbb E\log X_{\mathrm{pf}}\ge cn$ 与 $\operatorname{Var}(\log X_{\mathrm{pf}})\le C$；相干基的闭合窗口收窄为 $n\approx27$--$30$）'''

blocks = [BODY, LEDGER, APPN, APPEND]
out = []
for k, b in enumerate(blocks):
    b = b.replace('@@BT@@', BT)
    b = re.sub(r'\s*\n\s*', ' ', b).strip()
    assert '\n' not in b and '\r' not in b, 'LF/CR in block %d' % k
    assert '@' not in b, 'residual @ in block %d' % k
    assert b.count('$') % 2 == 0, 'odd $ in block %d: %d' % (k, b.count('$'))
    if k in (1, 2):
        assert b.count('|') == 4, 'pipes=%d in block %d' % (b.count('|'), k)
    out.append(b)
assert out[0].startswith('**R1645（')
open('research/r1645_text.txt', 'w', encoding='utf-8', newline='').write('\n@@@\n'.join(out))
print('blocks', [len(b) for b in out], 'total', sum(len(b) for b in out))
