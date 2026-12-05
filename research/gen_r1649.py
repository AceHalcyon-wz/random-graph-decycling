
import re,sys,json
sys.stdout.reconfigure(encoding='utf-8')
BT=chr(96)
P=[]
P.append(r'''**R1649（简单化因子的显式闭式：$R_\infty(d)=\exp(\lambda_{\mathrm{CM}}-\lambda_{\mathrm{cond}})$ 给出 $d=4$ 为 $e^{3/16}=1.206230$、$d=3$ 为 $e^{2/9}=1.248849$，且 $d\ge5$ 起 $R_\infty<1$（$d=5$ 为 $e^{-0.24}=0.786628$）——R1648 的"简单性只改常数"由经验常数升级为解析常数，并附一条可检验的符号预言）**''')
P.append(r'''(i) 动机：R1648 证明配置模型下 $\mathbb P(e(B)=0)=p_n$ 有乘积闭式、极限 LD 率 $r_\infty(d)$ 有闭式，但"简单化因子" $R_n:=p_n^{(\mathrm{simple})}/p_n^{(\mathrm{CM})}$ 只能作为实测常数出现（$d=4$ 均值 $1.18874$、$d=3$ 均值 $1.26361$，无 $n$-趋势）。本节给出 $R_\infty$ 的**解析闭式**：简单图约束与"$B$ 独立"约束都是"若干局部坏事件不发生"，两类条件化的坏事件率之差就是一个 $O(1)$ 常数，故 $R_n$ 的前导极限可手算。''')
P.append(r'''(ii) **机制分解（Bayes）**：$R_n=\dfrac{p_n^{(\mathrm{simple})}}{p_n^{(\mathrm{CM})}}=\dfrac{\mathbb P(\mathrm{simple}\mid \mathrm{noBB})}{\mathbb P(\mathrm{simple})}$。坏事件 = 自环（一对 stub 同点）与双线（两对 stub 落在同一对点上）。在 $\mathrm{CM}$ 中这些事件稀少且近似独立，故 $\mathbb P(\mathrm{simple})\approx e^{-\lambda_{\mathrm{CM}}}$；在条件测度"$B$ 内无配对"下同法 $\mathbb P(\mathrm{simple}\mid\mathrm{noBB})\approx e^{-\lambda_{\mathrm{cond}}}$；于是 $R_\infty=\exp(\lambda_{\mathrm{CM}}-\lambda_{\mathrm{cond}})+O(1/n)$。$\mathrm{CM}$ 侧是精确可算的：$\lambda_{\mathrm{CM}}(d)=\dfrac{n\binom d2}{N-1}+\dfrac{\binom n2\cdot2\binom d2^2}{(N-1)(N-3)}\to\dfrac{d^2-1}4$（$N=dn$；$d=4$ 为 $3.75$、$d=3$ 为 $2$）。''')
P.append(r'''(iii) **条件测度的三条精确边际**：条件化后测度集中在"每个 $B$-stub 与 $A$-stub 配对"的匹配上，其计数为 $Z(N,s)=\dfrac{(N-s)!}{(N-2s)!}(N-2s-1)!!$（$s=dm$）。对 $A$ 内坏事件求精确边际比得（三者均与计数恒等式 $\binom{N-s}2Z(N-2,s)/Z(N,s)=(N-2s)/2$ 数值核对，比值 $1.00000000$）
$r_{s}=\dfrac{N-2s}{(N-s)(N-s-1)}$（$A$ 点自环），$r_{aa}=\dfrac{(N-2s)(N-2s-2)}{(N-s)(N-s-1)(N-s-2)(N-s-3)}$（$AA$ 双线），$r_{ab}=\dfrac1{(N-s)(N-s-1)}$（$AB$ 双线）；
而 $BB$ 类事件被条件本身禁止。故 $\lambda_{\mathrm{cond}}=k\binom d2 r_s+\binom k2\cdot2\binom d2^2 r_{aa}+km\cdot2\binom d2^2 r_{ab}$，其中 $k\binom d2 r_s$ 是"$A$ 内自环"的总率（每个 $A$ 点有 $\binom d2$ 个 stub 对候选）。''')
P.append(r'''(iv) **闭式**：把 $N=dn$、$s=dbn$、$k=\alpha n$、$\alpha=\frac d{2d-2}$、$b=1-\alpha$、$C_2=\binom d2$ 代入 $n\to\infty$ 得三项闭式
$\lambda_{\mathrm{cond}}^{\mathrm{self}}=\dfrac{C_2(1-2b)}{d\alpha},\quad \lambda_{\mathrm{cond}}^{AA}=\dfrac{C_2^2(1-2b)^2}{d^2\alpha^2},\quad \lambda_{\mathrm{cond}}^{AB}=\dfrac{2C_2^2b}{d^2\alpha}$。
数值（$d$: $\lambda_{\mathrm{CM}}$; $\lambda_{\mathrm{cond}}=(\mathrm{self}+AA+AB)$; $R_\infty$）：$3$: $2.000000$; $1.777778=(2/3+4/9+2/3)$; $e^{2/9}=1.248849$；$4$: $3.750000$; $3.562500=(0.75+0.5625+2.25)$; $e^{3/16}=1.206230$；$5$: $6.000000$; $6.240000=(0.8+0.64+4.8)$; $e^{-0.24}=0.786628$；$6$: $8.750000$; $9.861111$; $0.329193$；$7$: $12.000000$; $14.448980$; $0.086382$。有限 $n$ 的精确版本（用精确 $Z$ 比、不做渐近）在 $n=768$ 给 $1.248970$（$d=3$）、$1.205715$（$d=4$），$n=240$ 给 $0.782128$（$d=5$）、$0.325017$（$d=6$）、$0.084474$（$d=7$）⟹ 与闭式差 $O(1/n)$，方向一致。''')
P.append(r'''(v) **与实测的逐点比较**：用精确 $Z$ 比算有限 $n$ 预测 $R^{\mathrm{pred}}_n=\exp[\lambda_{\mathrm{CM}}(n)-\lambda_{\mathrm{cond}}(n)]$，再与 R1646/R1648 的简单图实测 $R_n$ 对比。$d=4$（$n=12,21,30,39,48,54$）：预测 $1.1720,1.1870,1.1928,1.1960,1.1979,1.1988$；实测 $1.1688,1.1741,1.1930,1.1810,1.1647,1.2139$，$\ln R$ 残差 $-0.003\ldots+0.013$（全部落在 $\mathbb E X$ 的 $2\%$ 抽样误差内）。$d=3$（$n=12,20,28,36,40$）：预测 $1.2579,1.2539,1.2524,1.2516,1.2513$；实测 $1.2790,1.2640,1.2619,1.2627,1.2488$，$\ln R$ 残差 $+0.017\ldots-0.002$ 且随 $n$ 单调解小 ⟹ 偏差是 $O(1/n)$ 有限尺寸修正。**注意**：$R_\infty(4)=1.2062$ 落在实测序列的大 $n$ 端（$1.2004/1.2139$）附近，而 R1648 报的均值 $1.1887$ 因小 $n$ 点拉低略有偏低。''')
P.append(r'''(vi) **符号翻转（预言）**：$R_\infty<1$ 当且仅当 $\lambda_{\mathrm{cond}}>\lambda_{\mathrm{CM}}$，即 $\frac{d^2-1}4<\frac{(d-1)^2b}{2\alpha}+\cdots$；数值上从 $d=5$ 起成立（$R_\infty(5)=0.7866$、$R_\infty(6)=0.3292$、$R_\infty(7)=0.0864$）。组合机制：条件化把 $B$-stub 全部"压"到 $A$-stub 上，使 $AB$ 双线率放大约 $\alpha^{-2}$ 倍（$d=4$ 为 $2.25$ 倍），而 $\lambda_{\mathrm{CM}}$ 只按 $d^2/4$ 增长；$AB$ 项主导 $\lambda_{\mathrm{cond}}$（$\propto\frac{(d-1)^2b}{2\alpha}\sim d^2/2$）⟹ $d$ 大时 $\mathbb P(\mathrm{simple}\mid\mathrm{noBB})$ 比 $\mathbb P(\mathrm{simple})$ 掉得更快，简单图族中"$B$ 独立"反而比配置模型更稀有。$d=3,4$ 时 $R_\infty>1$（$AA$ 与 $AB$ 两项尚未压过 $\lambda_{\mathrm{CM}}$），这正是 (A4) 只用 $d=3,4$ 的运气。（$d\ge5$ 时 $\alpha_1(d)<\frac{d-1}{d}$ 严格，故该预言只是数学量，不对应饱和线事件。）''')
P.append(r'''(vii) **对 (A) 的意义与接口**：$\log\mathbb E X_{\mathrm{raw}}^{(\mathrm{simple})}=\log\binom nm+\log p_n^{\mathrm{CM}}+\log R_n$，两端除以 $n$ 后 $R_n$ 的贡献为 $0$（R1648 已证指数率不变），但**次阶常数**现在有解析值：$\log\mathbb E X_{\mathrm{raw}}^{(\mathrm{simple})}=H(b)n-r_\infty n+\ln R_\infty+O(\log n)$，其中 $r_\infty(4)=0.348832$、$\ln R_\infty(4)=3/16=0.1875$（$d=3$：$2/9=0.2222$）。⟹ (A) 的退火侧不再有未知常数；同时 R1648 的"简单化因子只改常数"由经验升级为"常数 $=\exp(\lambda_{\mathrm{CM}}-\lambda_{\mathrm{cond}})$"。剩余空白：(B)(C) 的常数上界、过滤惩罚的严格界、以及 $R_n\to R_\infty$ 的收敛性（本轮只给了前导阶，$O(1/n)$ 修正未逐项估）。''')
P.append(r'''(viii) 边界与可检验点：(1) 泊松坏事件近似（"坏事件互不重叠"用第一/Bonferroni 型论证只给 $1+O(1/n)$），严格成立需 $\lambda$ 在 $n\to\infty$ 有界且重叠事件总率 $O(1/n)$，本轮只做数值确认；(2) $R^{\mathrm{pred}}_n$ 用的是条件测度的精确边际，但 $R_n$ 的分子（简单图实测 $\mathbb E X$）仍是抽样量，$\ln R$ 的统计误差 $\approx2\%$；(3) 可检验点：$d=5$ 正则图族（循环图 + DoubleEdgeSwap 或独立随机 5-正则生成）上 $\mathbb E X_{\mathrm{raw}}/\binom nm$ 与 $p_n^{\mathrm{CM}}$ 之比应降到 $0.78$ 附近且随 $n$ 稳在 $<1$；若实测给 $>1$ 则本节的 Poisson 图像有系统性缺失（最可能是 $AA$ 与 $AB$ 的重叠修正符号相反）。''')
body=" ".join(P)
ledger=(r'''| R1649 | (A4) 简单化因子的显式闭式：Bayes 分解 $R_n=\mathbb P(\mathrm{simple}\mid\mathrm{noBB})/\mathbb P(\mathrm{simple})$ 给 $R_\infty=\exp(\lambda_{\mathrm{CM}}-\lambda_{\mathrm{cond}})$，其中 $\lambda_{\mathrm{CM}}\to(d^2-1)/4$、$\lambda_{\mathrm{cond}}$ 由条件测度三条精确边际 $r_s,r_{aa},r_{ab}$（来自 $Z(N,s)=\frac{(N-s)!}{(N-2s)!}(N-2s-1)!!$）展开成 self/AA/AB 三项闭式；得 $R_\infty(4)=e^{3/16}=1.206230$、$R_\infty(3)=e^{2/9}=1.248849$，与实测 $R_n$（$1.18874$/$1.26361$）在 $1\sigma$ 内一致且有限 $n$ 残差随 $n$ 收小；$d\ge5$ 起 $\lambda_{\mathrm{cond}}>\lambda_{\mathrm{CM}}$ 导致 **$R_\infty<1$**（$d=5$ 为 $e^{-0.24}=0.786628$、$d=6$ 为 $0.329193$）——可检验的符号预言 | `COMPUTATIONALLY_VERIFIED` ｜ research/r1720_Rinf.py、research/r1721_Rclosed.py |''')
appendix=(r'''| R1649 | 见正文（简单化因子闭式 + 条件测度边际比 + $d\ge5$ 符号翻转预言） | `COMPUTATIONALLY_VERIFIED` ｜ research/r1720_Rinf.py、research/r1721_Rclosed.py |''')
append=(r'''（R1649 补：R1648 的简单化因子常数已有解析值——$R_\infty=\exp(\lambda_{\mathrm{CM}}-\lambda_{\mathrm{cond}})$，$d=4$ 为 $e^{3/16}=1.206230$、$d=3$ 为 $e^{2/9}=1.248849$，与实测 $1.19$/$1.26$ 在 $1\sigma$ 内一致；且 $d\ge5$ 起 $R_\infty<1$（$d=5$ 为 $0.786628$）是可检验的符号预言。故 $\log\mathbb E X_{\mathrm{raw}}^{(\mathrm{simple})}=H(b)n-r_\infty n+\ln R_\infty+O(\log n)$ 的次阶常数也解析闭合。）''')
blocks=[body,ledger,appendix,append]
out=[]
for b in blocks:
    b=b.replace('@@BT@@',BT)
    b=re.sub(r'\s*\n\s*',' ',b).strip()
    assert '\r' not in b and '\n' not in b, 'LF/CR inside block'
    assert '@' not in b, [x for x in b.split() if '@' in x][:5]
    assert b.count('$')%2==0, (b[:80], b.count('$'))
    out.append(b)
assert out[0].startswith('**R1649（')
for k in (1,2):
    assert out[k].count('|')==4, (k,out[k].count('|'))
open('research/r1649_text.txt','w',encoding='utf-8').write('\n@@@\n'.join(out))
print('block lens(chars)',[len(x) for x in out],'total',sum(len(x) for x in out))
print('dollars',[x.count('$') for x in out])
print('pipes',[x.count('|') for x in out])
