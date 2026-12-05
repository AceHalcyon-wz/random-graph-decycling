
import re,sys,json
sys.stdout.reconfigure(encoding='utf-8')
BT=chr(96)
P=[]
P.append(r'''**R1648（(A4) 一阶矩目标的退火部分被精确解决：配置模型下"$B$ 内无配对"概率的乘积闭式 $p_n=2^{dm}(dk)!\,(dn/2)!/(k!\,(dn)!)$、极限 LD 率的完全解析式（$d=4$ 为 $0.348832$、$d=3$ 为 $0.127424$，对 CLT 体部率之比渐近 $1.2765$）、简单化条件化只是常数因子 $R_\infty\approx1.19$（$d=4$）与 $1.26$（$d=3$）——并据此更正 R1638 的 $\log\mathbb EX_{\mathrm{raw}}/n\to0.2676$ 为精确 $0.287679$）**''')
P.append(r'''(i) 动机：R1647 已把 (A4) 收紧为三条弱目标，其中 (A) 为一阶矩下界 $\log\mathbb E X_{\mathrm{pf}}\ge cn$。其指数率的**退火部分**可以完全解析化：把宿主图换成配置模型 $\mathrm{CM}(n,d)$（$d$ 个 stub 每点、均匀随机完美配对），则 $\mathbb E X_{\mathrm{raw}}$ 恰等于 $\binom nm$ 乘一个显式概率。本节给出该概率的乘积闭式、其极限率的闭式，以及"简单性条件化"到底改多少；结论是 (A) 的指数侧不再需要任何大偏差估计。''')
P.append(r'''(ii) **精确配分（定理）**：设 $N=dn$ 个 stub、$B$ 为固定的 $m$-集、$s=dm$ 为 $B$ 的 stub 数，并按饱和线取 $k=\frac{dn}{2d-2}$、$m=n-k$（故 $N-s=dk$、$N-2s=dk$）。在 $\mathrm{CM}(n,d)$ 中 $e(B)=0$ 当且仅当每个 $B$-stub 都与 $A$-stub 配对，故配对总数 $F=(\text{单射 }B\to A)\times(\text{剩余 }A\text{-stub 的自配对})=(N-s)_s\,(N-2s-1)!!=(dk)!(dk-1)!!$，于是
$p_n:=\mathbb P(e(B)=0)=\frac{2^{dm}(dk)!\,(dn/2)!}{k!\,(dn)!},\qquad \mathbb E X_{\mathrm{raw}}^{\mathrm{CM}}=\binom nm p_n$。
等价写法是 inclusion–exclusion $F=\sum_{j=0}^{\lfloor s/2\rfloor}(-1)^j\frac{s!}{2^j j!\,(s-2j)!}(N-2j-1)!!$。两条路线的大整数实现在 $(d,n)\in\{(4,12),(4,15),(3,12),(3,16)\}$ 四点逐位相同（比值 $1.000000$），且与 R1619e 用四块匹配精确式算出的配对模型 $p_{e0}$ 六点吻合到 $4\times10^{-6}$（$d=4$、$n=12$ 两边均为 $2.1376\times10^{-2}$）⟹ 本节是 R1619e 数值结果的解析化。''')
P.append(r'''(iii) **极限率（定理）**：对 $p_n$ 作 Stirling 展开，$\ln n$ 的系数为 $d\alpha+\frac d2-\alpha-d$，因 $\alpha=\frac{d}{2d-2}$ 有 $d\alpha=\frac d2$，故该系数精确为 $0$，极限率存在且
$r_\infty(d)=-\left[d\beta\ln2+d\alpha\ln(d\alpha)-d\alpha+\frac d2\ln\frac d2-\frac d2-\alpha\ln\alpha+\alpha-d\ln d+d\right],\quad \alpha=\frac{d}{2d-2},\ \beta=1-\alpha$。
数值：$d=3$ 0.127424；4 **0.348832**；5 0.602327；6 0.873309；7 1.155709；8 1.446295；9 1.743095；10 2.044801；11 2.350492；12 2.659491。与 R1637 的 CLT 体部率 $c_d^2/2$ 之比为 1.52909/1.39533/1.33851/1.30996/1.29439/1.28560/1.28064/1.27800/1.27681/1.27656，**渐近于 $1.2765$**；有效深度 $\sqrt{2r_\infty}=0.505/0.835/1.098/1.322/1.520/1.701/1.867/2.022/2.168/2.306$ 相对 $c_d$ 膨胀 24%/18%/16%/14%/14%/13%/13%/13%/13%/13%（渐近 $1.13$ 倍）。**更正 R1638(vii)**：其对 $d=5$ 比值的推测 $1.25$ 应为精确 $1.33851$。''')
P.append(r'''(iv) **有限 $n$ 与简单图族的对照**：$d=4$ 的精确 $\mathrm{rate}_n=-\frac1n\ln p_n$ 从 $0.320457$（$n=12$）单调升到 $0.346525$（$n=150$），极限 $0.348832$；由 R1646 的 far 表 $\mathbb E X_{\mathrm{raw}}$ 反算的**简单图**实测 rate 从 $0.307455$ 升到 $0.338483$（$n=51$，$n=54$ 为 $0.338850$）。二者之比定义**简单化因子** $R_n:=p_n^{(\mathrm{simple})}/p_n^{(\mathrm{CM})}=\exp[(\mathrm{rate}_n^{\mathrm{CM}}-\mathrm{rate}_n^{\mathrm{simple}})n]$：$d=4$ 的 $n=12$–$54$ 十五点为 1.169/1.186/1.195/1.174/1.177/1.187/1.193/1.197/1.205/1.181/1.188/1.200/1.165/1.200/1.214，**无 $n$-趋势、均值 $1.1875\pm0.0136$**；$d=3$ 八点为 1.279/1.268/1.264/1.261/1.262/1.263/1.263/1.249，均值 $1.2630\pm0.0092$。⟹ 简单性只改**常数**、不改任何指数率（新经验常量与猜想 $R_\infty(4)\approx1.19$、$R_\infty(3)\approx1.26$）。同法给出 $d=3$ 精确 rate 序列 $0.110851(12)/0.114934(16)/0.117403(20)/0.119057(24)/0.120243(28)/0.121134(32)/0.121829(36)/0.122385(40)$ 对简单图实测 $0.090348/0.100094/0.105691/0.109390/0.111936/0.113830/0.115348/0.116831$。''')
P.append(r'''(v) **熵恒等式与对 R1638 的更正**：按定义 $\ln\binom nm=\ln\mathbb E X_{\mathrm{raw}}+n\cdot\mathrm{rate}_n$，且 $\frac1n\ln\binom nm\to H(m/n)=H(b(d))$（$H(1/3)=0.6365142$、$H(1/4)=0.5623352$；实测 $\frac1n\ln\binom nm$ 从 $0.517046(12)$ 升到 $0.596388(54)$，与 $H(1/3)$ 相容）。因简单化因子只贡献 $(\ln R_n)/n\to0$，精确极限为
$\frac1n\log\mathbb E X_{\mathrm{raw}}^{(\mathrm{simple})}\to H(b(d))-r_\infty(d)=0.287679\ (d=4),\qquad 0.434911\ (d=3)$。
**R1638 记录的两个值 $0.2676$（$d=4$）与 $0.4117$（$d=3$）违反该恒等式（分别偏 $0.020$ 与 $0.023$），本轮正式更正为 $0.287679$ 与 $0.434911$**；R1638 的外推率 $r_\infty=0.3482$/$0.1280$ 相应改为精确 $0.348832$/$0.127424$（原外推各差 $0.2\%$/$0.5\%$，方向正确）。涉及行 1135（正文 (i) 段）、行 1063（§8.5）、行 1533（§9.5 台账）、行 1142（R1645 引用）的同一批数字随之更新。''')
P.append(r'''(vi) **对 (A) 的分解**：对简单图族 $\frac1n\log\mathbb E X_{\mathrm{pf}}=\frac1n\log\mathbb E X_{\mathrm{raw}}+\frac1n\log(\mathbb E X_{\mathrm{pf}}/\mathbb E X_{\mathrm{raw}})$，第二项（单圈过滤惩罚）实测为 $-0.0186(12)\to-0.0803(51)$，按 $n\to\infty$ 外推约 $-0.09$（与 R1622 的拟合斜率 $-0.0923$ 一致）。于是
$\frac1n\log\mathbb E X_{\mathrm{pf}}\to H(b(d))-r_\infty(d)-0.09\approx0.198\ (d=4)$，远大于 $0$。⟹ (A) 所需的正速率已由解析项承担，(A) 的剩余空白只有三处：(a) $R_n\to R_\infty$ 有界（数值 1.19 与 1.26、无趋势）；(b) 过滤惩罚率的上下界（目前只是实测与外推）；(c) 淬火-退火差（即 (C) 的内容）。''')
P.append(r'''(vii) **与 R1646/R1647 的接口与 §8.5 更新**：R1646 的 $\mathbb P[X_{\mathrm{pf}}=0]\le4v_{\log}/(cn)^2$ 与 R1647 的 $64CK^2/\log^2(\mu/2)$ 都只需"$c>0$ 加常数"，而 $c>0$ 现在是解析事实（$H(b(d))-r_\infty(d)>0.28$，扣掉 $\approx0.09$ 的过滤惩罚仍有 $0.19$ 余量）⟹ 三条弱目标中 (A) 的**指数侧已闭合**，仅剩常数侧；(A4) 剩余硬步因此可删去"一阶矩 LD 率估计"一项，只保留 (B)(C) 的常数上界与淬火-退火差。''')
P.append(r'''(viii) 边界：(1) $r_\infty(d)$ 是配置模型的解析真值，简单图族只在"简单性 $=$ 常数因子"（数值支持、未证）成立时共享之；(2) $d\ge5$ 时一阶矩阈值 $\alpha_1(5)=0.62156$ 严格低于饱和线 $5/8$，故 $r_\infty(d\ge5)$ 只是数学量、不对应 (A4) 的饱和线事件（与 §8.2 的 $b(5)=0.37844>3/8$ 一致）；(3) 过滤惩罚 $-0.09$ 来自 $n\le51$ 的外推；(4) $R_\infty$ 的存在性未证，只证了 $n\le54$ 无趋势；(5) $H(b(d))$ 在 $d=3,4$ 处为有理数 $1/4$、$1/3$（文档行 99 的 $\alpha_1$ 定义）。''')
body=" ".join(P)
ledger=(r'''| R1648 | (A4) 配置模型"$B$ 内无配对"概率的乘积闭式 $p_n=2^{dm}(dk)!(dn/2)!/(k!(dn)!)$（与 inclusion–exclusion 逐位相同、与 R1619e 四块匹配式吻合到 $4\times10^{-6}$）；极限 LD 率闭式给出 $d=4$ 为 $0.348832$、$d=3$ 为 $0.127424$（对 CLT 体部率之比渐近 $1.2765$），故 $\log\mathbb EX_{\mathrm{raw}}/n\to H(b(d))-r_\infty(d)$ 即 $0.287679$/$0.434911$（**更正 R1638 的 $0.2676$/$0.4117$**）；简单化因子 $R_n=1.1875\pm0.0136$（$d=4$）与 $1.2630\pm0.0092$（$d=3$）无 $n$-趋势 ⟹ 简单性只改常数；于是 (A) 的指数侧解析闭合（$\log\mathbb EX_{\mathrm{pf}}/n\to0.198$），仅剩常数侧 | @@BT@@COMPUTATIONALLY_VERIFIED@@BT@@ ｜ research/r1715_rinf.py、research/r1710_exact_p.py、research/r1711_prod_check.py |''')
appendix=(r'''| R1648 | 见正文（退火精确闭式 + 极限 LD 率闭式 + 简单化因子） | @@BT@@COMPUTATIONALLY_VERIFIED@@BT@@ ｜ research/r1715_rinf.py |''')
append=(r'''（R1648 收窄：(A) 的指数侧已解析闭合——配置模型下 $\log\mathbb E X_{\mathrm{raw}}/n\to H(b(d))-r_\infty(d)$ 精确成立（$d=4$: $0.348832\to0.287679$；$d=3$: $0.127424\to0.434911$，更正 R1638 的 $0.2676$/$0.4117$），简单性条件化经实测只是常数因子 $1.19$/$1.26$（$n\le54$ 无趋势），过滤惩罚 $\approx0.09$，故 $\log\mathbb E X_{\mathrm{pf}}/n\to0.198>0$；剩余仅常数侧与淬火-退火差。）''')
blocks=[body,ledger,appendix,append]
out=[]
for b in blocks:
    b=b.replace('@@BT@@',BT)
    b=re.sub(r'\s*\n\s*',' ',b).strip()
    assert '\r' not in b and '\n' not in b, 'LF/CR inside block'
    assert '@' not in b, [x for x in b.split() if '@' in x][:5]
    assert b.count('$')%2==0, (b[:80], b.count('$'))
    out.append(b)
assert out[0].startswith('**R1648（')
for k in (1,2):
    assert out[k].count('|')==4, (k,out[k].count('|'))
open('research/r1648_text.txt','w',encoding='utf-8').write('\n@@@\n'.join(out))
print('block lens(chars)',[len(x) for x in out],'total',sum(len(x) for x in out))
print('dollars',[x.count('$') for x in out])
print('pipes',[x.count('|') for x in out])
