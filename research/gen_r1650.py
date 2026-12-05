
import re,sys
sys.stdout.reconfigure(encoding='utf-8')
BT=chr(96)
P=[]
P.append(r'''**R1650（(A4) 二阶矩的重叠 Laplace 骨架：CM 下双副本计数有精确恒等式 $E[X^2]=\sum_t\binom nm\binom mt\binom{n-m}{m-t}Q(t)$（$Q(t)$ 单和闭式）；其熵速率 $r_{\mathrm{pair}}(u)$ 由四块 Sinkhorn 极小给出，且在超几何中心 $u=b^2=1/9$ 处**恰取最大值 $2r_\infty=0.697664192$**（与 R1648 的 $0.348832096$ 逐位一致）$\Longrightarrow$ 重叠积分的指数精确消失、比率 $\Theta(1)$（CM 侧 (B) 成立））**''')
P.append(r'''(i) 背景与落差：R1620 在简单 $d$-正则图上测得边数通道 $\mathrm{ratio}_e=1.07$–$1.13$ 平稳（无 $\sqrt n$ 衰减），R806-A 要求该族的二阶矩**有界**。本轮把"重叠类 Laplace"的骨架算清：在配置模型里二阶矩有一个**精确**（非渐近、非近似）的类和表示，且每一类的概率有单和闭式；在此基础上局部化主导类并给出比率的量级。顺带定位一个此前被混淆的模型分野：**简单化对二阶矩比率是强修正（约 $\times0.63$），不是"只改常数"**。''')
P.append(r'''(ii) **用到的双射**：$d$-正则简单图上，$B$ 独立 $\iff$ $e(V\setminus B)=k$。证明：$B$ 独立 $\Rightarrow$ 全部边至少一端在 $A=V\setminus B$，而 $e(A,B)=dk-2e(A)$，故 $e(A)=dk-\frac{dn}2=d(k-\frac n2)=k$（$k=\frac{dn}{2d-2}$）；反向由 $e(B)=\frac{dn}2-k(d-1)=0$ 立得。故**边数通道 $X_e=\#\{A:e(A)=k\}$ 与独立集计数 $X_{\mathrm{raw}}=\#\{B:\lvert B\rvert=m,e(B)=0\}$ 是同一随机变量**（$m=n-k=bn$）。''')
P.append(r'''(iii) **精确恒等式**：在 $\mathrm{CM}(n,d)$（多重图）中 $E[X^2]=\sum_{B,B'}\mathbb P(B,B'\ \text{均独立})$，而 $\mathbb P(B,B'\ \text{均独立})$ 只依赖 $t=\lvert B\cap B'\rvert$。把 $V$ 分成四块：$R=V\setminus(B\cup B')$（$n-2m+t$）、$1=B\setminus B'$（$m-t$）、$2=B\cap B'$（$t$）、$3=B'\setminus B$（$m-t$）；"$B$ 内无配对"$+$"$B'$ 内无配对"等价于四块的 stub 配对中**只允许**类型 $(0,0),(0,1),(0,2),(0,3),(1,3)$。故
$Q(t)=\frac1{(N-1)!!}\sum_{j=0}^{\min(s_1,s_3)}\frac{s_1!\,s_3!}{j!\,(s_1-j)!\,(s_3-j)!}\cdot\frac{s_0!}{(s_0-R_j)!}(s_0-R_j-1)!!,\quad R_j=s_1+s_2+s_3-2j$，
其中 $s_i=d\,\lvert{\rm block}_i\rvert$、$N=dn$（$j$ 是 $1$–$3$ 配对数的选择，其余"坏" stub 必须单射到组 $0$）。$p(m)=\mathbb P(e(B)=0)$ 用 R1648 的闭式；两条独立算法在 $n=12,d=4,m=4$ 给出同一有理数 $p=0.021376078532038514$ ⟹ 恒等式与 R1648 兼容。''')
P.append(r'''(iv) **熵速率**：$\frac1n\ln Q(t)\to-r_{\mathrm{pair}}(u)$，$u=t/n$，$r_{\mathrm{pair}}(u)=\frac d2D_{\min}(u)$，$D_{\min}$ 是块配对的相对熵极小：$q_{ij}=p_{ij}a_ia_j$（Sinkhorn 固定点，$p_{ij}=2f_if_j$ 或 $f_i^2$），约束 $\sum_jq_{ij}+2q_{ii}=2f_i$、$f_i=\lvert{\rm block}_i\rvert/n$，$D=\sum_{i\le j}q_{ij}\ln(q_{ij}/p_{ij})$。框架自检：同一公式对单块情形（$B$ 独立）给 $r_{\mathrm{single}}(\beta)=\frac d2D_{\mathrm{single}}$，在 $\beta=b$ 处数值 $0.348832096$，与 R1648 的解析 $r_\infty(4)=0.348832$ **逐位一致**。''')
P.append(r'''(v) **主导类定理（数值精确）**：$r_{\mathrm{pair}}(u)$ 在 $u=b^2=1/9$ 处取**唯一最大值**，且 $r_{\mathrm{pair}}(b^2)=2r_{\mathrm{single}}(b)=0.697664192$（误差 $<10^{-9}$）；其余：$u=0$ 为 $0.593185$、$0.05$ 为 $0.666692$、$0.2$ 为 $0.636077$、$0.3$ 为 $0.437421$、$u=b$ 为 $0.348832$。又 $\frac1n\ln N_t$ 在 $t=ubn$ 处的超几何熵项恰使 $\ln N_t/n\to H(b)+b\,h(u/b)+(1-b)h(\frac{b-u}{1-b})$，在 $u=b^2$ 处等于 $2H(b)$ ⟹ 比率被积指数的领头部分在 $u=b^2$ 处**精确抵消**，而 $u\ne b^2$ 处为负 ⟹ $E[X^2]/(\mathbb EX)^2=\Theta(1)$，**CM 侧 (A4) 的二阶矩有界**（不发散）。''')
P.append(r'''(vi) **精确数值（CM 多重图，$d=4$、$k=2n/3$）**：$\mathrm{ratio}_e^{\mathrm{CM}}=1.6753/1.7037/1.7269/1.7464/1.7629/1.7771/1.7896$（$n=12/15/18/21/24/27/30$），缓慢上升且增量递减（$0.029,0.023,0.019,0.017,0.014,0.012$）；独立 MC 核验（$n=12/15/18$ 各 $600$ 图）：$1.642/1.682/1.729$，$\mathbb EX=10.84/23.47/47.74$ 对精确 $10.58/22.57/49.03$ ⟹ 恒等式实现无误。''')
P.append(r'''(vii) **模型分野（新，重要）**：同一对象换到**简单** $d$-正则图（配对$+$swap，$400/400/200/120$ 图）：$\mathrm{ratio}_e^{\mathrm{simple}}=1.0747/1.0772/1.1018/1.1051$（$n=12/15/18/21$），与 R1620 的 $1.0722$–$1.1310$ 一致；而 CM 值是 $1.675$–$1.746$ ⟹ **简单化把二阶矩比率乘上约 $0.63$，是强修正**（一阶矩的 $R_n\approx1.19$ 只是单副本事实，不能外推到二阶矩）。故 (A4) 的简单图侧需要**对的简单化因子** $S(u):=\mathbb P(\mathrm{simple}\mid \text{pair 且重叠 }u)/\mathbb P(\mathrm{simple})$：按 R1649 的坏事件率机制（条件测度换成上面的四块允许配对测度），$S(u)=\exp(\lambda_{\mathrm{CM}}-\lambda_{\mathrm{cond}}(u))+O(1/n)$，于是
$\mathrm{ratio}^{\mathrm{simple}}=\sum_tw(t)\,\rho^{\mathrm{CM}}(t)\,S(u_t)/R_n^2$，两边都是有限维凸问题（Sinkhorn）的值。''')
P.append(r'''(viii) 边界与下一步：(1) 恒等式 (iii) 严格只在 $\mathrm{CM}$ 成立；向简单图转移的 $S(u)$ 本轮未算（只给出结构与公式），这是 (B) 简单图侧的**唯一剩余部件**；(2) $r_{\mathrm{pair}}(b^2)=2r_\infty$ 目前是数值事实（$10^{-9}$），解析证明应来自"典型重叠下两约束的对偶线性化"，未做；(3) $D_{\min}$ 用数值 Sinkhorn 求（收敛 $10^{-15}$），未给闭式；(4) $u$ 的定义域是 $[\max(0,2b-1),b]$，$d=4$ 时 $[1/3,1/3]\ldots$ 实为 $[0,b]$（$2b-1<0$），端点 $u=b$ 对应 $B=B'$（对角项）应单独处理，本轮取 $u<b$；(5) 下一步的判据：若算出的 $S(u)$ 使 $\mathrm{ratio}^{\mathrm{simple}}$ 在 $n=12$–$30$ 上落回 $1.07$–$1.11$，则 (B) 的简单图侧归约为两个 Sinkhorn 常数之比，可与 R1649 的 $R_\infty=e^{3/16}$ 并列。''')
body=" ".join(P)
ledger=(r'''| R1650 | (A4) 二阶矩的重叠 Laplace 骨架：CM 下双副本计数**精确恒等式** $E[X^2]=\sum_t\binom nm\binom mt\binom{n-m}{m-t}Q(t)$，$Q(t)$ 有单和闭式（四块允许配对 $(0,*),(1,3)$）；熵速率 $r_{\mathrm{pair}}(u)$ 由四块 Sinkhorn 极小给出，$r_{\mathrm{single}}(b)=0.348832096$ 复现 R1648 的 $r_\infty(4)$，且 $r_{\mathrm{pair}}$ 在 $u=b^2=1/9$ 取唯一最大 $2r_\infty=0.697664192$ ⟹ 重叠积分指数精确抵消、比率 $\Theta(1)$（CM 侧 (B) 成立）；精确 $\mathrm{ratio}^{\mathrm{CM}}=1.675$–$1.790$（$n=12$–$30$）对简单图 MC $1.075$–$1.105$ 的差距 $\approx\times0.63$ 定位为**对的简单化因子** $S(u)$（下一步） | @@BT@@COMPUTATIONALLY_VERIFIED@@BT@@ ｜ research/r1730_edge2mom.py、r1731_edge2mom.py、r1733_sinkhorn.py、r1734_cm_ratio.py、r1732_mc_edge.py、r1735_mc_cm.py |''')
appendix=(r'''| R1650 | 见正文（CM 二阶矩精确恒等式 + 重叠 Laplace/Sinkhorn 速率 + CM vs 简单图分野） | @@BT@@COMPUTATIONALLY_VERIFIED@@BT@@ ｜ research/r1731_edge2mom.py、research/r1733_sinkhorn.py |''')
append=(r'''（R1650 补充：二阶矩在 CM 下有精确类和恒等式（四块配对的单和闭式），其重叠 Laplace 的熵速率 $r_{\mathrm{pair}}(u)$ 在超几何中心 $u=b^2$ 处恰等于 $2r_\infty$（$0.697664192$，与 R1648 逐位一致）⟹ 指数精确抵消、比率 $\Theta(1)$；精确 $1.675$–$1.790$（$n=12$–$30$）与简单图 MC $1.075$–$1.105$ 的 $\times0.63$ 差距定位为对的简单化因子 $S(u)=e^{\lambda_{\mathrm{CM}}-\lambda_{\mathrm{cond}}(u)}$，是 (B) 简单图侧的剩余部件。）''')
blocks=[body,ledger,appendix,append]
out=[]
for b in blocks:
    b=b.replace('@@BT@@',BT)
    b=re.sub(r'\s*\n\s*',' ',b).strip()
    assert '\r' not in b and '\n' not in b,'LF/CR'
    assert '@' not in b,[x for x in b.split() if '@' in x][:5]
    assert b.count('$')%2==0,(b[:60],b.count('$'))
    out.append(b)
assert out[0].startswith('**R1650（')
for k in (1,2): assert out[k].count('|')==4,(k,out[k].count('|'))
assert out[3].count('|')==0
open('research/r1650_text.txt','w',encoding='utf-8').write('\n@@@\n'.join(out))
print('lens',[len(x) for x in out],'dollars',[x.count('$') for x in out],'pipes',[x.count('|') for x in out])
