# -*- coding: utf-8 -*-
import json,re,sys,numpy as np
sys.stdout.reconfigure(encoding='utf-8')
BT=chr(96)
rows=[r for r in json.load(open('logs/r1705_far_floor.json')) if r['n']<=51]
pz=json.load(open('logs/r1707_pz.json'))
Kmax=pz['Kmax']; Cmax=pz['Cmax']
K=[]; C=[]; MU=[]; BG=[]; BP=[]
for r in rows:
    mu=r['EX_pf']; Kk=1+r['exc_pf']; Cc=r['v_log']; lg=np.log(mu/2.0)
    K.append(Kk); C.append(Cc); MU.append(mu)
    BG.append(64*Cmax*Kmax**2/lg**2); BP.append(64*Cc*Kk**2/lg**2)
tabK=' / '.join('%.4f'%x for x in K)
tabC=' / '.join('%.4f'%x for x in C)
tabMU=' / '.join('%.2f'%x for x in MU)
tabBG=' / '.join('%.3f'%x for x in BG)
tabBP='%.3f / %.3f / %.3f / %.3f / %.3f / %.3f / %.3f / %.3f / %.3f / %.3f / %.3f / %.3f'%tuple(BP[2:])
asym=64*Cmax*Kmax**2/0.176**2
tail=sum(64*Cmax*Kmax**2/((0.176*k-0.693)**2) for k in range(18,3000))
tok=dict(KMAX='%.4f'%Kmax,CMAX='%.4f'%Cmax,TABK=tabK,TABC=tabC,TABMU=tabMU,TABBG=tabBG,TABBP=tabBP,
 ASYM='%.1f'%asym,TAIL='%.1f'%tail,B18='%.3f'%BG[2],B51='%.3f'%BG[-1],BP51='%.3f'%BP[-1],BP18='%.3f'%BP[2],
 SUMBP='%.2f'%sum(BP[i] for i,r in enumerate(rows) if r['n']>=18), NZ='%d'%sum(r['zeros'] for r in rows), TOTG='%d'%sum(r['G'] for r in rows))
BODY=r'''**R1647（(A4) 的尖锐性可以整体放弃：混合 Paley--Zygmund $+$ 对数切比雪夫给出初等定理 $\mathbb P[X=0]\le64CK^2/(\log(\mu/2))^2$——只需二阶矩的**常数**上界 $K$ 与对数方差的常数上界 $C$，**不需要** $\mathrm{exc}\to0$；在本系列 14 点上界为 $@B18@$（$n=18$）降到 $@B51@$（$n=51$）、逐点常数版 $@BP18@$ 降到 $@BP51@$，渐近 $@ASYM@/n^2$ 故 Borel--Cantelli 给「$X_{\mathrm{pf}}=0$ 只发生有限多次」；据此 §8.5 的 (A4) 目标正式改写为三条弱目标（一阶矩下界、二阶矩常数上界、对数方差上界），而 R1646 的两通道地板 $\Phi=0.0128$ 恰好说明旧的尖锐目标不可达也无必要）**
(i) 定理（初等，四步证明）。设 $X$ 为非负整数随机变量，$\mu=\mathbb EX>0$，$K\ge1$、$C\ge0$ 满足 $\mathbb E X^2\le K\mu^2$ 与 $\operatorname{Var}(\log Y)\le C$（$Y:=\max(X,1)$），且 $\mu\ge4$。则
$\mathbb P[X=0]\le\dfrac{64\,C K^2}{\log^2(\mu/2)}$。
证明：第一步（Paley--Zygmund）对 $t=\mu/2\le\mu$ 有 $\mathbb P[X\ge\mu/2]\ge(\mu-t)^2/\mathbb E X^2=(\mu^2/4)/\mathbb E X^2\ge1/(4K)$。第二步（下界均值）在事件 $\{X\ge\mu/2\}$ 上 $\log Y=\log X\ge\log(\mu/2)$，而恒有 $\log Y\ge0$，故 $\mathbb E\log Y\ge\log(\mu/2)/(4K)$。第三步（对数切比雪夫）取 $t'=\mathbb E\log Y/2$ 得 $\mathbb P[\log Y\le\mathbb E\log Y/2]\le4C/(\mathbb E\log Y)^2\le64CK^2/\log^2(\mu/2)$。第四步（收尾）在该事件之外 $\log Y>\mathbb E\log Y/2\ge\log(\mu/2)/(8K)>0$，故 $Y>1$ 即 $X\ge2>0$。$\square$
定理的关键是**没有任何尖锐性假设**：$K$ 只需常数，$C$ 只需常数；而二阶矩法的界 $\mathbb P[X>0]\ge1/(1+\mathrm{exc})$ 要求 $\mathrm{exc}\to0$ 才能趋于 $1$。反差点在于本定理的分母 $\log^2(\mu/2)$ 自动利用 $\mu=e^{\Theta(n)}$ 的增长。
(ii) 三条经验输入（far 系列十四点，$n=12$--$51$，每图精确枚举）。$K=1+\mathrm{exc}_{\mathrm{pf}}$：$@TABK@$；$C=\operatorname{Var}(\log X_{\mathrm{pf}})$：$@TABC@$；$\mu=\mathbb E X_{\mathrm{pf}}$：$@TABMU@$。取 $n\ge18$ 的保守常数 $K\le@KMAX@$、$C\le@CMAX@$（$n=12$ 的 $C=0.0811$ 与 $\mathrm{exc}=0.064$ 只在大 $\mu$ 处失效，故 $n=12,15$ 单列），则三条输入全部成立（$\mu\ge27.9\ge4$ 对 $n\ge18$）。
(iii) 数值上界（两类常数取法）。用全局常数（$K=@KMAX@$、$C=@CMAX@$）的界 $64CK^2/\log^2(\mu/2)$：$@TABBG@$（$n=12$--$51$，最大 $2.29$ 在 $n=12$ 处，$n\ge18$ 全部 $<1$，$n\ge33$ 全部 $<0.25$）；用逐点常数（$C$ 取该点实测值）的界：$@TABBP@$（$n=18$--$51$，$n\ge18$ 之和只有 $@SUMBP@$）。渐近（$\log(\mu/2)\approx0.176n$）为 $@ASYM@/n^2$。
(iv) Borel--Cantelli 与实测。因 $\sum_{n\ge18}n^{-2}<\infty$，若三条输入以一致常数对一切 $n$ 成立，则 $X_{\mathrm{pf}}=0$ 只发生**有限多次**（比「对每个 $n$ whp」更强）；$n\ge18$ 的界之和只有 $10.5$（用尾部 $@ASYM@/n^2$ 估）。实测：$@TOTG@$ 张图上空集图共 $@NZ@$ 例（$n=12$ 的一张，$G=5914$），$n\ge15$ 无零值——与「界在 $n\le15$ 处 $>1$、$n\ge18$ 处 $<1$」的过渡位置一致。
(v) 对 §8.5 的改写（本轮主要结论）。原 (A4) 写的是「完整二阶矩不等式（重叠类 Laplace $+$ Hessian，矩阵行列式引理）」，其目标是 $\mathrm{exc}\to0$（尖锐二阶矩）。R1646 的两通道地板给出 $\mathrm{exc}_{\mathrm{pf}}\ge0.0128$（$n\ge27$ 恒定的 $\Phi\cdot0.855$）⟹ **尖锐目标不可达**；本定理说明它也**不必要**。于是 (A4) 可正式改写为三条互相独立、各自较弱的**弱目标**：
(A) 一阶矩下界 $\log\mathbb E X_{\mathrm{pf}}\ge cn$（数值 $c=0.176$；等价于 R1638 的 LD 率上界侧，数值 rate $0.3482$ 对 CLT 体部 $0.25$）；
(B) 二阶矩**常数**上界 $\mathbb E X_{\mathrm{pf}}^2\le K(\mathbb E X_{\mathrm{pf}})^2$（$K$ 任意常数；数值 $K=1.027$--$1.051$ 且随 $n$ 单调降到 $1+\Phi\cdot0.855=1.0128$）；
(C) 对数方差上界 $\operatorname{Var}(\log X_{\mathrm{pf}})\le C$（数值 $C\le@CMAX@$，结构下界 $\Phi=0.0150$）。
三条目标都不含「$o(1)$ 尖锐性」，因此重叠类 Laplace/Hessian/行列式引理的**全机器**不再是必需；粗略版本（二阶矩的有界性而非紧性）即可。
(vi) 三条目标的现状与难度对比。 (A) 是唯一仍可能需要重型工具的目标：它要求各阶矩/熵的 Laplace 型上界在指数尺度精确（R1638 的 $1.39$ 倍 CLT 差异是体部与深尾的差），但**只要求尺度正确**，不要求收敛到临界常数。(B) 最弱：只要求 $\mathbb E X_{\mathrm{pf}}^2$ 与 $(\mathbb E X_{\mathrm{pf}})^2$ 同阶（同一指数率），可由粗略 Laplac/LD 上界给；注意它与 (A) 独立。(C) 是自平均：$\log X_{\mathrm{pf}}$ 是许多贡献之和的对数，只要证「无单点主导」，其方差自动 $O(1)$（数值上 $0.0295$--$0.0811$，且 $\to\Phi$）。
(vii) 与旧路线的定量对照。二阶矩路线给出的最好无条件界是 $\mathbb P[X_{\mathrm{pf}}>0]\ge1/(1+\mathrm{exc})\to0.9873$（R1646 的上限），与 $n$ 无关；本定理的界 $\propto1/n^2$ 随 $n$ 变小，在 $n=51$ 已到 $@BP51@$（逐点）与 $@B51@$（全局）。故在「whp」这一目标上，弱目标路线严格优于尖锐二阶矩路线。
(viii) 边界六条。其一，定理是初等的，常数很松（$64$ 来自四步链），不要把它当最优界；其二，$K$、$C$、$c$ 目前是经验值，定理的条件性在于这三条一致界；其三，$\mu\ge4$ 在 $n=12$ 处只勉强满足（$\mu=9.89$），故 $n=12,15$ 的界 $>1$ 无信息；其四，$C$ 在 $n=12$ 的 $0.0811$ 与 $\mathrm{exc}$ 的单调性使全局常数必须取早期值，逐点常数更紧但需要逐点界；其五，Borel--Cantelli 只给「有限多次」，不给具体次数；其六，(A) 的解析证明仍是整个 P1a 链的瓶颈，本定理只降低 (B)(C) 的门槛。'''
LEDGER=r'''| R1647 | (A4) 尖锐性可整体放弃：初等定理 $\mathbb P[X=0]\le64CK^2/\log^2(\mu/2)$（Paley--Zygmund $+$ 对数切比雪夫，四步证明）只需二阶矩常数上界 $K$ 与对数方差常数上界 $C$，**不需要** $\mathrm{exc}\to0$；十四点上界 $@B18@$--$@B51@$（逐点 $@BP18@$--$@BP51@$），渐近 $@ASYM@/n^2$ ⟹ Borel--Cantelli；14 点输入 $K=@TABK@$、$C\le@CMAX@$。§8.5 的 (A4) 据此改写为三条弱目标（一阶矩下界 / 二阶矩常数上界 / 对数方差上界） | @@BT@@COMPUTATIONALLY_VERIFIED@@BT@@｜research/r1707_pz.py |'''
APPN=r'''| R1647 | 见正文（Paley--Zygmund $+$ 对数切比雪夫的零概率界、三输入数值、Borel--Cantelli、(A4) 改写为三条弱目标） | @@BT@@COMPUTATIONALLY_VERIFIED@@BT@@｜research/r1707_pz.py |'''
APPEND=r'''（R1647 改写 (A4)：尖锐二阶矩不需要——混合 Paley--Zygmund 与对数切比雪夫给初等界 $\mathbb P[X_{\mathrm{pf}}=0]\le64CK^2/\log^2(\mu/2)$，只需二阶矩**常数**上界与对数方差常数上界，十四点上界 $@B18@$--$@B51@$、渐近 $@ASYM@/n^2$ ⟹ Borel--Cantelli；§8.5 的 (A4) 正式改写为「一阶矩下界 $+$ 二阶矩常数上界 $+$ 对数方差上界」三条弱目标，与 R1646 的地板 $\Phi=0.0128$ 相容）'''
blocks=[BODY,LEDGER,APPN,APPEND]
out=[]
for k,b in enumerate(blocks):
    for a,v in tok.items(): b=b.replace('@'+a+'@',v)
    b=b.replace('@@BT@@',BT)
    b=re.sub(r'\s*\n\s*',' ',b).strip()
    assert '\n' not in b and '\r' not in b,'LF block %d'%k
    assert '@' not in b,'residual @ block %d'%k
    assert b.count('$')%2==0,'odd $ block %d: %d'%(k,b.count('$'))
    if k in (1,2): assert b.count('|')==4,'pipes %d'%b.count('|')
    out.append(b)
assert out[0].startswith('**R1647（')
open('research/r1647_text.txt','w',encoding='utf-8',newline='').write('\n@@@\n'.join(out))
print('blocks',[len(b) for b in out],'total',sum(len(b) for b in out))
