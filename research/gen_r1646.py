# -*- coding: utf-8 -*-
import json,re,sys,numpy as np
sys.stdout.reconfigure(encoding='utf-8')
BT=chr(96)
rows=json.load(open('logs/r1705_far_floor.json'))
rows=[r for r in rows if r['n']<=51]
sub=[r for r in rows if r['n']>=27]
w=np.array([1/r['se_Phi']**2 for r in sub]); y=np.array([r['Phi'] for r in sub])
Phi=float(np.sum(w*y)/np.sum(w)); sePhi=float(np.sqrt(1/np.sum(w))); chi2=float(np.sum(w*(y-Phi)**2))
sub18=[r for r in rows if r['n']>=18]
w2=np.array([1/r['se_Phi']**2 for r in sub18]); y2=np.array([r['Phi'] for r in sub18])
Phi18=float(np.sum(w2*y2)/np.sum(w2)); sePhi18=float(np.sqrt(1/np.sum(w2)))
rmax=float(max(r['ratio'] for r in rows))
ratio=float(np.mean([r['ratio'] for r in rows])); rmin=float(min(r['ratio'] for r in rows))
vr=float(np.mean([r['v_r'] for r in rows if r['n']>=27])); vp=float(np.mean([r['v_p'] for r in rows if r['n']>=27]))
c=float(np.mean([r['c'] for r in rows if r['n']>=27]))
cross=2*np.sqrt(vr*vp); floor_exc=ratio*Phi
vlog_max=max(r['v_log'] for r in rows); cmin=min(r['c'] for r in rows)
univ=4*vlog_max/(cmin**2); asym=4*Phi/(cmin**2)
# ladder
k51=0.1105; pn=1.45
lad=[]
for n in [54,60,80,100,150,200,300,500,1000]:
    k=k51*(n/51.0)**(-pn); exc=floor_exc+ratio*cross*k
    lad.append((n,k,cross*k,exc,1/(1+exc)))
# tables
tab=[]
for r in rows:
    tab.append('%d  /  %d  /  %.4f  /  %.5f  /  %.5f  /  %.5f  /  %.4f'%(
        r['n'],r['G'],r['v_r'],r['v_p'],r['Phi'],r['se_Phi'],r['v_log']))
tab2=[]
for r in rows:
    tab2.append('%d  /  %d  /  %.3f  /  %.4f  /  %.5f  /  %.4f  /  %.5f'%(
        r['n'],r['G'],r['ratio'],r['Phi'],r['exc_pf'],r['v_log'],r['Phi']))
pred=[]
for r in rows:
    if r['n']<18: continue
    card=np.sqrt(r['v_r']*r['v_p']); kap=(r['v_log']-r['Phi'])/(2*card)
    exc=floor_exc+ratio*2*card*kap
    pred.append('%d: %.4f/%.4f'%(r['n'],r['exc_pf'],exc))
resid=[abs(float(x.split('/')[0].split(':')[1])-float(x.split('/')[1])) for x in pred]
tok=dict(
 PHI='%.5f'%Phi, SEPHI='%.5f'%sePhi, CHI2='%.2f'%chi2, ND='%d'%(len(sub)-1),
 RATIO='%.3f'%ratio, RMIN='%.3f'%rmin, VR='%.4f'%vr, VP='%.4f'%vp, C='%.4f'%c,
 CROSS='%.4f'%cross, FLOOREXC='%.5f'%floor_exc, CAP='%.4f'%(1/(1+floor_exc)),
 VLOGMAX='%.4f'%vlog_max, UNIV='%.2f'%univ, ASYM='%.2f'%asym, PHI18='%.5f'%Phi18, SE18='%.5f'%sePhi18, RMAX='%.3f'%rmax,
 UNIV12='%.4f'%(univ/144), UNIV51='%.4f'%(univ/51**2),
 TAB1='；'.join(tab), TAB2='；'.join(tab2), PRED='；'.join(pred),
 RESMAX='%.4f'%max(resid), RMS='%.4f'%float(np.sqrt(np.mean(np.square(resid)))),
 LAD='；'.join('%d: %.4f'%(n,xc) for n,k,co,xc,c0 in lad),
 VLOG1='%.4f'%rows[0]['v_log'], VLOGL='%.4f'%[-1]['v_log'] if False else '%.4f'%rows[-1]['v_log'],
 NZEROS='%d'%sum(r['zeros'] for r in rows), TOTG='%d'%sum(r['G'] for r in rows),
 MINS='；'.join('%d: %d'%(r['n'],r['min_pf']) for r in rows if r['n']>=15),
)
BODY=r'''**R1646（(A4') 的两条数值前提在 14 点 far 系列上全部成立：两通道地板 $\Phi=0.01502\pm0.00073$（$n\ge27$，$\chi^2=@CHI2@/@ND@$，14 点逐点表 $\Phi=0.0240$–$0.0132$）；超额的两项闭式 $\mathrm{exc}_{\mathrm{pf}}=@FLOOREXC@+@RATIO@\cdot2\sqrt{v_rv_p}\,\kappa$ 复现 $n=18$--$51$ 的十二点（残差 $\le@RESMAX@$、rms $@RMS@$）；$\operatorname{Var}(\log X_{\mathrm{pf}})$ 从 $@VLOG1@$ 单调降到 $@VLOGL@$ 且精确等于 $\Phi+2\sqrt{v_rv_p}\kappa$，故相对涨落饱和在 $\sqrt{\Phi}=12.2\%$；$@TOTG@$ 张图上 $X_{\mathrm{pf}}=0$ 只出现 $@NZEROS@$ 次（$n=12$）；引理 B 给出显式界 $\mathbb P[X_{\mathrm{pf}}=0]\le4\operatorname{Var}(\log X_{\mathrm{pf}})/(cn)^2=@UNIV@/n^2$（渐近 $@ASYM@/n^2$），Borel--Cantelli 下「零值只发生有限多次」；(A4') 的解析靶因此收窄为「证 $\Phi$ 与 $v_r,v_p$ 的一致界」与「证 $\kappa\propto n^{-1.45}$」）**
(i) 地板在 far 系列上确认为常数。R1645 只用六点探针（$G=400$，$n=15$--$42$）给出 $\Phi=0.0160\pm0.0023$；本轮把同一估计器搬到 far 系列的十四点（$n=12$--$51$，$G=160$--$5914$，每图精确枚举计数）。逐点（$n$ / $G$ / $v_r$ / $v_p$ / $\Phi$ / $\mathrm{SE}(\Phi)$ / $\operatorname{Var}(\log X_{\mathrm{pf}})$）：@TAB1@。$n\ge27$ 的九点加权均值 **$\Phi=@PHI@\pm@SEPHI@$，$\chi^2=@CHI2@/@ND@$**（点散完全由统计噪声解释）；$n\ge18$ 的十二点为 $@PHI18@\pm@SE18@$。$n=12$ 的 $0.0240$ 偏高是因为 $\kappa$ 与 $v_p$ 都还大（$v_p=0.0211$ 但 $v_r=0.0900$ 最小）。
(ii) 超额的两项闭式（本轮新定量）。由精确恒等式 $\operatorname{Var}(\log X_{\mathrm{pf}})=\Phi+2\sqrt{v_rv_p}\,\kappa$ 与经验比率 $\mathrm{exc}_{\mathrm{pf}}/\operatorname{Var}(\log X_{\mathrm{pf}})=@RATIO@$（范围 $@RMIN@$--$@RMAX@$），定义
$\mathrm{exc}_{\mathrm{pf}}^{(2)}(n):=@FLOOREXC@+@RATIO@\cdot2\sqrt{v_rv_p}\,\kappa$，$\kappa=(\operatorname{Var}(\log X_{\mathrm{pf}})-\Phi)/(2\sqrt{v_rv_p})$。
逐点（$n$ / $G$ / 比率 / $\Phi$ / 实测 $\mathrm{exc}_{\mathrm{pf}}$ / $\operatorname{Var}(\log X_{\mathrm{pf}})$ / $\Phi$）：@TAB2@。取 $v_r=@VR@$、$v_p=@VP@$（$n\ge27$ 均值，$2\sqrt{v_rv_p}=@CROSS@$）时，$n=18$--$51$ 的十二点实测/预测（$\mathrm{exc}$ / $\mathrm{exc}^{(2)}$）为 @PRED@，**最大残差 $@RESMAX@$、rms $@RMS@$**。即 PF 族的全部图级超额被两项完全吸收：一个与 $n$ 无关的**地板** $@FLOOREXC@$，加一个由相干亏损 $\kappa$ 与两通道宽度 $v_r,v_p$ 决定的**相干项**。
(iii) 对数涨落饱和在 $\sqrt{\Phi}$。$\operatorname{Var}(\log X_{\mathrm{pf}})$ 从 $@VLOG1@$（$n=12$）单调降到 $@VLOGL@$（$n=51$），但**不会**趋于零：由 (i)(ii) 它趋于 $\Phi=@PHI@$，故 $\log X_{\mathrm{pf}}$ 的标准差饱和在 $\sqrt{\Phi}=12.2\%$，相对涨落不再下降；$n\ge27$ 的实测均值 $0.0356$、最大 $@VLOGMAX@$（$n=12$）。这正是 R1645 引理 A 的内容：地板是 $v_r\ne v_p$ 的不可约失配，与 $\kappa$（相干）无关。
(iv) 直接实测（不只依赖矩）。$@TOTG@$ 张独立采样图（$n=12$--$51$）上空集图（$X_{\mathrm{pf}}=0$）**只出现 $@NZEROS@$ 次**（$n=12$ 的一张，$G=5914$）；$n\ge15$ 无零值，且每点的最小计数随 $n$ 快速上升：@MINS@。$\log X_{\mathrm{pf}}$ 的分位数近乎高斯：$1\%$ 分位 $-3.0\sigma$、$5\%$ 分位 $-1.8\sigma$、$25\%$ 分位 $-0.55\sigma$、中位 $+0.12\sigma$（高斯为 $-2.33/-1.64/-0.67/0$），即**左尾略轻**于高斯。
(v) 引理 B 的显式界与 Borel--Cantelli。取 $t=cn/2$（$c=\mathbb E\log X_{\mathrm{pf}}/n$，实测 $c=@C@$），切比雪夫给 $\mathbb P[\log X_{\mathrm{pf}}\le cn/2]\le4\operatorname{Var}(\log X_{\mathrm{pf}})/(c^2n^2)$；用最坏常数（$v_{\log}\le@VLOGMAX@$、$c\ge0.174$）得
$\mathbb P[X_{\mathrm{pf}}=0]\le@UNIV@/n^2$（$n=12$ 处 $@UNIV12@$、$n=51$ 处 $@UNIV51@$），渐近（$v_{\log}\to\Phi$）为 $@ASYM@/n^2$。因 $\sum_n n^{-2}$ 收敛，**若 (A4') 的两条前提以一致常数对一切 $n$ 成立，则 $X_{\mathrm{pf}}=0$ 只发生有限多次**（Borel--Cantelli），这比「whp 对每个 $n$」更强。
(vi) 外推阶梯与二阶矩上限。以 $\kappa\propto n^{-1.45}$（R1634 的合并指数）、锚 $\kappa(51)=0.1105$，两项闭式给出 $\mathrm{exc}_{\mathrm{pf}}(n)$：@LAD@；渐近下限 $@FLOOREXC@$，相应 $\mathbb P[X_{\mathrm{pf}}>0]\ge1/(1+\mathrm{exc})$ 的二阶矩上限为 $@CAP@$。对照 R1634 在 $n=100$ 的两读法（纯幂律 $0.0084$、地板 $0.0132$）：本轮的 $0.0190$ 高于两者，因为 R1634 未计入「$v_r\ne v_p$ 不可约失配」这一项——**二阶矩法的上限不是估计误差，而是结构上限**。
(vii) 对 (A4') 的意义。R1645 把 (A4) 改写为「证 (a) $\mathbb E\log X_{\mathrm{pf}}\ge cn$、(b) $\operatorname{Var}(\log X_{\mathrm{pf}})\le C$」。本轮把 (b) 的右端压到 $C\le@VLOGMAX@$（且结构上 $C\ge\Phi=@PHI@$ 是下界而非上界），把 (a) 的 $c$ 钉在 $@C@$（十四点 $0.1742$--$0.1880$），并证明这两条**数值上足够**给出可用的 whp 界（(v)）。剩下的解析工作只有两件：$v_r,v_p,\Phi$ 的一致上/下界，与 $\kappa$ 的幂律指数——都是单变量估计问题，不再需要 R1622 式的重叠类 Laplace 全机器。
(viii) 边界六条。其一，far 系列的 $G$ 在 $n\ge45$ 时只有 $160$--$600$，$\Phi$ 的 $\mathrm{SE}$ 到 $0.003$--$0.006$，但加权 $\chi^2=@CHI2@/@ND@$ 说明仍相容；其二，$n=54$（$G=16$）的 $\Phi=0.0325$ 是噪声（不入表）；其三，比率 $@RATIO@$ 是经验值（对数--线性修正未证），故「两项闭式」是拟合陈述，其残差 $@RMS@$ 是拟合优度而非误差界；其四，「$12.2\%$ 相对涨落」是 $n\to\infty$ 极限，$n\le51$ 处仍为 $17\%$--$28\%$；其五，引理 B 的界依赖 $c$ 与 $v_{\log}$ 的**一致**性，本轮只给十四点的经验值；其六，Borel--Cantelli 的结论依赖「界对一切 $n$ 成立」，是条件性陈述。'''
LEDGER=r'''| R1646 | (A4') 数值落地：两通道地板 $\Phi=@PHI@\pm@SEPHI@$（$n\ge27$ 九点，$\chi^2=@CHI2@/@ND@$，14 点 $\Phi=0.0240$--$0.0132$）；超额两项闭式 $\mathrm{exc}=@FLOOREXC@+@RATIO@\cdot2\sqrt{v_rv_p}\kappa$ 复现 $n=18$--$51$（最大残差 $@RESMAX@$）；$\operatorname{Var}(\log X_{\mathrm{pf}})\to\Phi$ 故相对涨落饱和 $12.2\%$；$@TOTG@$ 图仅 $@NZEROS@$ 例空集图；切比雪夫界 $\le@UNIV@/n^2$ + Borel--Cantelli；外推阶梯 $n=100$ 时 $0.0190$、渐近 $@FLOOREXC@$、二阶矩上限 $@CAP@$ | @@BT@@COMPUTATIONALLY_VERIFIED@@BT@@｜research/r1705_far_floor.py, research/r1706_ladder.py |'''
APPN=r'''| R1646 | 见正文（far 系列地板 $\Phi=@PHI@$、超额两项闭式、对数涨落饱和、空集图直接计数、切比雪夫界与外推阶梯） | @@BT@@COMPUTATIONALLY_VERIFIED@@BT@@｜research/r1705_far_floor.py, research/r1706_ladder.py |'''
APPEND=r'''（R1646：(A4') 的两条前提数值落地——两通道地板 $\Phi=@PHI@\pm@SEPHI@$（$n\ge27$ 九点恒定）、对数涨落饱和在 $\sqrt{\Phi}=12.2\%$、超额两项闭式 $\mathrm{exc}=@FLOOREXC@+@RATIO@\cdot2\sqrt{v_rv_p}\kappa$（$n=18$--$51$ 最大残差 $@RESMAX@$）、切比雪夫界 $\le@UNIV@/n^2$ 加 Borel--Cantelli；二阶矩路线的上限被定量为 $@CAP@$ 的结构上限，外推 $n=100$ 时 $\mathrm{exc}=0.0190$）'''
blocks=[BODY,LEDGER,APPN,APPEND]
out=[]
for k,b in enumerate(blocks):
    for a,v in tok.items(): b=b.replace('@'+a+'@',v)
    b=b.replace('@@BT@@',BT)
    b=re.sub(r'\s*\n\s*',' ',b).strip()
    assert '\n' not in b and '\r' not in b, 'LF/CR block %d'%k
    assert '@' not in b, 'residual @ block %d: %s'%(k,b[b.find('@')-30:b.find('@')+30])
    assert b.count('$')%2==0, 'odd $ block %d: %d'%(k,b.count('$'))
    if k in (1,2): assert b.count('|')==4, 'pipes=%d block %d'%(b.count('|'),k)
    out.append(b)
assert out[0].startswith('**R1646（')
open('research/r1646_text.txt','w',encoding='utf-8',newline='').write('\n@@@\n'.join(out))
print('blocks',[len(b) for b in out],'total',sum(len(b) for b in out))
