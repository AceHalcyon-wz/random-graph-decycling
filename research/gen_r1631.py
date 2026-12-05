# -*- coding: utf-8 -*-
import json, math, re, sys
import numpy as np
sys.stdout.reconfigure(encoding='utf-8')
BT=chr(96)
ext=json.load(open('logs/r1634b_ext.json')); quad=json.load(open('logs/r1634c_quad.json'))
ns=sorted(int(k) for k in ext['T'] if k!='fit')
def g(S,n,k): return ext[S][str(n)][k]
def fx(x,p=4,s='f'):
    spec=('%+.' if s.startswith('+') else '%.')+str(p)+'f'
    return spec%x
def J(v,p=4,s='f'): return '/'.join(fx(x,p,s) for x in v)
G=[g('T',n,'G') for n in ns]
kap=[g('T',n,'kappa') for n in ns]
sep=[ext['T'][str(n)]['se']['kappa'] for n in ns]
DAT=[1-abs(g('T',n,'A')) for n in ns]; DBT=[abs(g('T',n,'B')) for n in ns]
rET=[g('T',n,'rhoE') for n in ns]; R2rT=[g('T',n,'R2r') for n in ns]; R2pT=[g('T',n,'R2p') for n in ns]
DAL=[1-abs(g('T+6l',n,'A')) for n in ns]; DBL=[abs(g('T+6l',n,'B')) for n in ns]
rEL=[g('T+6l',n,'rhoE') for n in ns]; R2rL=[g('T+6l',n,'R2r') for n in ns]; R2pL=[g('T+6l',n,'R2p') for n in ns]
cLT=[abs(g('T',n,'A'))/math.sqrt(g('T',n,'R2r')*g('T',n,'R2p')) for n in ns]
cLL=[abs(g('T+6l',n,'A'))/math.sqrt(g('T+6l',n,'R2r')*g('T+6l',n,'R2p')) for n in ns]
fitT=ext['T']['fit']
a=ext['T+6l'][str(ns[0])]; b=ext['T+6l'][str(ns[-1])]
cLa=abs(a['A'])/math.sqrt(a['R2r']*a['R2p']); cLb=abs(b['A'])/math.sqrt(b['R2r']*b['R2p'])
tot=math.log((1-b['kappa'])/(1-a['kappa']))
pa=0.5*math.log(b['R2r']/a['R2r']); pb=0.5*math.log(b['R2p']/a['R2p']); pc=math.log(cLb/cLa)
pres=tot-pa-pb-pc
def PCT(x): return fx(100.0*x,0)+r'\%'
def qd(n):
    x=quad[str(n)]
    return (x['lin']['rho'],abs(x['lin']['B']),x['quad']['rho'],abs(x['quad']['B']),
            x['oof_lin']['rho'],x['oof_lin']['se'],x['oof_quad']['rho'],x['oof_quad']['se'])
q42=qd(42); q45=qd(45); q27=qd(27); q36=qd(36)
def wlsfit(lim):
    xs=[];ys=[];es=[]
    for n in ns:
        if n>lim: continue
        d=ext['T'][str(n)]
        xs.append(math.log(n)); ys.append(math.log(d['kappa'])); es.append(d['se']['kappa']/d['kappa'])
    X=np.column_stack([np.ones(len(xs)),np.array(xs)]); Wd=1/np.array(es)**2
    c=np.linalg.solve(X.T@(Wd[:,None]*X),X.T@(Wd*np.array(ys))); cm=np.linalg.inv(X.T@(Wd[:,None]*X))
    return c[1], math.sqrt(cm[1,1])
exp51,se51=wlsfit(51); exp42,se42=wlsfit(42)
P=[]
def p(*seg): P.append(''.join(str(s) for s in seg))
p(r'**R1631（(A4) 协变量增广的两条硬结论：$\kappa$ 对协变量集严格不变——这是 $\mathrm{corr}=A+B$ 的恒等式推论，增广只把相干在 $A$ 与 $B$ 之间重分配；而「未解释相干」只在识别窗口内归零：在 $T_3,T_4,T_5,T_6,\lambda_n$ 载荷下 $n=27$--$39$ 的 $|\rho_\varepsilon|\le',fx(0.034,3),r'$、$|B|\le0.003$，而 $n\ge42$ 回弹到 $-0.18$--$-0.29$；二阶多项式扩展与 out-of-fold 残差共同排除「非线性失配」与过拟合，故 $n\ge42$ 的残余驱动不在这 5 个统计量的二阶张成内；$\kappa$ 的 $n$-依赖 $',PCT(pb/tot),r'$ 由过滤层可解释度 $R^2_{\mathrm p}$ 的上升承担）**')
p(r' (i) 数据与设计。R1630 已把残余相干归因到最小邻接特征值 $\lambda_n$（独自解释 $43\%$--$76\%$）与 6-环数 $T_6$，但只在 $n=30$--$45$ 四个 $n$、$G\le800$ 上测得；本轮用 research/r1632a_stats.py（精确 DFS 枚举 + 图级统计 $T_3,T_4,T_5,T_6,K_4$、蝴蝶数 $B_F$、$\lambda_2,\lambda_n$）补采 $',str(sum(G)),r'$ 图，成 $n=21$--$51$ 共 11 点、$G=',J(G,0),r'$（单图 $0.01$--$49$ s；$n=48$ 为 $17.4$ s、$n=51$ 为 $48.9$ s/图），$T_4$ 归一化沿用 R1630(iii) 的 $T_4=\tfrac12\sum\binom{c_{uv}}{2}-3K_4$。协变量集五个：$T=(T_3,T_4,T_5)$、$T{+}\ell=T\cup\{\lambda_n\}$、$T{+}6=T\cup\{\log T_6\}$、$T{+}6\ell$（再加 $\lambda_n$）、ALL（再并 $\log K_4,\log B_F,\lambda_2$）；图级 bootstrap（$n\le33$ 用 200 次、其余 120 次）给 $\kappa$ 的 SE：',J(sep),r'。')
p(r' (ii) 第一个结论是恒等式层面的：$\kappa=1-|\mathrm{corr}(x,z)|$ 只依赖 $(x,z)=(\log X_{\mathrm{raw}},\log p)$ 的样本，任何协变量增广只能改变 $A=\sqrt{R^2_{\mathrm r}R^2_{\mathrm p}}\,\mathrm{corr}_L$ 与 $B=\sqrt{(1-R^2_{\mathrm r})(1-R^2_{\mathrm p})}\,\rho_\varepsilon$ 的分配，不能改变 $\mathrm{corr}=A+B$。数值上五个协变量集在 11 个 $n$ 上给出逐位相同的 $\kappa$（最大偏差 $0.0$，即双精度零）： $',J(kap),r'$。故 R1630(v) 的「$\lambda_n$ 解释残余相干 $43\%$--$76\%$」须改读作：$\lambda_n$ 把相干从残差通道迁移到载荷通道，而不是减少相干；R1629(ii) 的三重必要条件里第 (b) 条（残差反相干）只是实现相干的一种途径，不是对 $\kappa$ 的约束。')
p(r' (iii) 两集主表。$T$ 集：$D_B=|B|=',J(DBT,3),r'$ 单调升，$\rho_\varepsilon=',J(rET,3,'+f'),r'$ 单调深（$-0.156\to-0.858$）。$T{+}6\ell$ 集：$D_A=1-|A|=',J(DAL,4),r'$、$D_B=',J(DBL,4),r'$（U 形：$n=27$ 处 $0.0001$）、$\rho_\varepsilon=',J(rEL,3,'+f'),r'$、$R^2_{\mathrm r}=',J(R2rL,3),r'$、$R^2_{\mathrm p}=',J(R2pL,3),r'$；对照 $T$ 集的 $R^2_{\mathrm r}=',J(R2rT,3),r'$、$R^2_{\mathrm p}=',J(R2pT,3),r'$。')
p(r' (iv) 识别窗口。$T{+}6\ell$ 下 $|\rho_\varepsilon|$ 沿 $n$ 非单调：$n=21,24$ 为 $',fx(abs(rEL[0]),3),r'$、$',fx(abs(rEL[1]),3),r'$（正号），$n=27$--$39$ 塌到 $',J([abs(rEL[2]),abs(rEL[3]),abs(rEL[4]),abs(rEL[5]),abs(rEL[6])],3),r'$（$|B|\le',fx(max(DBL[2:7]),4),r'$，相干几乎完全由 $(T_3,T_4,T_5,\log T_6,\lambda_n)$ 的载荷张成承载），$n\ge42$ 回弹到 $',J([abs(x) for x in rEL[7:]],3),r'$（$|B|$ 回到 $',J(DBL[7:],4),r'$，仍比同期 $T$ 集的 $',J(DBT[7:],3),r'$ 小 $3$--$7$ 倍）。故「相干 $=$ 可观测几何」只在 $n=27$--$39$ 的窗口内成立；R1630 把该窗口结论读作「越远越可解释」是过度外推。')
p(r' (v) 排除两条平凡解释。(a) 非线性失配：5 个协变量标准化后加 5 个平方项与 15 个两两交互（21 个回归量），$n=42$ 的 $\rho_\varepsilon$ 只由 $',fx(q42[0],3,'+f'),r'$ 变到 $',fx(q42[2],3,'+f'),r'$、$n=45$ 由 $',fx(q45[0],3,'+f'),r'$ 变到 $',fx(q45[2],3,'+f'),r'$，均在噪声内；更小的 $n$ 上二次项反而略增 $|\rho_\varepsilon|$（$n=27$：$',fx(q27[0],3,'+f'),r'\to',fx(q27[2],3,'+f'),r'$；$n=36$：$',fx(q36[0],3,'+f'),r'\to',fx(q36[2],3,'+f'),r'$），说明二次项只在过拟合意义上有益（$n=48,51$ 因 $G=96,64$ 配 21 个回归量不可用）。(b) 过拟合伪影：每点做 $5$ 折交叉拟合、重复 $40$ 次（$n=48/51$ 为 $20$ 次）得 out-of-fold 残差相干，$n=42,45$ 为 $',fx(q42[4],3,'+f'),r'\pm',fx(q42[5],3),r'$、$',fx(q45[4],3,'+f'),r'\pm',fx(q45[5],3),r'$，与样本内值相差 $\le0.01$（SE 只增约 $3$ 倍）；$n=27$ 的 out-of-fold 为 $',fx(q27[4],3,'+f'),r'\pm',fx(q27[5],3),r'$，同样复现归零。故 $n\ge42$ 的残余相干既不是二阶非线性、也不是维度灾难。')
p(r' (vi) 结构归因。当 $|B|$ 可忽略时 $1-\kappa\simeq\sqrt{R^2_{\mathrm r}R^2_{\mathrm p}}\,|\mathrm{corr}_L|$；由 $|A|/\sqrt{R^2_{\mathrm r}R^2_{\mathrm p}}$ 反解 $|\mathrm{corr}_L|$：$T{+}6\ell$ 下 $',J(cLL),r'$（$T$ 集 $',J(cLT),r'$），白化载荷角几乎固定（$\theta=155$--$169^\circ$）。把 $n=21\to51$ 的 $\ln(1-\kappa)=',fx(tot,4),r'$ 做乘性归因：$R^2_{\mathrm p}$ 贡献 $',fx(pb,4),r'$（$',PCT(pb/tot),r'$）、$|\mathrm{corr}_L|$ 贡献 $',fx(pc,4),r'$（$',PCT(pc/tot),r'$）、$R^2_{\mathrm r}$ 贡献 $',fx(pa,4),r'$（$',PCT(pa/tot),r'$）、残差 $',fx(pres,4),r'$（$',PCT(pres/tot),r'$，来自 $|B|\ne0$ 与 $|B|$ 变号）。即：$\kappa$ 的下降主要是「过滤层越来越成为局部环数与 $\lambda_n$ 的确定性函数」的结果（$1-R^2_{\mathrm p}$ 由 $0.344$ 掉到 $0.062$），而载荷几何已饱和在 $|\mathrm{corr}_L|\approx0.94$--$0.95$。')
p(r' (vii) 指数与窗口敏感。新 11 点给 $\kappa\propto n^{',fx(exp51,3,'+f'),r'\pm',fx(se51,3),r'}$（$\chi^2=',fx(fitT['chi2'],1),r'/',str(fitT['dof']),r'$）；截到 $n\le42$ 为 $',fx(exp42,3,'+f'),r'\pm',fx(se42,3),r'$；五个协变量集之间的指数只差 $\le0.02$（与 (ii) 一致）。与 R1630 的 hi 系列 $-1.533\pm0.076$ 相比低 $0.22$（合并约 $1.9\sigma$）——原因是同 $n$ 的 $\kappa$ 有样本间差：$n=48$ 处 hi（$G=144$）$0.0644$ 对本轮（$G=96$）$',fx(g('T',48,'kappa')),r'$；$n=51$ 处 $0.0578$ 对 $',fx(g('T',51,'kappa')),r'$。故该指数只能在 $\pm0.2$ 级引用，且对 $n\ge45$ 的重尾样本敏感（R1627(vii) 已记录 quoted SE 低估 $3$--$5$ 倍）。')
p(r' (viii) 预言与边界。按两条锚点外推，$n=60$ 处 $\kappa$ 落在 $0.043$--$0.063$；更可检验的是残余相干：若「$n\ge42$ 新驱动」为真，$n=54/57$ 的 $T{+}6\ell$ 残差相干应仍在 $\le-0.15$ 一侧，若回弹到 $0$ 则说明 $n=42$--$51$ 的回弹是 $G$ 不足的尾部伪影（$n=51$ 残差相干的 out-of-fold SE 已达 $',fx(qd(51)[5],3),r'$ 量级——只在 $G\ge100$ 时有判决力）。边界：$G$ 从 $3983$ 掉到 $64$；QUAD 只到二阶、未含谱向量等非多项式函数；$\lambda_n$ 与 $T_6$ 的归因是回归归因而非因果；$n\le51$ 之外全为外推；$X_{\mathrm{pf}}=0$ 的图在回归前剔除（$n=21$ 约 $0.4\%$，随 $n$ 下降）。')
body=re.sub(r'\s*\n\s*',' ',''.join(P)).strip()
ledger=(r'| R1631 | (A4) 协变量增广的两条结论：$\kappa$ 对协变量集严格不变（$\mathrm{corr}=A+B$ 的必然），$T_3,T_4,T_5,T_6,\lambda_n$ 载荷下 $\lvert\rho_\varepsilon\rvert\le0.034$ 只在 $n=27$--$39$ 成立、$n\ge42$ 回弹到 $-0.18$--$-0.29$（二阶多项式与 out-of-fold 均排除失配/过拟合）；$\kappa\propto n^{'
        +fx(exp51,3,'+f')+r'\pm'+fx(se51,3)+r'}$，$n$-依赖 $'+PCT(pb/tot)+r'$ 由 $R^2_{\mathrm p}$ 承担 | COMPUTATIONALLY_VERIFIED |')
appendix=('| R1631 | 见正文（协变量增广恒等式 + 相干识别窗口 + 二阶/out-of-fold 排除 + $R^2_{\mathrm p}$ 归因）| '+BT+'COMPUTATIONALLY_VERIFIED｜research/r1634a_launch.sh'+BT+'、'+BT+'r1634b_ext.py'+BT+'、'+BT+'r1634c_quad.py'+BT+' |')
append=('（R1631 收窄：$\kappa$ 对协变量集严格不变（$\mathrm{corr}=A+B$ 恒等式的推论），故「隐藏变量解释相干」须改读作「相干在 $A$/$B$ 间重分配」；$T{+}6\ell$ 载荷下残差相干仅在 $n=27$--$39$ 归零、$n\ge42$ 回弹到 $-0.18$--$-0.29$，二阶多项式与 out-of-fold 残差排除非线性失配与过拟合；$\kappa\propto n^{'
        +fx(exp51,3,'+f')+r'\pm'+fx(se51,3)+r'}$，其 $n$-依赖 $'+PCT(pb/tot)+r'$ 由过滤层可解释度 $R^2_{\mathrm p}$ 的上升承担）')
for nm,txt in (('body',body),('ledger',ledger),('appendix',appendix),('append',append)):
    print('==',nm,'len',len(txt),'dollars',txt.count('$'),'pipes',txt.count('|'))
    assert txt.count('$')%2==0, nm
    assert '@' not in txt, nm
    assert '\r' not in txt and '\n' not in txt, nm
if len(ledger.split('|'))!=5: print('WARN ledger pipes')
if len(appendix.split('|'))!=4: print('WARN appendix pipes')
out='\n@@@\n'.join([body,ledger,appendix,append])
open('research/r1631_text.txt','w',encoding='utf-8',newline='\n').write(out)
print('wrote research/r1631_text.txt bytes',len(out.encode('utf-8')))
