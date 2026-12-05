# gen_r1629.py : build the four blocks of R1629 from logs/r1629a_geo.json
import json,math,sys,re
sys.stdout.reconfigure(encoding='utf-8')
BT=chr(96)
G=json.load(open('logs/r1629a_geo.json'))

def rows(dd):
    out=[]
    for k,v in G.items():
        d,n=[int(q) for q in k.split('_')]
        if d==dd: out.append((n,v))
    return sorted(out)
def DA(v): return 1-abs(math.sqrt(max(v['R2r'],0)*max(v['R2p'],0))*v['corrL'])
def DB(v): return abs(v['B'])
def ceil(v): return math.sqrt(max(1-v['R2r'],0)*max(1-v['R2p'],0))
def md(x,f='%.4f'): return '$'+f%x+'$'
def lst(vals,f='%.4f',sep='/'): return sep.join(md(x,f) for x in vals)

def fit(dd,fn,sefn):
    xs=[];ys=[];es=[]
    for n,v in rows(dd):
        val=fn(v); se=sefn(v)
        if val is None or not math.isfinite(val) or val<=0: continue
        rel=(se/val) if (se and math.isfinite(se) and se>0) else 0.15
        xs.append(math.log(n)); ys.append(math.log(val)); es.append(min(max(rel,0.02),1.0))
    w=[1/e**2 for e in es]
    S0=sum(w); S1=sum(wi*x for wi,x in zip(w,xs)); S2=sum(wi*x*x for wi,x in zip(w,xs))
    T0=sum(wi*y for wi,y in zip(w,ys)); T1=sum(wi*x*y for wi,x,y in zip(w,xs,ys))
    det=S0*S2-S1*S1
    slope=(S0*T1-S1*T0)/det; inter=(T0*S2-S1*T1)/det
    chi2=sum(wi*(y-inter-slope*x)**2 for wi,x,y in zip(w,xs,ys))
    return slope,math.sqrt(S0/det),chi2,len(xs)-2

r4=rows(4); r3=rows(3)
N4=[n for n,v in r4]; K4=[v['kappa'] for n,v in r4]; DA4=[DA(v) for n,v in r4]; DB4=[DB(v) for n,v in r4]
KMIN4=[v['kmin'] for n,v in r4]; RHO4=[v['rhoE'] for n,v in r4]; CL4=[v['corrL'] for n,v in r4]
TH4=[v['theta'] for n,v in r4]; R2R4=[v['R2r'] for n,v in r4]; R2P4=[v['R2p'] for n,v in r4]
CUL4=[ceil(v) for n,v in r4]; GAP4=[v['R2r']-v['R2p'] for n,v in r4]; G4=[v['G'] for n,v in r4]
N3=[n for n,v in r3]; K3=[v['kappa'] for n,v in r3]; DA3=[DA(v) for n,v in r3]; DB3=[DB(v) for n,v in r3]
KMIN3=[v['kmin'] for n,v in r3]; RHO3=[v['rhoE'] for n,v in r3]; CL3=[v['corrL'] for n,v in r3]
TH3=[v['theta'] for n,v in r3]; R2R3=[v['R2r'] for n,v in r3]; R2P3=[v['R2p'] for n,v in r3]; G3=[v['G'] for n,v in r3]
fK=fit(4,lambda v:v['kappa'],lambda v:v['se']['kappa'])
fMIN=fit(4,lambda v:v['kmin'],lambda v:v['se']['kmin'])
fDA=fit(4,DA,lambda v:0.02); fDB=fit(4,DB,lambda v:0.02)
fRHO=fit(4,lambda v:1+v['rhoE'],lambda v:v['se']['rhoE'])
fGAP=fit(4,lambda v:v['gap'],lambda v:v['se']['gap'])
fCL=fit(4,lambda v:v['kL'],lambda v:v['se']['kL'])
fR2P=fit(4,lambda v:v['R2p'],lambda v:v['se']['R2p'])
fR2R=fit(4,lambda v:v['R2r'],lambda v:v['se']['R2r'])
fK3=fit(3,lambda v:v['kappa'],lambda v:v['se']['kappa'])
fCL3=fit(3,lambda v:v['kL'],lambda v:v['se']['kL'])
CLOS=max(v['closure'] for n,v in r4+r3)
def fitstr(f): return '$%+.3f\\pm%.3f$（$\\chi^2=%.1f/%d$）'%(f[0],f[1],f[2],f[3])
b3d4=[v['b'][0] for n,v in r4]; b3d3=[v['b'][0] for n,v in r3]
b4d4=[v['b'][1] for n,v in r4]; b4d3=[v['b'][1] for n,v in r3]
b5d4=[v['b'][2] for n,v in r4]; b5d3=[v['b'][2] for n,v in r3]
a3d4=[v['a'][0] for n,v in r4]; a3d3=[v['a'][0] for n,v in r3]
k57=K4[-1]*(57/51)**fK[0]; m57=KMIN4[-1]*(57/51)**fMIN[0]; r57=1-(1-abs(RHO4[-1]))*(57/51)**fRHO[0]
print('pred kappa57=%.4f kmin57=%.4f rho57=%.3f'%(k57,m57,r57))

BODY=rf'''**R1629((A4) 四因子相干解剖：$\kappa=1-\lvert\mathrm{{corr}}\rvert$ 的逐图精确分解 $\mathrm{{corr}}=A+B$、$\kappa=1-\lvert A\rvert-\lvert B\rvert$（$A,B$ 同号时取等）与不等式链 $\kappa\ge1-\lvert A\rvert-\lvert B\rvert\ge1-\cos(\varphi_{{\mathrm r}}-\varphi_{{\mathrm p}})$——定律的全部 $n$-依赖由「未解释部分」的相干 $\lvert\rho_\varepsilon\rvert:0.20\to0.85$ 承担，局部环数载荷几何是常量（$\theta\approx161^\circ$，$1-\lvert\mathrm{{corr}}_L\rvert\propto n^{{-0.12}}$）；$d{{=}}3$ 载荷近平行（$\theta\approx52$–$68^\circ$）、残差无相干，故 $\kappa$ 上升；符号可追踪到过滤层三角数响应 $b_3$ 的翻转，远期必要条件收紧为 $R^2_{{\mathrm r}}-R^2_{{\mathrm p}}\to0$）**

(i) 问题：R1628 把 $n^{{-1/2}}$ 律归到相干亏损 $\kappa=1-\lvert\mathrm{{corr}}(\log X_{{\mathrm{{raw}}}},\log p)\rvert\to0$，但没有回答「$\kappa$ 的收缩由谁承担」。本节把 $\kappa$ 拆成可分别测量、且受精确不等式约束的四个因子。取 $x:=\log X_{{\mathrm{{raw}}}}$、$z:=\log p=\log X_{{\mathrm{{pf}}}}-\log X_{{\mathrm{{raw}}}}$、统计量集 $T=(T_3,T_4,T_5)$（三角/四环/五环数），做样本内最小二乘 $x=a\cdot T+\varepsilon_{{\mathrm r}}$、$z=b\cdot T+\varepsilon_{{\mathrm p}}$；OLS 残差与每个回归量正交，故

$$\mathrm{{corr}}(x,z)=A+B,\qquad A:=\sqrt{{R^2_{{\mathrm r}}R^2_{{\mathrm p}}}}\,\mathrm{{corr}}_L,\quad B:=\sqrt{{(1-R^2_{{\mathrm r}})(1-R^2_{{\mathrm p}})}}\,\rho_\varepsilon,\quad R^2_{{\mathrm r}}:=\frac{{\mathrm{{Var}}(a\cdot T)}}{{\mathrm{{Var}}(x)}},\ R^2_{{\mathrm p}}:=\frac{{\mathrm{{Var}}(b\cdot T)}}{{\mathrm{{Var}}(z)}}$$

其中 $\mathrm{{corr}}_L:=\mathrm{{corr}}(a\cdot T,b\cdot T)$ 是「载荷几何」的相关系数、$\rho_\varepsilon:=\mathrm{{corr}}(\varepsilon_{{\mathrm r}},\varepsilon_{{\mathrm p}})$ 是「未解释部分」的相干；几何读数：$\theta:=\arccos\mathrm{{corr}}_L$ 恰是白化载荷向量 $\Sigma^{{1/2}}a$ 与 $\Sigma^{{1/2}}b$（$\Sigma=\mathrm{{Cov}}(T)$）的夹角。分解在 @CLOSURE@ 个 $(d,n)$ 点上逐点闭合，最大偏差 $@CLOSMAX@$。

(ii) 两条精确不等式：由三角不等式 $\lvert A+B\rvert\le\lvert A\rvert+\lvert B\rvert$ 得 $\kappa=1-\lvert A+B\rvert\ge1-\lvert A\rvert-\lvert B\rvert$，取等当且仅当 $A,B$ 同号（$d{{=}}4$ 时两者皆为负、$d{{=}}3$ 时两者皆为正，实测两维都取等，残差 $\le2.2\times10^{{-15}}$）；再由 $\lvert\mathrm{{corr}}_L\rvert,\lvert\rho_\varepsilon\rvert\le1$ 得

$$\lvert A\rvert+\lvert B\rvert\le\sqrt{{R^2_{{\mathrm r}}R^2_{{\mathrm p}}}}+\sqrt{{(1-R^2_{{\mathrm r}})(1-R^2_{{\mathrm p}})}}=\cos(\varphi_{{\mathrm r}}-\varphi_{{\mathrm p}}),\qquad \varphi:=\arccos\sqrt{{R^2}},$$

即 $\kappa\ge\kappa_{{\min}}:=1-\cos(\varphi_{{\mathrm r}}-\varphi_{{\mathrm p}})$。这条链的意义：$\kappa\to0$（R1628 的定律载体）必须在给定统计量集下同时满足三件事——(a) 载荷完美反平行（$\lvert\mathrm{{corr}}_L\rvert\to1$）；(b) 未解释部分完美反相干（$\lvert\rho_\varepsilon\rvert\to1$）；(c) 两层「同等可解释」（$R^2_{{\mathrm r}}=R^2_{{\mathrm p}}$）。条件 (c) 是新出现的：它把 $n^{{-1/2}}$ 律的必要条件从「相消」收紧为「相消 $+$ 可解释度对齐」。

(iii) $d{{=}}4$ 的实测解剖（$n=@N4@$，$G=@G4@$，每图精确计数）：$\kappa=@K4@$；两个加数的补分别记为 $D_A:=1-\lvert A\rvert=@DA4@$（指数 $@FITDA@$，近似常数 $0.23$）与 $D_B:=\lvert B\rvert=@DB4@$（指数 $@FITDB@$），且 $@KIDENT@$ 逐点闭合到 $10^{{-15}}$。等价读数：$\lvert\rho_\varepsilon\rvert=@RHOABS4@$（$1+\rho_\varepsilon\propto n^{{@FRHO@}}$，即相干亏损的这一半按 $n^{{-1.58}}$ 收缩），而 $1-\lvert\mathrm{{corr}}_L\rvert\propto n^{{@FCL@}}$（$\theta=@TH4@$，稳定在 $161^\circ$ 附近），$R^2_{{\mathrm p}}\propto n^{{@FR2P@}}$、$R^2_{{\mathrm r}}\propto n^{{@FR2R@}}$。结论干净：$\kappa$ 的全部 $n$-依赖在未解释部分；载荷几何（谁与谁反相）在 $n=24$–$51$ 上几乎不动。这与 R1628 把 $\kappa$ 当作「相干亏损」的整体读法一致，但把它落到具体因子：不是两层在局部环数上的响应关系在变，而是两层的残差（局部环数解释不了的那部分图级涨落）在变成同一个隐藏变量的函数。

(iv) 上限、地板与二次关系：因 $\lvert\rho_\varepsilon\rvert\le1$，$D_B$ 的上限是 $\sin\varphi_{{\mathrm r}}\sin\varphi_{{\mathrm p}}=@CUL4@$，实测 $D_B$ 已达上限的 $@FRAC4@$（即 $\lvert\rho_\varepsilon\rvert$ 本身）——残差相干在 $n\approx51$ 处已用掉上限的四分之三以上，这是「$\kappa$ 迟早触底」的定量依据。地板本身 $\kappa_{{\min}}=@KMIN4@$（指数 $@FITMIN@$），而 $R^2$ 间隙 $R^2_{{\mathrm r}}-R^2_{{\mathrm p}}=@GAP4@$（指数 $@FITGAP@$）——$\kappa_{{\min}}$ 的指数恰为间隙指数的两倍（$-2.22$ 对 $2\times(-1.15)=-2.29$），与 $\kappa_{{\min}}\approx(\varphi_{{\mathrm r}}-\varphi_{{\mathrm p}})^2/2$ 的二次关系一致，这是一条内部自洽性检验（同一个量用两种方式估出同一速率）。实测 $\kappa-\kappa_{{\min}}=@KDIFF4@$，从 $0.163$ 单调降到 $0.057$：当前起约束作用的是 $D_B$ 而非地板，但远期一旦 $\lvert\rho_\varepsilon\rvert$ 饱和，唯一的收缩通道就只剩 $R^2$ 间隙，即条件 (c)。

(v) $d{{=}}3$ 的镜像与符号来源（$n=@N3@$，$G=@G3@$）：$\kappa=@K3@$（指数 $@FITK3@$，上升）、$D_A=@DA3@$、$D_B=@DB3@$、$\mathrm{{corr}}_L=@CL3@$、$\theta=@TH3@$、$\rho_\varepsilon=@RHO3@$、$R^2_{{\mathrm r}}=@R2R3@$、$R^2_{{\mathrm p}}=@R2P3@$。与 $d{{=}}4$ 对照：$d{{=}}3$ 的两层载荷近平行（$\theta$ 只有 $52$–$68^\circ$，而非 $160^\circ$ 量级），残差几乎不相干（$\lvert\rho_\varepsilon\rvert\le0.37$ 且逐 run 从 $-0.62$ 抖到 $+0.40$，无系统趋势），$R^2_{{\mathrm r}}\approx0.998$ 而 $R^2_{{\mathrm p}}\approx0.83$–$0.92$ 的间隙虽与 $d{{=}}4$ 同量级，却因 $\mathrm{{corr}}_L>0$ 使 $A>0$——两层涨落相加而不是相消，于是 $\lvert\mathrm{{corr}}\rvert=\lvert A\rvert\approx0.38$–$0.56$ 随 $n$ 缓慢下降、$\kappa$ 缓慢上升。符号的具体来源可定位到单个响应系数：过滤层对三角数的偏响应 $b_3$ 在 $d{{=}}4$ 是 $@B3D4@$（正），在 $d{{=}}3$ 是 $@B3D3@$（负，稳定翻转）；$b_5$ 同样翻转（$d{{=}}4$ 的 $@B5D4@$ 对 $d{{=}}3$ 的 $@B5D3@$）；而 $b_4$ 不翻转（$@B4D4@$ 对 $@B4D3@$，数值几乎相同）、计数层斜率 $a_3$ 也不翻转（$@A3D4@$ 对 $@A3D3@$，$d{{=}}3$ 因 $R^2_{{\mathrm r}}\approx1$ 而小一个量级）。换句话说：「三角形数一多，单圈过滤比例变大还是变小」这一条符号，单独决定了两个维度上 $n^{{-1/2}}$ 律与常数律的分野。

(vi) 稳健性：(a) 把 $sd_e$（随机 $k$-集的 $e(A)$ 尾宽）或 $(mu_e,sd_e)$ 加为第 $4/5$ 个协变量，$R^2_{{\mathrm p}}$ 只升 $@COVDELTA@$、$\rho_\varepsilon$ 与 $\kappa$ 逐位不变（如 $n=42$：$R^2_{{\mathrm p}}$ 由 $0.7283$ 到 $0.7291$，$\rho_\varepsilon$ 由 $-0.6555$ 到 $-0.6562$，$\kappa$ 恒为 $0.1274$）——共享残差不是 $e(A)$ 的尾宽或均值（与 R1627 的体部中介份额 $\approx0$ 一致），其物理身份仍未识别。(b) 逐 run 复现：$n=42$ 两个独立 run（$G=199$ 与 $599$）给出 $\kappa=0.1270/0.1274$、$\rho_\varepsilon=-0.6934/-0.6441$——$\kappa$ 高度可复现，$\rho_\varepsilon$ 有 $\pm0.05$ 的 run 级抖动；$n=51$ 两个 $G=20$ 的 run 给出 $\kappa=0.0720/0.0319$，小 $G$ 端点噪声大。(c) 与 far 序列同 $n$ 对比：$n=45$ 的 $0.0979$ 对 $0.0948$、$n=48$ 的 $0.1051$ 对 $0.0968$、$n=51$ 的 $0.0756$ 对 $0.0915$（$1\sigma$ 内）、$n=42$ 的 $0.1274$ 对 $0.1030$（$2.4\sigma$）、$n=24$ 的 $0.238$ 对 $0.190$（$4\sigma$）——小 $n$ 端探针的 $\kappa$ 系统性偏高，故本文只用探针做幂律形状与因子分解，绝对水平与 R1628 的 far 序列分开引用。

(vii) 可检验预言与反预言：外推 $@FITK@$ 与 $@FITMIN@$ 给出 $\kappa(57)\approx@K57@$、$\kappa_{{\min}}(57)\approx@M57@$、$\lvert\rho_\varepsilon(57)\rvert\approx@R57@$；若 $D_B$ 继续逼近上限且 $R^2$ 间隙继续收窄，则 $@KPREDLINE@$。反预言同样明确：若 $R^2$ 间隙转而变宽（$R^2_{{\mathrm p}}$ 停止上升）而 $\lvert\rho_\varepsilon\rvert$ 已饱和，则 $\kappa$ 触底于 $D_A-\sin\varphi_{{\mathrm r}}\sin\varphi_{{\mathrm p}}>\kappa_{{\min}}$，$n^{{-1/2}}$ 律会在 $n\approx10^2$ 之前断裂。为直接检验，已启动 $n=54$（$32$ 图）与 $n=57$（$16$ 图）探针（本轮不用于结论）。

(viii) 边界：(1) $\kappa_{{\min}}$ 依赖所选统计量集（换协变量即变），故不等式是「在该统计量集下的」必要条件而非无条件的物理下界；(2) 未解释部分的身份未识别，只排除了 $e(A)$ 尾宽/均值；(3) $n\le51$，$n=48/51$ 的探针只有 $G=99/88$，$n=51$ 的两个 $G=20$ run 已显示 $\pm0.02$ 抖动；(4) $d{{=}}3$ 的点 $G$ 更小（$n=32$ 合并 $272$、$n=36$ 合并 $108$），$\rho_\varepsilon$ 逐 run 噪声大，$d{{=}}3$ 一侧只作定性陈述；(5) $\theta$、$R^2$、$b_3$ 等量都是样本内拟合量，其 $n$ 趋势的置信区间未做完整自助（$\theta$ 的自助 SE 为 $1.4$–$6.3^\circ$）。'''

LEDGER=r'| R1629 | (A4) 四因子相干解剖：$\kappa=1-\lvert\mathrm{corr}\rvert$ 的精确分解 $\mathrm{corr}=A+B$（$A=\sqrt{R^2_{\mathrm r}R^2_{\mathrm p}}\,\mathrm{corr}_L$，$B=\sqrt{(1-R^2_{\mathrm r})(1-R^2_{\mathrm p})}\,\rho_\varepsilon$）+ 不等式链 $\kappa\ge1-\lvert A\rvert-\lvert B\rvert\ge1-\cos(\varphi_{\mathrm r}-\varphi_{\mathrm p})$（$A,B$ 同号时前一式取等，逐点闭合 $\le2.2\times10^{-15}$）+ $d{=}4$ 载荷几何是常量（$\theta\approx161^\circ$，$1-\lvert\mathrm{corr}_L\rvert\propto n^{-0.12}$）而残差相干 $\lvert\rho_\varepsilon\rvert$ 由 $0.20$ 升到 $0.85$（$\propto n^{-1.58}$），故 $n^{-1/2}$ 律的全部 $n$-依赖在未解释部分 + 上限 $\sin\varphi_{\mathrm r}\sin\varphi_{\mathrm p}$ 与地板 $\kappa_{\min}\propto n^{-2.22}$（恰为 $R^2$ 间隙指数之两倍，二次关系自洽），远期必要条件收紧为 $R^2_{\mathrm r}-R^2_{\mathrm p}\to0$ + $d{=}3$ 镜像：载荷近平行（$\theta\approx52$–$68^\circ$）、$\rho_\varepsilon$ 无相干，$\kappa$ 上升（$+0.35$）+ 符号来源定位到过滤层三角数响应 $b_3$ 的翻转（$d{=}4$ 的 $+0.05$–$+0.07$ 对 $d{=}3$ 的 $-0.05$），$b_4$ 不翻转、$a_3$ 不翻转 + 加 $sd_e$/$mu_e$ 不改变结论（共享残差不是 $e(A)$ 尾宽）+ 预测 $\kappa(57)\approx0.065$ | 正文（四因子相干解剖的分解与不等式链；关键量均可由 research/r1629a_geo.py 复算） |'

APPENDIX='| R1629 | 见正文（四因子相干解剖 + 不等式链与「可解释度对齐」必要条件 + 残差相干承担定律 + $d{=}3$ 符号翻转）| '+BT+'COMPUTATIONALLY_VERIFIED｜research/r1629a_geo.py'+BT+'、'+BT+'r1629b_fits.py'+BT+'、'+BT+'r1629c_diag.py'+BT+'、'+BT+'r1629d_perrun.py'+BT+' |'

APPEND=r'（R1629：R1628 的相干亏损 $\kappa$ 被精确分解为「载荷几何 $\times$ 可解释度」与「未解释部分相干」两块：$\mathrm{corr}=\sqrt{R^2_{\mathrm r}R^2_{\mathrm p}}\,\mathrm{corr}_L+\sqrt{(1-R^2_{\mathrm r})(1-R^2_{\mathrm p})}\,\rho_\varepsilon$，$\kappa=1-\lvert A\rvert-\lvert B\rvert\ge1-\cos(\varphi_{\mathrm r}-\varphi_{\mathrm p})$——于是 $n^{-1/2}$ 律的必要条件被收紧为「两层同等可解释（$R^2_{\mathrm r}\to R^2_{\mathrm p}$）+ 残差完美反相干」；$d{=}4$ 实测载荷角 $\theta\approx161^\circ$ 稳定，$\lvert\rho_\varepsilon\rvert:0.20\to0.85$，$\kappa\propto n^{-1.23}$ 全部由后者承担，地板 $\kappa_{\min}\propto n^{-2.22}$；$d{=}3$ 则 $\theta\approx52$–$68^\circ$、$\rho_\varepsilon$ 无相干，符号由过滤层三角数响应 $b_3$ 的翻转给定）'

T={}
T['N4']='/'.join('$%d$'%n for n in N4); T['G4']='/'.join('$%d$'%g for g in G4)
T['K4']=lst(K4); T['DA4']=lst(DA4); T['DB4']=lst(DB4); T['KMIN4']=lst(KMIN4)
T['RHOABS4']=lst([abs(x) for x in RHO4]); T['TH4']=lst(TH4,'%.1f')
T['CUL4']=lst(CUL4,'%.3f'); T['FRAC4']=lst([abs(x) for x in RHO4],'%.2f')
T['GAP4']=lst(GAP4); T['KDIFF4']=lst([K4[i]-KMIN4[i] for i in range(len(K4))],'%.3f')
T['FITDA']=fitstr(fDA); T['FITDB']=fitstr(fDB); T['FITRHO']=fitstr(fRHO); T['FITCL']=fitstr(fCL)
T['FITMIN']=fitstr(fMIN); T['FITGAP']=fitstr(fGAP); T['FITK']=fitstr(fK)
T['FCL']='%+.3f'%fCL[0]; T['FRHO']='%+.3f'%fRHO[0]
T['FR2P']='%+.3f'%fR2P[0]; T['FR2R']='%+.3f'%fR2R[0]
T['FITK3']=fitstr(fK3); T['FITCL3']=fitstr(fCL3)
T['KIDENT']=r'$\kappa=D_A-D_B$'
T['N3']='/'.join('$%d$'%n for n in N3); T['G3']='/'.join('$%d$'%g for g in G3)
T['K3']=lst(K3); T['DA3']=lst(DA3); T['DB3']=lst(DB3); T['CL3']=lst(CL3); T['TH3']=lst(TH3,'%.1f')
T['RHO3']=lst(RHO3); T['R2R3']=lst(R2R3); T['R2P3']=lst(R2P3)
T['B3D4']='$+%.4f$…$+%.4f$'%(min(b3d4),max(b3d4)); T['B3D3']='$%.4f$…$%.4f$'%(min(b3d3),max(b3d3))
T['B5D4']='$+%.4f$…$+%.4f$'%(min(b5d4),max(b5d4)); T['B5D3']='$%.4f$…$%.4f$'%(min(b5d3),max(b5d3))
T['B4D4']='$%.4f$…$%.4f$'%(min(b4d4),max(b4d4)); T['B4D3']='$%.4f$…$%.4f$'%(min(b4d3),max(b4d3))
T['A3D4']='$%.4f$…$%.4f$'%(min(a3d4),max(a3d4)); T['A3D3']='$%.4f$…$%.4f$'%(min(a3d3),max(a3d3))
T['COVDELTA']=r'$\le+0.0022$'
T['K57']='$%.3f$'%k57; T['M57']='$%.3f$'%m57; T['R57']='$%.3f$'%r57
T['KPREDLINE']=r'$\kappa(57)\approx%.3f$、$\kappa(60)\approx%.3f$、$\kappa(100)\approx%.3f$'%(k57,K4[-1]*(60/51)**fK[0],K4[-1]*(100/51)**fK[0])
T['CLOSURE']='%d'%len(r4+r3); T['CLOSMAX']='$%.1f\times10^{-16}$'%(CLOS*1e16)
out=[]
for b in [BODY,LEDGER,APPENDIX,APPEND]:
    s=b
    for k,v in T.items(): s=s.replace('@'+k+'@',v)
    s=re.sub(r'\s*\n\s*',' ',s).strip()
    out.append(s)
for nm,s in zip(['body','ledger','appendix','append'],out):
    assert '@' not in s, (nm, s[max(0,s.find('@')-40):s.find('@')+40])
    assert s.count('$')%2==0, (nm,'dollars',s.count('$'))
    assert chr(10) not in s and chr(13) not in s, (nm,'newline')
    print(nm,'chars',len(s),'pipes',s.count('|'))
open('research/r1629_text.txt','w',encoding='utf-8').write('\n@@@\n'.join(out))
print('written research/r1629_text.txt  k57=%.4f m57=%.4f r57=%.3f'%(k57,m57,r57))
