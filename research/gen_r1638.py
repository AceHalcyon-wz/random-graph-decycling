import json,re,sys,math
sys.stdout.reconfigure(encoding='utf-8')

m3=json.load(open('logs/r1650_m3.json'))
rate=json.load(open('logs/r1651_rate.json'))

# ---- M3 rows ----
rows=[]
for key in ('4_12','4_15','3_12','3_16'):
    v=m3[key]; d=v['d']; n=v['n']; G=v['G']
    E1=v['E1']['inter']; E2=v['E2']['inter']; E3=v['E3']['inter']
    sl=v['E3']['slope']; rs=v['E3']['resid']; V=v['Vmean']
    k3=E3-3*E1*E2+2*E1**3
    sk=k3/V**1.5
    rows.append(r'（$d=%d,n=%d,G=%d$；$%.4f$；$%+.5f$；$%.1f\times10^{-13}$；$%.5f$；$%+.3f$；$%+.3f$）'%(d,n,G,E3,sl,rs*1e13,V,k3,sk))
M3ROWS='；'.join(rows)

# ---- LD rate series ----
def series(sysname):
    xs=[r for r in rate if r['sys']==sysname]
    xs.sort(key=lambda r:r['n'])
    return xs
d4=series('d4'); d3=series('d3')
RATE4='/'.join('%.4f'%r['rate'] for r in d4)
RATE3='/'.join('%.4f'%r['rate'] for r in d3)
print('d4 ns',[r['n'] for r in d4]); print('d3 ns',[r['n'] for r in d3])

def fit(sysname):
    xs=series(sysname)
    # rate = r_inf + a/n  -> linear in 1/n
    A=[[1.0,1.0/r['n']] for r in xs]; y=[r['rate'] for r in xs]
    import numpy as np
    c,res,rank,sv=np.linalg.lstsq(np.array(A),np.array(y),rcond=None)
    pred=np.array(A)@c
    mx=float(np.max(np.abs(pred-np.array(y))))
    # lnEX/n = L + b/n
    A2=[[1.0,1.0/r['n']] for r in xs]; y2=[r['lnRate'] for r in xs]
    c2,_,_,_=np.linalg.lstsq(np.array(A2),np.array(y2),rcond=None)
    pred2=np.array(A2)@c2
    mx2=float(np.max(np.abs(pred2-np.array(y2))))
    return c[0],c[1],mx,c2[0],c2[1],mx2
r4i,a4,m4,l4,b4,m4b=fit('d4')
r3i,a3,m3f,l3,b3,m3bf=fit('d3')
def eform(x):
    e=int(math.floor(math.log10(abs(x))))
    m=x/10**e
    return r'%.1f\times10^{%d}'%(m,e)
RINF4='%.4f'%r4i; ASL4='%.4f'%a4; RES4=eform(m4); LN4='%.4f'%l4; BL4='%.4f'%b4
RINF3='%.4f'%r3i; ASL3='%.4f'%a3; RES3=eform(m3f); LN3='%.4f'%l3; BL3='%.4f'%b3
rat4=r4i/0.25; rat3=r3i/(1.0/12.0)
RATIO4='%.3f'%rat4; RATIO3='%.3f'%rat3
DEP4='%.3f'%math.sqrt(2*r4i); DEP3='%.3f'%math.sqrt(2*r3i)
c5=0.92569; D5='%.3f'%(1.25*c5*c5/2)

# KP3 / SK3 for d4 n=12
v=m3['4_12']; E1=v['E1']['inter']; E2=v['E2']['inter']; E3=v['E3']['inter']; V=v['Vmean']
k3=E3-3*E1*E2+2*E1**3
KP3='%.3f'%k3; SK3='%.3f'%(k3/V**1.5)
print('r4i',RINF4,'a4',ASL4,'res',RES4,'ln4',LN4,'rat4',RATIO4,'dep4',DEP4)
print('r3i',RINF3,'a3',ASL3,'res',RES3,'ln3',LN3,'rat3',RATIO3,'dep3',DEP3,'D5',D5)
print('kp3',KP3,'sk3',SK3)
print(M3ROWS)

TOK=dict(M3ROWS=M3ROWS,RATE4=RATE4,RATE3=RATE3,RINF4=RINF4,ASL4=ASL4,RES4=RES4,LN4=LN4,
         RINF3=RINF3,ASL3=ASL3,RES3=RES3,LN3=LN3,RATIO4=RATIO4,RATIO3=RATIO3,
         DEP4=DEP4,DEP3=DEP3,D5=D5,KP3=KP3,SK3=SK3)

BODY=r'''**R1638（(A4) 一阶矩的两条硬结构：独立 $m$-集事件的对数概率是纯 LD 率（外推 $r_\infty=0.3482$ 与 $0.1280$，为 CLT 体部率的 $1.39$ 与 $1.54$ 倍）；第三矩是第一个图依赖累积量且严格仿射于三角形数 $T_3$（残差 $10^{-13}$，斜率 $+0.073$/$+0.072$ 与 $+0.027$/$+0.033$），故 R1627 的 $T_3$ 通道是结构必然）**

(i) **问题与恒等式**：R1637 把单集边数的均值与方差做成了 $(n,d,s)$ 的闭式（与图结构无关），并给出 Cantelli 上界 $\mathbb E X_{\mathrm{raw}}\le\binom nk/(1+c_d^2n)$；但那只是 $\Theta(1/n)$ 因子，一阶矩的真实量级是指数率。由 $X_{\mathrm{raw}}=I(G,m)$ 与 $\mathbb E X_{\mathrm{raw}}=\binom nm\,P(e(B)=0)$（$B$ 为均匀随机 $m$-子集，$m=n-k=b(d)n$）得一阶矩问题**精确等价**于随机 $m$-集独立性的 LD 问题：定义 $\mathrm{rate}_n:=[\log\binom nm-\log\mathbb E X_{\mathrm{raw}}]/n=-\frac1n\log P(e(B)=0)$，则 $P(e(B)=0)=e^{-n\,\mathrm{rate}_n}$。

(ii) **两条 LD 率**：$d=4$（13 点，$n=12$ 至 $48$，$G=5914$ 至 $80$）得 $\mathrm{rate}_n=$ @RATE4@，单调升；两参数外推 $\mathrm{rate}=r_\infty+a/n$ 给 $r_\infty=@RINF4@$（$a=@ASL4@$，最大残差 $@RES4@$），同法 $\log\mathbb E X_{\mathrm{raw}}/n\to@LN4@$。$d=3$（8 点，$n=12$ 至 $40$）得 $\mathrm{rate}_n=$ @RATE3@，外推 $r_\infty=@RINF3@$（$a=@ASL3@$，残差 $@RES3@$）、$\log\mathbb E X_{\mathrm{raw}}/n\to@LN3@$。与 R1637 的 CLT 体部率 $c_4^2/2=1/4$、$c_3^2/2=1/12$ 相比：**实测/高斯 $=@RATIO4@$（$d=4$）与 $@RATIO3@$（$d=3$）**，即体部只解释 $72\%$ 与 $65\%$ 的指数率；等价地，有效深度 $\sqrt{2r_\infty}=@DEP4@\sqrt n$ 与 $@DEP3@\sqrt n$，比 CLT 的 $c_d\sqrt n$ 高 $18\%$ 与 $24\%$。这是 (A4) 一阶矩缺口的第一个定量陈述。

(iii) **第三矩结构定理**：在四个 $(d,n)$ 组合上暴力枚举全部 $\binom nk$ 个 $k$-集（$k=dn/(2d-2)$；$G=200/80/120/60$ 张图）：$\mathbb E X$、$\mathbb E X^2$、$\operatorname{Var}X$ 的图间极差**恰为 $0$**（OLS 残差 $10^{-15}$，与 R1637 定理一致），而 $\mathbb E X^3$ 与 $T_3$ 严格仿射、OLS 残差 $10^{-13}$。逐行给出（$d,n,G$；$\mathbb E X^3$ 截距；斜率 $\partial\mathbb E X^3/\partial T_3$；残差；$\operatorname{Var}X$；$\kappa_3$；偏度）：@M3ROWS@。故**第一个图依赖的累积量是三阶累积量，且其图间差异被三角形数一维化**。注意朴素估计「三角形对三阶矩的直接贡献 $6(s)_3/(n)_3\approx1.53$」比实测斜率 $0.073$ 大 $20$ 倍，说明斜率是三角形、$P_4$、樱桃与不相交边的多项求和后的净结果，只有实测值可引用。$n=12$（$d=4$）处图无关部分 $\kappa_3=@KP3@$（偏度 $@SK3@$）为负——这是恒等式 $e(A)=k+e(B)$ 的硬底（$e(A)\ge k$ 恒成立）造成的左截断；图间差异则全部由 $0.0727\,T_3$ 项提供（$T_3$ 极差约 $8.0$ 对应 $\mathbb E X^3$ 极差 $0.582$）。

(iv) **意义一：$T_3$ 通道是结构必然**。既然一、二阶矩逐图相同、第一个非平凡累积量是三阶且只沿 $T_3$ 方向变动，则独立 $m$-集计数的图间涨落只能在三阶及以上出现，而三阶是 $T_3$ 的单调坐标。符号链：$T_3$ 高于均值 $\Rightarrow\kappa_3>0\Rightarrow$ 右偏 $\Rightarrow$ 左尾（$e(B)=0$ 事件）被压得更轻 $\Rightarrow X_{\mathrm{raw}}$ 与 $X_{\mathrm{pf}}$ 更小，与 R1627 实测 $\mathrm{corr}(\log X_{\mathrm{pf}},T_3)=-0.76$ 至 $-0.83$ 及 R1635 图内因果斜率 $-0.07$ 的符号一致。（该链是启发式：Edgeworth 展开在深度 $\Theta(\sqrt n)$ 处不收敛，只能作一致性解释，不能当证明。）

(v) **意义二：为什么 $T_4$ 在计数层几乎无效**。R1627 实测 $\mathrm{corr}(\log X_{\mathrm{pf}},T_4)$ 仅 $+0.16$ 至 $+0.27$，而 $T_3$ 达 $-0.76$ 至 $-0.83$；本节给出结构解释：四环只能进入四阶及以上累积量或更高阶重叠构型，而一阶矩的图依赖从三阶才开始。同理，R1628 的「计数层图间方差」不可能由二阶谱量（如 $\lambda_2$）承载，只能来自 $\kappa_3$ 的 $T_3$ 项——这与 R1630/R1631 中谱量只在过滤层强、对计数层贡献弱的现象一致（谱量重塑的是尾部而非体部）。

(vi) **(A4) 的分工表**：单集矩三块已可分离：$(a)$ 体部 $\mathbb E X$ 与 $\operatorname{Var}X$ 有闭式（R1637）；$(b)$ 首个图依赖项 $\kappa_3$ 的 $T_3$ 坐标有实测斜率（本节）；$(c)$ LD 率 $r_\infty=0.3482$ 与 $0.1280$ 是 CLT 体部率的 $1.39$ 与 $1.54$ 倍（本节）。于是硬核部分（重叠类 Laplace 与 Hessian）只需负责 $(c)$ 中的修正因子 $1.39$/$1.54$，而不必重建整个指数率——这把 §8.5「(A4) 完整二阶矩不等式」的量化目标收紧为三个可分别攻克的因子。

(vii) **可检验预言**：若 rate/高斯比随 $d$ 缓降（$1.536\to1.393$，两点线性外推给 $d=5$ 的 $1.25$），则 $d=5$ 的一阶矩指数率约 $r_\infty(5)\approx1.25\,c_5^2/2=@D5@$，且 $d=5$ 的 $\kappa_3$ 仍应仿射于其三角形数而斜率随三角形密度上升。两项外推都需 $d=5$ 的独立数值检验（本轮未做），只作待检预言。

(viii) **边界**：$(a)$ rate 用两参数 $r_\infty+a/n$ 外推（13/8 点，$d=4$ 最大残差 $@RES4@$、$d=3$ 为 $@RES3@$），外推误差约 $0.002$；$(b)$ $\mathbb E X_{\mathrm{raw}}$ 取自 R1625 池化表，far 与 hi 两批同 $n$ 差 $1\%$ 至 $2\%$，对 $n$-斜率影响 $\le0.001$；$(c)$ 第三矩仿射只在 $n=12,15$（$d=4$）与 $12,16$（$d=3$）验证（$\binom nk$ 全枚举在 $n\ge18$ 太贵）；$(d)$ $T_3$ 顶部图稀少，仿射外推有风险；$(e)$ 偏度/Edgeworth 论证是启发式。'''

LEDGER=r'''| R1638 | (A4) 一阶矩 $=$ 独立 $m$-集事件的 LD 率：外推 $r_\infty=0.3482$（$d=4$）与 $0.1280$（$d=3$），分别是 R1637 的 CLT 体部率 $c_d^2/2$ 的 $1.393$ 与 $1.536$ 倍（体部只解释 $72\%/65\%$，有效深度 $0.835\sqrt n$ 对 $0.707\sqrt n$）；$\mathbb EX$、$\mathbb EX^2$、$\operatorname{Var}X$ 逐图极差 $0$，**第三矩是第一个图依赖累积量且严格仿射于 $T_3$**（斜率 $+0.0727/+0.0719$、$+0.0273/+0.0330$，残差 $10^{-13}$）$\Longrightarrow$ R1627 的 $T_3$ 通道是结构必然；给出 $d=5$ 推测 $r_\infty\approx0.54$ | @@BT@@COMPUTATIONALLY_VERIFIED｜research/r1650_m3.py@@BT@@、@@BT@@r1651_rate.py@@BT@@ |'''

APPENDIX=r'''| R1638 | 见正文（一阶矩的 LD 率 $r_\infty$；第三矩 $\propto T_3$ 的结构定理） | @@BT@@COMPUTATIONALLY_VERIFIED｜research/r1650_m3.py@@BT@@、@@BT@@r1651_rate.py@@BT@@ |'''

APPEND=r'''（R1638 补：一阶矩 $=$ 独立 $m$-集事件的 LD 率，外推 $r_\infty=0.3482$（$d=4$）与 $0.1280$（$d=3$），为 R1637 的 CLT 体部率 $c_d^2/2$ 的 $1.393$ 与 $1.536$ 倍；$T_3$ 是第一个图依赖累积量的唯一坐标且 $\mathbb E X^3$ 严格仿射于 $T_3$（残差 $10^{-13}$）$\Longrightarrow$ 剩余硬步的密度估计只需负责补 CLT 之外的修正因子）'''

blocks=[BODY,LEDGER,APPENDIX,APPEND]
out=[]
for b in blocks:
    for k,v in TOK.items():
        b=b.replace('@%s@'%k,v)
    b=b.replace('@@BT@@',chr(96))
    b=re.sub(r'\s*\n\s*',' ',b).strip()
    assert '@' not in b, ('leftover placeholder',b[:200])
    assert '\n' not in b and '\r' not in b, 'newline in block'
    assert b.count('$')%2==0, ('odd $',b.count('$'),b[:200])
    out.append(b)
assert out[1].count('|')==4, ('ledger pipes',out[1].count('|'))
assert out[2].count('|')==4, ('appendix pipes',out[2].count('|'))
assert out[0].startswith('**R1638（'), out[0][:40]
print('lens',[len(b) for b in out],'total',sum(len(b) for b in out))
open('research/r1638_text.txt','w',encoding='utf-8').write('\n@@@\n'.join(out))
print('WROTE research/r1638_text.txt')
