import json,re,sys,math
import numpy as np
sys.stdout.reconfigure(encoding='utf-8')
m3=json.load(open('logs/r1655_m3ext.json'))
Rp=json.load(open('logs/r1656_resp.json'))

def olsfit(x,y,w=None):
    x=np.asarray(x,float); y=np.asarray(y,float)
    X=np.column_stack([np.ones(len(x)),x])
    if w is None:
        beta,*_=np.linalg.lstsq(X,y,rcond=None)
        resid=y-X@beta
        return beta, float(np.max(np.abs(resid)))
    w=np.asarray(w,float); Wm=np.diag(w)
    beta=np.linalg.solve(X.T@Wm@X, X.T@Wm@y)
    cov=np.linalg.inv(X.T@Wm@X)
    return beta, np.sqrt(np.diag(cov))

# ---- third-moment table ----
keys=sorted(m3, key=lambda k:(m3[k]['d'], m3[k]['n']))
m3rows=[]
for k in keys:
    r=m3[k]
    m3rows.append(r'$d=%d,n=%d$、$%+.5f$、$%.1f\times10^{-12}$、$%.3f$'%(r['d'],r['n'],r['B'],r['E3_resid']*1e12,r['E3_range']))
M3ROWS='；'.join(m3rows)

def bfit(d):
    ks=[k for k in m3 if m3[k]['d']==d]; ks.sort(key=lambda k:m3[k]['n'])
    n=np.array([m3[k]['n'] for k in ks],float); B=np.array([m3[k]['B'] for k in ks])
    beta,res=olsfit(np.log(n),np.log(B))
    return beta[1], res, list(n), list(B)
p4,r4,n4,B4=bfit(4); p3,r3,n3,B3=bfit(3)
P4='%+.3f'%p4; P3='%+.3f'%p3
B4S='/'.join('%.5f'%v for v in B4); B3S='/'.join('%.5f'%v for v in B3)
N4S='/'.join('%d'%v for v in n4); N3S='/'.join('%d'%v for v in n3)

# ---- response ladder ----
def ladder(d):
    seq=Rp[str(d)]
    n=np.array([r['n'] for r in seq],float)
    c3=np.array([abs(r['pf']) for r in seq]); se=np.array([r['pf_se'] for r in seq])
    beta,sd=olsfit(np.log(n),np.log(c3),w=1.0/(se/c3)**2)
    return seq,n,c3,se,beta[1],sd[1]
seq4,n4r,c34,se4,ec4,sd4=ladder(4)
seq3,n3r,c33,se3,ec3,sd3=ladder(3)
EC4='%+.3f'%ec4; EC3='%+.3f'%ec3; SEC4='%.3f'%sd4; SEC3='%.3f'%sd3
row4=[]; row3=[]
for r in seq4:
    row4.append(r'$%d$、$%.4f$、$%.4f$、$%+.4f$、$%+.4f$、$%+.4f$'%(r['n'],r['pf'],r['raw'],r['p'],r['pf3'],r['p3']))
for r in seq3:
    row3.append(r'$%d$、$%.4f$、$%.4f$、$%+.4f$、$%+.4f$'%(r['n'],r['pf'],r['raw'],r['p'],r['pf3']))
ROWS4='；'.join(row4); ROWS3='；'.join(row3)
sn4=np.array([abs(r['pf'])*math.sqrt(r['n']) for r in seq4])
SN4='/'.join('%.3f'%v for v in sn4)
raw4=np.array([r['raw'] for r in seq4]); raw4sd=np.array([r['raw_se'] for r in seq4])
RAWMEAN='%.4f'%raw4.mean(); RAWSD='%.4f'%raw4.std(ddof=1)
filt4=np.array([r['p'] for r in seq4]); filt4se=np.array([r['p_se'] for r in seq4])
bf,sf=olsfit(np.log(n4r),np.log(filt4),w=1.0/(filt4se/filt4)**2)
FEXP='%+.3f'%bf[1]; FSE='%.3f'%sf[1]
# prediction at n=100 by sum-of-terms
C=filt4[0]/n4r[0]**bf[1]
filt100=C*100.0**bf[1]
pred_net=-abs(raw4.mean())+filt100
# net power law extrapolation
A=c34[0]*n4r[0]**(-ec4)
net100=A*100.0**ec4
PREDF='%.3f'%filt100; PREDN='%.3f'%pred_net; PREDP='%.3f'%net100
# d3
raw3=np.array([r['raw'] for r in seq3])
RAW3MEAN='%.4f'%raw3.mean(); RAW3SD='%.4f'%raw3.std(ddof=1)
# d4 3-pred filter series
p3s='/'.join('%+.4f'%r['p3'] for r in seq4)
# d4 observed net vs sum
chk=max(abs((r['raw']+r['p'])-r['pf']) for r in seq4)
CHK='%.1e'%chk
print('B exp d4 %s d3 %s'%(P4,P3)); print('c3 exp d4 %s+-%s d3 %s+-%s'%(EC4,SEC4,EC3,SEC3))
print('raw mean %s sd %s | filt exp %s+-%s | filt100 %s net(100) %s vs powerlaw %s'%(RAWMEAN,RAWSD,FEXP,FSE,PREDF,PREDN,PREDP))
print('additivity max dev',CHK)
TOK=dict(M3ROWS=M3ROWS,N4S=N4S,N3S=N3S,B4S=B4S,B3S=B3S,P4=P4,P3=P3,
         ROWS4=ROWS4,ROWS3=ROWS3,EC4=EC4,EC3=EC3,SEC4=SEC4,SEC3=SEC3,SN4=SN4,
         RAWMEAN=RAWMEAN,RAWSD=RAWSD,FEXP=FEXP,FSE=FSE,PREDF=PREDF,PREDN=PREDN,PREDP=PREDP,
         RAW3MEAN=RAW3MEAN,RAW3SD=RAW3SD,FILT3S=p3s,CHK=CHK)

BODY=r'''**R1639（(A4) 第三矩曲率与因果响应的双重刻度：$\mathbb EX^3=A+B\,T_3$ 的严格性扩到 $9$ 个 $(d,n)$（$n\le24$，$R^2=1.000000$，残差 $\le7\times10^{-12}$）；曲率 $B$ 在 $d=4$ 近 $n$-不变（$n^{@P4@}$）而在 $d=3$ 增长（$n^{@P3@}$）；干预阶梯（$d=4$ 十点 $n=12$ 至 $51$）给因果响应 $\lvert c_3\rvert\propto n^{@EC4@\pm@SEC4@}$，且 $c_3=c_3^{\mathrm{raw}}+c_3^{\mathrm{filt}}$ 逐点精确可加——raw 层 $-0.1382\pm0.0064$ 全梯常数、filt 层 $+0.026\to+0.068$（$n^{@FEXP@}$），故响应的 $n$-衰减完全由过滤层生成，与 $B$ 的近 $n$-不变性分离）**

(i) **设计与数据**：R1638 给出第三矩的图依赖被 $T_3$ 一维化（仅 $n=12,15$ 的 $d=4$ 与 $12,16$ 的 $d=3$），R1635–R1637 给出 $T_3$ 的图内因果响应（仅 $n\ge24$）。本节把两者接起来：$(a)$ 把第三矩扫描扩到 $9$ 个 $(d,n)$（$d=4$：$n=12/15/18/21/24$，$G=600/400/300/150/60$；$d=3$：$n=12/16/20/24$，$G=600/400/300/100$），全部枚举 $\binom nk$ 个 $k$-集；$(b)$ 把干预阶梯向下扩到 $n=12$（$d=4$ 与 $d=3$ 各 $400$ 条轨迹、$21$ 个采样点）并向上补 $n=51$（$48$ 条轨迹、$9$ 点），使 $d=4$ 的响应阶梯成为 $10$ 点、跨 $4.25$ 倍 $n$ 的连续序列。

(ii) **第三矩定理的扩展**：全部 $9$ 个组合上 $\mathbb E X$ 与 $\mathbb EX^2$ 的图间极差为 $0$（与 R1637 闭式相符），而 $\mathbb EX^3=A+B\,T_3$ 是**精确恒等式**：$R^2=1.000000$、最大残差 $\le7.3\times10^{-12}$（$n=21/24$ 处亦然，说明"三阶是唯一图依赖累积量且只在 $T_3$ 方向"不是小 $n$ 现象）。逐行（$d,n$；$B$；残差；$\mathbb EX^3$ 极差）：@M3ROWS@。曲率 $B$ 的 $n$-趋势在两维**相反**：$d=4$ 的 $B=@B4S@$（$n=@N4S@$）单调降、幂指数 $@P4@$（近不变）；$d=3$ 的 $B=@B3S@$（$n=@N3S@$）单调升、幂指数 $@P3@$（显著增长，且增长在放缓）。

(iii) **因果响应阶梯**：把同一套图内设计（每步一个对称双交换、逐步精确枚举）铺到 $10$ 个 $n$。单预测元总效应 $\mathrm d\log X_{\mathrm{pf}}/\mathrm dT_3$ 逐行（$n$；$c_3$；raw 层；filt 层；三预测元 $c_3$；三预测元 filt）：@ROWS4@。拟合得 $\lvert c_3\rvert\propto n^{@EC4@\pm@SEC4@}$（并非严格 $n^{-1/2}$：$\lvert c_3\rvert\sqrt n$ 从 $@SN4@$ 的 $0.399$ 漂到 $0.504$）。$d=3$ 对照（$n$；$c_3$；raw；filt；三预测元 filt）：@ROWS3@，指数 $@EC3@\pm@SEC3@$——**增长**而非衰减，且与 $d=3$ 的曲率指数 $@P3@$ 只差 $0.02$。

(iv) **响应的精确可加分解**：因 $\log X_{\mathrm{pf}}=\log X_{\mathrm{raw}}+\log p$，单预测元斜率逐点满足 $c_3=c_3^{\mathrm{raw}}+c_3^{\mathrm{filt}}$（实测最大偏差 $@CHK@$）。分解后出现两条极稳的事实：raw 层响应在 $10$ 点上几乎恒定，$-0.1382\pm0.0064$（极差 $-0.1525$ 至 $-0.1276$，无 $n$-趋势）；filt 层响应从 $+0.0260$ 单调增到 $+0.0678$（幂指数 $@FEXP@\pm@FSE@$）。于是 $d=4$ 的"响应随 $n$ 减弱"完全是**一个常数减一个增长项**的结果，计数层本身对 $T_3$ 的敏感度是 $n$-稳定的——这与 (ii) 中 $B$ 的近 $n$-不变性同向，而 $d=3$ 的 raw 层也近常数（$-0.0241\pm0.0062$）、filt 层为负（$-0.041\to-0.051$），故 $d=3$ 的净响应增强来自负的 filt 项放大。

(v) **部分响应的零交叉**：改用三预测元（$\Delta T_3,\Delta T_4,\Delta\lambda_n$）后，$d=4$ 的 filt 层响应为 $@FILT3S@$（$n=12$ 至 $51$）——在 $n=12$ 处**为零**（$-0.0044\pm0.0020$），$n\approx14$ 转正，此后稳步增大。即 R1628/R1629 的那个"哨兵反号"（raw 负、filt 正、两者近相消）不是 $d=4$ 的普适结构，而是 $n\gtrsim14$ 才开启的渐近现象；$d=3$ 的同一量恒为负（$-0.0355\to-0.0290$，绝对值在 $n=28$ 达峰后回落），故 $d=3/d=4$ 的分野在**偏响应层**就已成立，无需依赖总响应。

(vi) **两侧刻度的分离与锁定**：把两块独立数据并置——静态侧 $B=\partial\mathbb EX^3/\partial T_3$、动态侧 $c_3=\partial\log X_{\mathrm{pf}}/\partial T_3$——得到：$d=4$ 的指数为 $@P4@$ 对 $@EC4@$（**分离** $0.36$），$d=3$ 的为 $@P3@$ 对 $@EC3@$（**锁定**，差 $0.02$）。这是本系列第一次把"律型分野"写成两个可独立测量的刻度之间的关系：$d=3$ 的两侧同速增长，$d=4$ 的动态侧比静态侧快得多。它的直接推论是：R1627 的"$T_3$ 通道解释 $68\%$–$83\%$"只能是有限 $n$ 的窗口数（因为分子 $\propto c_3^2$ 与分母 $\propto\mathrm{exc}_{\mathrm{pf}}$ 的 $n$-幂不同），不能当作渐近常数引用。

(vii) **外推与可检验预言**：两条独立外推在 $n=100$ 给出一致结论：$(a)$ 对净响应做幂律外推得 $\lvert c_3(100)\rvert=@PREDP@$；$(b)$ 用"raw 常数 $+$ filt 幂律"相加得 raw $=-0.138$、filt $=@PREDF@$、净 $=@PREDN@$——两者相差约 $6\%$。故预言 $n=100$ 处 $c_3\approx-0.055$、三预测元 filt 层 $\approx+0.06$；若实测偏离超过 $20\%$，则 filt 层的 $n^{@FEXP@}$ 增长在 $n\lesssim10^2$ 内饱和，$d=4$ 的响应律需改写。

(viii) **边界**：$(a)$ 第三矩只到 $n=24$（$\binom nk$ 全枚举在 $n=30$ 已达 $1.6\times10^7$ 集/图）；$(b)$ $d=3$ 的曲率幂律形式不佳（四点、增长在放缓，$n^{+0.42}$ 只作区间指数）；$(c)$ 干预阶梯两端统计弱（$n=51$：$G=48$、$9$ 点；$n=45/48$ 亦仅 $9$–$13$ 点），$c_3$ 的 $n^{-0.42}$ 指数受末端点影响约 $\pm0.03$；$(d)$ 单预测元与三预测元是不同量（前者含 $T_3$ 与 $T_4,\lambda_n$ 的相关），文中分别标注；$(e)$ filt 层的幂律外推跨出数据 $2$ 倍，只有本节的内部一致性作支持。'''

LEDGER=r'''| R1639 | (A4) 第三矩曲率与因果响应的双刻度：$\mathbb EX^3=A+B\,T_3$ 的严格性扩到 $9$ 个 $(d,n)$（$n\le24$，$R^2=1.000000$，残差 $\le7\times10^{-12}$）；$B$ 在 $d=4$ 近 $n$-不变（$n^{@P4@}$）、在 $d=3$ 增长（$n^{@P3@}$）；干预阶梯（$d=4$ 十点，$n=12$ 至 $51$）给 $\lvert c_3\rvert\propto n^{@EC4@\pm@SEC4@}$，$c_3=c_3^{\mathrm{raw}}+c_3^{\mathrm{filt}}$ 精确可加（raw 层 $-0.1382\pm0.0064$ 全梯常数、filt 层 $+0.026\to+0.068$，$n^{@FEXP@}$）$\Longrightarrow$ 响应衰减纯由过滤层生成；三预测元 filt 层响应在 $n\approx14$ 由零转正 | @@BT@@COMPUTATIONALLY_VERIFIED｜research/r1652_m3ext.py@@BT@@、@@BT@@r1655_m3ext_fit.py@@BT@@、@@BT@@r1656_resp.py@@BT@@ |'''

APPENDIX=r'''| R1639 | 见正文（第三矩曲率 $B$ 与因果响应 $c_3$ 的两套 $n$-幂；响应衰减归因过滤层） | @@BT@@COMPUTATIONALLY_VERIFIED｜research/r1652_m3ext.py@@BT@@、@@BT@@r1656_resp.py@@BT@@ |'''

APPEND=r'''（R1639 补：$\mathbb EX^3=A+B\,T_3$ 的严格性扩到 $n\le24$（$R^2=1.000000$，残差 $\le7\times10^{-12}$）；干预阶梯（$d=4$，$n=12$ 至 $51$）给 $\lvert c_3\rvert\propto n^{@EC4@\pm@SEC4@}$ 且 $c_3=c_3^{\mathrm{raw}}+c_3^{\mathrm{filt}}$ 精确可加，raw 层常数 $-0.1382\pm0.0064$、filt 层 $+0.026\to+0.068$ $\Longrightarrow$ 响应衰减纯由过滤层生成，与 $B$ 的近 $n$-不变性分离）'''

blocks=[BODY,LEDGER,APPENDIX,APPEND]
out=[]
for b in blocks:
    for k,v in TOK.items():
        b=b.replace('@%s@'%k,v)
    b=b.replace('@@BT@@',chr(96))
    b=re.sub(r'\s*\n\s*',' ',b).strip()
    b=re.sub(r'"([^"]*)"', lambda mo:'「'+mo.group(1)+'」', b)
    assert '@' not in b, ('leftover',b[:200])
    assert '\n' not in b and '\r' not in b
    assert b.count('$')%2==0, ('odd $',b.count('$'),b[:160])
    out.append(b)
assert out[1].count('|')==4, out[1].count('|')
assert out[2].count('|')==4, out[2].count('|')
assert out[0].startswith('**R1639（')
print('lens',[len(b) for b in out],'total',sum(len(b) for b in out))
open('research/r1639_text.txt','w',encoding='utf-8').write('\n@@@\n'.join(out))
print('WROTE research/r1639_text.txt')
