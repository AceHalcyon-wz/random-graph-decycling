# -*- coding: utf-8 -*-
"""R2422-A 文档更新：单次原子脚本。"""
import io, os, sys, shutil, hashlib, datetime
sys.stdout.reconfigure(encoding='utf-8')
ROOT = r'D:/Users/15272/Desktop/AI4MATH'
DOC = os.path.join(ROOT, '随机图去环数.md')
IDX = os.path.join(ROOT, 'research', 'README.md')
BK = os.path.join(ROOT, 'logs', 'backups')

R_BLOCK = r'''
**R2422-A（谱—pf 跨模型税的精确 Bernstein 有限和恒等式、R2415-A(iii) 渐近缺口的精确化与 $\sigma_\infty(1)$ 闭合式；状态 `PROVED` 加 `COMPUTATIONALLY_VERIFIED` 加 `GAP`）**：T 校准为队首① 的跨模型显式有限和（arboreal 有根森林侧 $\det(I+\lambda L_G)$ 与顶点 pf 侧 $I_H$ 的同一 Bernstein 坐标），非同坐标证书加密；对象为有限简单图、$I_H(\lambda)=\sum_{k\le K}N_k\lambda^k$、$\det(I+\lambda L_G)=\sum_{k\le n}\tau_k\lambda^k$（$\tau_k$ 为 all-minors 有根森林主子式系数）、$p=\frac{\lambda}{1+\lambda}$、$Q(p)=\sum_{k\le K}N_kp^k(1-p)^{K-k}$、$\hat Q(p)=\sum_{k\le n}\tau_kp^k(1-p)^{n-k}$、$E_0=n-K$；量词为一切有限简单图与一切 $\lambda>0$（有理点精确验证）；定义域为 P1a 定义域（§0.4(d)），顶点分次 $N_k$ 与边／主子式分次 $\tau_k$ 显式声明，无 surrogate gauge、无空腔读数入链。

(i) 主恒等式（`PROVED`，全称、精确、无 $o(1)$）：由 $I_H(\lambda)=(1-p)^{-K}Q(p)$、$\det(I+\lambda L_G)=(1-p)^{-n}\hat Q(p)$ 得
$$\frac{\det(I+\lambda L_G)}{I_H(\lambda)}=(1+\lambda)^{E_0}\frac{\hat Q(p)}{Q(p)},\qquad \frac{\tilde Z_G(\lambda)}{\det(I+\lambda L_G)}=\frac{\tilde Q(p)}{(1+\lambda)^{E_0}\hat Q(p)},$$
其中 $\tilde Q(p)=(1-p)^{-K}\tilde Z_G(\lambda)$ 为 R2412-A(iii) 的 site–bond Bernstein 多项式。$Q,\hat Q,\tilde Q$ 的 Bernstein 系数依次 $N_k$、$\tau_k$、$\sum_{\vert A\vert=k}M(A)$ 全为非负整数；$(1+\lambda)^{E_0}$ 是纯 gauge 因子（R2391-A 折叠）。这把 R2366-A／R2368-A／R2369-A／R2412-A／R2415-A 的五笔税压进同一有限显号坐标，且**把 R2415-A(iii) 的渐近缺口 $\lambda^{E_0-1}\prod_{j\ge2}\mu_j/N_K$ 升级为全 $\lambda$ 精确恒等式**。

(ii) 渐近复核（`COMPUTATIONALLY_VERIFIED`）：$\lambda\to\infty$ 时 $\hat Q(p)\sim(1-p)\prod_{j\ge2}\mu_j$、$Q(p)\to N_K$，故上式 $\to\lambda^{E_0-1}\prod_{j\ge2}\mu_j/N_K$，与 R2415-A(iii) 逐项一致；在 10 个 $E_0\ge1$ 具名图上取 $\lambda=50/200/1000/5000$ 的精确 Fraction，误差随 $\lambda$ 单调下降 10/10（$K_4$ 给 $0.23799/0.05987/0.011995/0.0023998$）。

(iii) 系数级形式化 no-go（`PROVED`-反例）：把 $Q$ 由 $K$ 次升到 $n$ 次 Bernstein 基，$N^{(n)}_j=\sum_{k\le j}N_k\binom{n-K}{j-k}\ge0$；$\hat Q(p)-Q(p)$ 在该基下逐系数非负在 14 个具名图上 0/14 成立（全部存在负差）。故「以 $n$ 次 Bernstein 基逐系数比较 $\hat Q\succeq_{\rm coeff}Q$ 交付 $(U)$ 的显号证书」整族判死，与 §0.4(c) 值级／系数级分离同型；系数级非负不能作为税恒等式的证书格式。

(iv) 跨模型率级实例化（`PROVED`-解析加 `COMPUTATIONALLY_VERIFIED`）：圈族 $C_L$ 上 $N_k=\binom Lk$、$K=L$、$E_0=0$、$Q(p)\equiv1$，$\mu_j=2-2\cos(2\pi j/L)$，故
$$\frac1L\log\frac{\hat Q(1/2)}{Q(1/2)}=\frac1L\sum_{j=0}^{L-1}\log(3-2\cos\tfrac{2\pi j}{L})-\log2\ \longrightarrow\ \log\frac{3+\sqrt5}{4}=0.269276469559261586,$$
与 R2366-A(iv) 的 $\sigma_\infty(w=1)=0.269276469559$ 逐位命中，$L=3200$ 时误差 $1.72\times10^{-40}$。这给 R2366-A(iv) 根化税一个**闭合式证明**（$\int_0^{2\pi}\log(3-2\cos t)\frac{dt}{2\pi}-\log2$），并把 $\sigma_\infty$ 与 $\tilde Q/Q$ 放进同一恒等式框架；圈族上 $E_0=0$ 无 gauge，率是纯 $\hat Q$ 的。

(v) 平凡性与口径自检（`PROVED`）：(i) 是变量替换 $p=\lambda/(1+\lambda)$ 加 Bernstein 变换的定义级重排（平凡），$Q(1)=N_K$、$Q(p)>0$ 于 $[0,1]$ 属 R2412-A(i)。增量在：把渐近 $\sim$ 升级为全 $\lambda$ 精确等号；识别 $\hat Q$ 的系数为 all-minors 主子式（非无根森林 $Z^{\rm edge}$，R2000-A 口径，control 显式拒绝 $I_k$ 代 $\tau_k$）；(iii) 的系数级 no-go；(iv) 的 $\sigma_\infty$ 闭合式。$\tau_k$ 由全 $2^m$ 边子集枚举与 sympy $\det(I+wL)$ 两独立引擎对撞 14/14；(ii) 的率极限条件于 $\lambda\to\infty$ 与固定图，(iv) 的 $L\to\infty$ 是解析积分，均非 ER 率级定理；Bethe 层 $Z_B$ 未出现，$\sigma_B(\beta)$ 的 $o(n)$ 相消未闭合（`GAP`）。

(vi) 门：`research/r2422/bernstein_tax_identity.py`；JSON `decycling_results/finiten/r2422_bernstein_tax.json`；日志 `logs/r2422_stdout.log` 与 `logs/r2422_bernstein_tax.log`。sympy 5 项符号残差 0（Bernstein $\to I_H$、gauge 指数、$\hat Q(1)$ 因子、渐近形式、升次恒等式）；14 具名图乘 7 个有理 $\lambda$ 共 98 个精确 Fraction 点零残差、全 $2^n$ 子集双引擎与全 $2^m$ 边子集 all-minors 加 sympy 行列式双引擎 14/14 一致；渐近收敛 10/10；系数级 no-go 0/14；圈族闭式 $L\le3200$ 命中闭合式；判别性 control 10/10 全判别（接受主恒等式与闭合式、拒绝漏 gauge 因子、把 $E_0$ 写成 $K$、用无根森林 $I_k$ 代 $\tau_k$、$Q$ 系数有负项、$\hat Q-Q$ 逐系数非负等故意错解）。浮点只用于率级展示，不入门。

(vii) 文献与适用（思想迁移）：本次检索（查询词 = Bernstein basis total positivity determinant Laplacian all minors matrix forest theorem／Möbius function hypergraph minimal non-independent sets Euler characteristic）命中 arXiv:math/0512448v1、arXiv:0806.2797、arXiv:1906.11037 的「Bernstein 基严格全正／有理函数正性证书」格式与 Encyclopedia of Mathematics「Möbius inversion」、arXiv:1803.06664 的「$\mu(0,1)+1$ 等于 order complex 的 Euler 示性数」格式；两者只提供**证书／验证格式**，不含 $(U)$／$(L)$／P1a 结论，未核原文标 `UNVERIFIED`、不入证明链、不固化为判死依据。改进：甲，把 R2410-A 的 $\mathcal W$-Möbius 部分和 $C_j$ 识别为 crosscut／order complex 的同调不变量，用 Euler 示性数给 $C_j<0$ 的显号结构（新坐标，最高价值）；乙，把 $\tilde Q/(Z_B\text{ 基准})$ 写成显式有限和给 $\sigma_B(\beta)$ 的 $o(n)$ 相消判据；丙，在 ER 2-核配置模型上严格估 $\frac1n\log\prod_{j\ge2}\mu_j$ 与 $\frac1n\log(\hat Q/Q)$；丁，把 (iii) 的系数级 no-go 推广到一般基变换。未证 $(U)$／$(L)$／P1a。

@@DELTA@@
'''

STATE = r'''### 0.0 当前前线

最新 R = R2422-A。P1a 未达成；$(U)$、$(L)$ 均未证；$\mathcal K$ 仍 `CONDITIONAL`。

R2421-A 用共轭复根族隔离出 $N_k$ 整数性／$k\ge s_{\min}$ 高阶图依赖约束，并否证 R2408-A(iii) 退化类等价链；R2422-A 给 $\frac{\det(I+\lambda L_G)}{I_H(\lambda)}=(1+\lambda)^{E_0}\frac{\hat Q(p)}{Q(p)}$ 的精确 Bernstein 有限和恒等式，把 R2415-A(iii) 渐近缺口升级为全 $\lambda$ 精确等号。

R2422-A 还给 $\sigma_\infty(1)=\log\frac{3+\sqrt5}{4}$ 的闭合式、$n$ 次 Bernstein 基逐系数显号证书的形式化 no-go（0/14），并把 $\tilde Q,\hat Q,Q$ 三个非负整系数 Bernstein 多项式压进同一坐标。状态 `PROVED` 加 `COMPUTATIONALLY_VERIFIED` 加 `GAP`。

下一步：① 把 R2410-A 的 Möbius 部分和 $C_j$ 识别为 crosscut／order complex 的同调不变量，给 $C_j<0$ 显号结构（新坐标，最高价值）；② 把 $\tilde Q/(Z_B\text{ 基准})$ 写成显式有限和给 $\sigma_B(\beta)$ 的 $o(n)$ 相消判据；③ 在 ER 2-核上严格估 $\frac1n\log\prod_{j\ge2}\mu_j$ 与 $\frac1n\log(\hat Q/Q)$；④ 在 $n\le66$ 精确谱按 $\mu_K=1$ 剔除退化类后定标 $L$、$\binom{E_0+L}L$、$\frac1n\sum b_\ell^2$；⑤ 把 $N_k$ 整数性写成内点显号证书。
'''

GAP11 = r'''
GAP-11 十三更新（R2422-A）：R2421-A 把义务隔离为 $N_k$ 整数性／$k\ge s_{\min}$ 高阶约束；R2422-A 在跨模型侧把 R2415-A(iii) 的渐近缺口 $\lambda^{E_0-1}\prod_{j\ge2}\mu_j/N_K$ 精确化为 $\frac{\det(I+\lambda L_G)}{I_H(\lambda)}=(1+\lambda)^{E_0}\hat Q(p)/Q(p)$，其中 $Q,\hat Q$ 的 Bernstein 系数 $N_k,\tau_k$ 全非负整数、$\tau_k$ 为 all-minors 主子式系数；并证 $\hat Q-Q$ 在 $n$ 次 Bernstein 基下逐系数非负 0/14（系数级证书判死）。圈族给 $\sigma_\infty(1)=\log\frac{3+\sqrt5}{4}$ 闭合式，与 R2366-A(iv) 逐位命中。剩余义务不变（$N_k$ 整数性的内点显号证书未给），但 $\sigma_B(\beta)$ 侧新增可算对象 $\tilde Q/(Z_B\text{ 基准})$。状态 `GAP`。
'''

QUEUE = r'''当前队首（R2422-A 后）：① 把 R2410-A 的 $\mathcal W$-Möbius 部分和 $C_j$ 识别为 crosscut／order complex 的同调不变量，用 $\mu(0,1)+1=\chi$ 给 $C_j<0$ 的显号结构（新坐标，最高价值）；② 把 $\tilde Q/(Z_B\text{ 基准})$ 写成显式有限和给 $\sigma_B(\beta)$ 的 $o(n)$ 相消判据（跨模型）；③ 在 ER 2-核配置模型上严格估 $\frac1n\log\prod_{j\ge2}\mu_j$ 与 $\frac1n\log(\hat Q/Q)$，接 R2351-A 相消指数 $\ge\log c$；④ 在 $n\le66$ 精确谱按 $\mu_K=1$ 剔除退化类后定标 $L$、$\binom{E_0+L}L$、$\frac1n\sum b_\ell^2$ 与 $N_{K-1}/N_K$；⑤ 把 $N_k$ 整数性写成内点显号证书并验证其在 R2421-A 共轭族上不成立。禁止再用双分次森林计数作压缩接口、纯 Laplacian 谱率级论证、单侧 $J$／$S_-$ 界、$(C_j)$ 矩层级加纯约束族、Shearer／Scott–Sokal 零-free 域、Cauchy／Eneström–Kakeya 根界、以 $j_0=s_{\min}$ 低阶负 excursion 为 $(L)$ 主靶、纯归一化密度约束、固定深度截断、众数位置加天花板、中间层加 KK 传播、二阶 Janson／Suen、见证超图坐标内显号正和六族、全实根／Lee–Yang 型零点族（R2420-A(vi)）、低阶系数恒等式加非实零点加密度约束族（R2421-A）、$n$ 次 Bernstein 基逐系数比较 $\hat Q\succeq_{\rm coeff}Q$（R2422-A(iii)）。

'''

REVIEW = r'''
R2422 弧：自审（顶刊审稿人标准，不使用子代理）。档次：中科院二区跨模型精确恒等式加一条闭合式与一条系数级 no-go，不推进 $(U)$／$(L)$／P1a 完成；价值在把 R2415-A(iii) 的渐近缺口升级为全 $\lambda$ 精确等号、把五笔税压进同一非负整系数 Bernstein 坐标、给 $\sigma_\infty(1)$ 闭合式。硬伤：H1 平凡性（主恒等式是 $p=\lambda/(1+\lambda)$ 加 Bernstein 变换的定义级重排，$Q(1)=N_K$ 与 Bernstein 正性属 R2412-A(i)；增量只能表述为渐近 $\to$ 精确、$\tau_k$ 口径识别、系数级 no-go 与闭合式）；H2 定义域（$\tau_k$ 是 all-minors 主子式 $\det L_G[A]$ 系数，不是无根 arboreal gas $I_k$；R2000-A 口径已由 control 显式对撞；两侧分次 $K$ 与 $n$ 不同，升次公式 $\binom{n-K}{j-k}$ 已修正并 sympy 验证）；H3 率级（$\sigma_\infty(1)$ 闭合式是圈族 $L\to\infty$ 的解析积分，不是 ER 率级定理；$E_0=0$ 于圈族、无 gauge 因子，不得外推到 $E_0=\Theta(n)$ 的 ER 2-核；$\lambda=1$ 单点，$w$ 与 $\beta$ 未对接）；H4 必要非充分（$\hat Q/Q$ 的精确形式不提供 $\frac1n\log LS\le0$ 的显号证书，$(U)$ 未证；$Z_B$ 未出现，$\sigma_B$ 的 $o(n)$ 相消仍 `GAP`）；H5 口径（圈族 $Q\equiv1$ 使率纯由 $\hat Q$ 承载，与一般图 $Q(1)=N_K$ 的口径不同，不得把 $\log\frac{3+\sqrt5}{4}$ 当一般图的税）；H6 门覆盖（98 个精确点以 14 个 $n\le8$ 小图为主，双引擎含 sympy 符号行列式独立路径；判别力由 8 个故意错解与主动系数级反例承担，非全绿）；H7 statement fidelity（(i) 的第二式 $\tilde Z/\det$ 是 R2412-A(iii) 与 (i) 第一式相除的定义级推论，不是独立新定理；(iii) 的 0/14 只判死 $n$ 次 Bernstein 基逐系数比较，不排除其他基或值级证书）；H8 文献（本轮检索只提供 Bernstein 全正性格式与 Möbius–Euler 同调格式，标 `UNVERIFIED`，未入证明链、未写入判死清单）。升档路径：甲，把 $C_j$ 同调化给显号结构（最高价值，队首①）；乙，$\tilde Q/(Z_B\text{ 基准})$ 显式有限和；丙，ER 2-核上 $\frac1n\log\prod\mu_j$ 的严格率；丁，把 (iii) 的 no-go 推广到一般基变换或找值级证书。改进以通过审查为准：H1–H8 已如实标注，未把 98/98 精确点、14/14 双引擎一致或 10/10 control 判别读作 $(U)$／$(L)$ 进展；本弧实质推进是渐近 $\to$ 精确的恒等式、口径识别、系数级 no-go 与闭合式，不是 P1a 的证明。
'''

E27 = r'''
E-27 Bernstein 升次口径误用（R2422-A）：把 $K$ 次 Bernstein 多项式 $Q(p)=\sum_{k\le K}N_kp^k(1-p)^{K-k}$ 升到 $n$ 次基时，系数是 $N^{(n)}_j=\sum_{k\le j}N_k\binom{n-K}{j-k}$，不是 $\binom{K-k}{j-k}$；首版用后者给「$\hat Q-Q$ 逐系数非负 9/14」，修正后为 0/14，结论从「部分成立」翻转为「整族判死」。系数级证书必须核对升次基，否则口径伪影。
'''

IDX_ADD = r'''

### R2422-A 脚本（2026-11-15；谱—pf 跨模型税的精确 Bernstein 有限和）

- `r2422/bernstein_tax_identity.py` — 主门：$\frac{\det(I+\lambda L_G)}{I_H(\lambda)}=(1+\lambda)^{E_0}\frac{\hat Q(p)}{Q(p)}$（$p=\frac{\lambda}{1+\lambda}$），$\hat Q$ 系数为 all-minors 主子式 $\tau_k$（全 $2^m$ 边子集引擎加 sympy $\det(I+wL)$ 独立对撞）；14 具名图乘 7 个有理 $\lambda$ 共 98 精确 Fraction 点零残差；渐近 $\lambda\to\infty$ 收敛到 $\prod_{j\ge2}\mu_j/N_K$ 10/10；$n$ 次 Bernstein 升次后 $\hat Q-Q$ 逐系数非负 0/14（系数级证书判死）；圈族 $\frac1L\log(\hat Q/Q)\to\log\frac{3+\sqrt5}{4}=0.269276469559261586$ 与 R2366-A(iv) 逐位命中（$L\le3200$，误差 $1.72\times10^{-40}$）；判别性 control 10/10。JSON `finiten/r2422_bernstein_tax.json`，日志 `logs/r2422_stdout.log` 与 `logs/r2422_bernstein_tax.log`。
- 口径禁令（R2422-A，§11.6）：主恒等式属变量替换加 Bernstein 变换的定义级重排，增量在渐近 $\to$ 精确、$\tau_k$ 口径识别、系数级 no-go 与闭合式；$\tau_k$ 不是无根森林 $I_k$（R2000-A）；圈族 $E_0=0$、$Q\equiv1$，$\log\frac{3+\sqrt5}{4}$ 不得外推为一般图税；$Z_B$ 未出现，$\sigma_B$ 未闭合；未证 $(U)$／$(L)$／P1a。
'''

def main():
    os.makedirs(BK, exist_ok=True)
    raw0 = io.open(DOC, 'rb').read(); txt0 = raw0.decode('utf-8')
    stamp = datetime.datetime.now().strftime('%Y-%m-%d')
    bak = os.path.join(BK, '随机图去环数_%s_pre-R2422.md' % stamp)
    shutil.copy2(DOC, bak)
    assert io.open(bak, 'rb').read() == raw0
    assert hashlib.sha256(io.open(bak,'rb').read()).hexdigest() == hashlib.sha256(raw0).hexdigest()
    lines0, bytes0 = txt0.count('\n'), len(raw0)
    t = txt0
    a=t.index('### 0.0 当前前线'); b=t.index('### 0.1 对象与目标')
    assert t.count('### 0.0 当前前线')==1 and t.count('### 0.1 对象与目标')==1 and a<b
    t=t[:a]+STATE+'\n'+t[b:]
    anchor='### 2.5 三枚障碍与同源核'; assert t.count(anchor)==1
    t=t.replace(anchor,R_BLOCK.strip('\n')+'\n\n'+anchor,1)
    a4='### 10.4 统一障碍'; assert t.count(a4)==1
    t=t.replace(a4,GAP11.strip('\n')+'\n\n'+a4,1)
    old_head='当前队首（R2421-A 后）：'; assert t.count(old_head)==1
    t=t.replace(old_head,QUEUE.rstrip('\n')+'\n\n历史队首（R2421-A 后）：',1)
    a7='## 12 当前状态、依赖地图与下一步'; assert t.count(a7)==1
    t=t.replace(a7,REVIEW.strip('\n')+'\n\n'+a7,1)
    a6='### 11.5 工程、验证与算力'; assert t.count(a6)==1
    t=t.replace(a6,E27.strip('\n')+'\n\n'+a6,1)
    ph='@@DELTA@@'; assert t.count(ph)==1
    dl=t.count('\n')-lines0
    db_with=len(t.encode('utf-8'))-bytes0
    base=db_with-len(ph.encode('utf-8')); db=base
    for _ in range(6):
        line='$(\\Delta\\text{行},\\Delta B)$：+%d, +%d。'%(dl,db)
        dn=base+len(line.encode('utf-8'))
        if dn==db: break
        db=dn
    line='$(\\Delta\\text{行},\\Delta B)$：+%d, +%d。'%(dl,db)
    t=t.replace(ph,line,1); assert ph not in t
    enc=t.encode('utf-8')
    assert b'\r' not in enc and b'\t' not in enc and b'\x0b' not in enc
    assert not enc.startswith(b'\xef\xbb\xbf') and '|' not in t
    bad=[i+1 for i,L in enumerate(t.split('\n')) if L.count('$')%2]
    assert not bad,'unbalanced dollars %s'%bad[:10]
    assert t.count('### 0.0 当前前线')==1 and t.count('**R2422-A')==1
    tmp=DOC+'.r2422.tmp'
    with io.open(tmp,'wb') as f: f.write(enc)
    os.replace(tmp,DOC)
    itxt=io.open(IDX,'rb').read().decode('utf-8')
    assert 'R2422-A 脚本' not in itxt and itxt.count('### R2421-A 脚本')==1
    assert '|' not in IDX_ADD and all(L.count('$')%2==0 for L in IDX_ADD.split('\n'))
    itxt=itxt.rstrip('\n')+IDX_ADD
    itmp=IDX+'.r2422.tmp'
    with io.open(itmp,'wb') as f: f.write(itxt.encode('utf-8'))
    os.replace(itmp,IDX)
    raw1=io.open(DOC,'rb').read()
    print('BACKUP',bak)
    print('DOC lines %d -> %d (%+d), bytes %d -> %d (%+d)'%(
        lines0,raw1.count(b'\n'),raw1.count(b'\n')-lines0,bytes0,len(raw1),len(raw1)-bytes0))
    print('sha256',hashlib.sha256(raw1).hexdigest())
    print('pipes',raw1.count(b'|'),'CR',raw1.count(b'\r'),'TAB',raw1.count(b'\t'))
    print('REPORTED_DELTA',line)
    print('IDX lines',itxt.count('\n'),'bytes',len(itxt.encode('utf-8')))

if __name__ == '__main__': main()
