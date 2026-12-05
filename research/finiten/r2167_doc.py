# -*- coding: utf-8 -*-
"""Append R2167-A, rewrite §0.0, add one §11.3 caution line; report deltas."""
import io, shutil

P = 'd:/Users/15272/Desktop/AI4MATH/随机图去环数.md'
BASE = 548737
s = io.open(P, encoding='utf-8', newline='').read()
n0 = len(s.encode('utf-8')); l0 = s.count('\n')
shutil.copy2(P, 'd:/Users/15272/Desktop/AI4MATH/logs/backups/decycling_2026-11-02_pre_R2167.md')

R = r'''
R2167-A（$T_{\rm c}$ 的通用"因子 $2$"控制与系列–平行闭包；PROVED-文献加推导加门）：三项。

(i) 口径校准（PROVED）：文献（arXiv:2610.00549 的 Lemma 3.1、Cor 3.3 与引言）的 Rayleigh 残差 $R_{ef}=(\partial_eZ)(\partial_fZ)-Z\,\partial_{ef}Z$ 与本节 $T_{\rm c}$ 的精确对应取 $H=G-\{e,f\}$、$G=H+\{uv,vw\}$、均匀权重 $t$：$\partial_eZ=Z_{u\nsim v}(G-e)$、$\partial_fZ=Z_{v\nsim w}(G-f)$、$\partial_{ef}Z=Z_1(H)$。文献 Cor 3.3 即 $T_{\rm c}/Z_H^2=\mathbb P_H(\mathcal A_e)\mathbb P_H(\mathcal A_f)-\mathbb P_H(\mathcal A_{ef})$，$\mathcal A_e=\{u\nsim v\}$、$\mathcal A_{ef}=\{\text{类 }1\}$，与 R2133-A 的协方差形逐字一致。

(ii) 通用因子 $2$ 控制（PROVED-文献加推导）：文献给对一切图、一切正权重 $Z_G\,\partial_{ef}Z\le(2-\tfrac2m)\partial_eZ\,\partial_fZ$（完全对数凹/Lorentzian 多项式；一般拟阵版被 $\mathcal S_8$ 否证，故此界只依赖图结构）。均匀权重下译为逐值不等式
$$Z_G\,Z_1(H)\ \le\ \Big(2-\tfrac2m\Big)\,Z_{u\nsim v}(G-e)\,Z_{v\nsim w}(G-f).$$
由 $Z_{u\nsim v}(G-e)\le(1+t)Z_{u\nsim v}(H)$（含 $f$ 支经 $F\mapsto F-f$ 单射，删除边不增加连通性）、同类式与 $Z_G\ge Z_H$ 得显式单侧界
$$T_{\rm c}(H;t)\ \ge\ -\Big[\Big(2-\tfrac2m\Big)(1+t)^2-1\Big]\,Z_{u\nsim v}(H;t)\,Z_{v\nsim w}(H;t).$$
$t=1$ 时常数为 $7-\tfrac8m$：负部至多 $7$ 倍于好耦合。两条推论：$T_{\rm c}$ 的负部首次有通用显式相对上界；$(BL)$ 的全图内容精确等于把该因子由 $2-\tfrac2m$ 改进到 $1$（$m\to\infty$ 的极限含义为"因子 $2$ 减为 $1$"）。

(iii) 系列–平行闭包（PROVED-文献）：Kahn 猜想在系列–平行图上已证（Erickson 的 SOS，配合文献 [12,25,30]），且该 SOS 为多变量系数级，故 $G=H+\{uv,vw\}$ 为 SP 时 $T_{\rm c}(H)\succeq_{\rm coeff}0$ 无条件成立；此严格包含本项目的圈族（R2109-A）、$\theta$ 族（R2126-A/R2127-A）、仙人掌（R1985-A）与 2-和（R2131-A 的条件形）。相邻对的大 fugacity 情形另有文献覆盖（Huang；Stark 的 $K_n$ 族），故剩余定义域精确为"含 $K_4$ minor 且 $t$ 取中间值"。

门：文献恒等与因子 $2$ 界在 $140\,808$ 个（图, 相邻边对, 三元组, $t$）组合上零违例（$t\in\{1/10,1/4,1/2,3/4,1,2,3,10\}$，含 $n\le4$ 全图、$n=5$ 抽样、$K_4,W_4,C_5,C_6,K_{3,3}$,三棱柱,$\theta_{222}$ 与随机 $n\le9$）；推导出的单侧界同一组合集零违例；口径误译（把 $\partial_eZ$ 当作 $H=G-\{e,f\}$ 的量）会使该界在 $40\,464/62\,490$ 例上假失败，故 (i) 的导数口径是唯一正确口径。脚本 `research/finiten/r2167_factor2b.py`、误译对照 `r2167_factor2.py`。与旧结论关系：$T_{\rm c}$ 首次获得通用定量上界（此前只有族级证明）；$(BL)$ 残余从"一般图"收窄为"非 SP 且中间 $t$"，状态仍 `BLOCKED-BY-OPEN-CONJECTURE(Kahn)`。（@@DELTA@@）

'''

ANCHOR6 = '\n## 6 严格下界机器\n'
assert s.count(ANCHOR6) == 1
s = s.replace(ANCHOR6, R + ANCHOR6, 1)

NEW00 = '\n'.join([
 '最新 R = R2167-A。主靶：$T_{\\rm c}\\succeq0$ 的唯一剩余义务 CP（$B(z(K),z(K/(x\\sim y)))\\succeq0$）为主线；$(BL)$ 保持 `BLOCKED-BY-OPEN-CONJECTURE(Kahn)`，残余定义域收窄为"含 $K_4$ minor 且 $t$ 取中间值"。',
 '净结论：$T_{\\rm c}$ 与文献 Rayleigh 残差的口径已校准（R2167-A）；通用"因子 $2$"控制给 $T_{\\rm c}(H;t)\\ge-[(2-2/m)(1+t)^2-1]\\,Z_{u\\nsim v}(H;t)Z_{v\\nsim w}(H;t)$（$t=1$ 常数 $7-8/m$），故负部有显式相对上界，$(BL)$ 精确等于把该因子改进到 $1$；SP 图侧由 Erickson 的 SOS 闭包。',
 '已证族（可直接引用）：割点零点与同块因子化（R2128-A/R2150-A/R2166-A）、$2$-和类律（R2131-A）、叶剥离（R2113-A）、终端无关块（R2115-A）、单圈合成（R2125-A）、$\\theta$ 显号分解（R2126-A/R2127-A）、圈族闭式（R2109-A）、VC-3 全线（R1939-A–R1949-A）、SP 全族（Erickson，R2167-A）。',
 '机检边界：CP $42\\,124$ 例、DC $22\\,886$ 例、因子 $2$ 界 $140\\,808$ 例、割点因子化 $120/120$ 零违例；$T_{\\rm c}$ 系数门 $10\\,504+16\\,610$；真类标号多元门 $64+128$；$Q_3$ 全部 $56$ 三元组 $5\\,577\\,260$ 单项；$\\Delta\\succeq0$ 穷举 $n\\le6$（$514\\,278$ 例）与 $n=7$ $2$-连通 $m\\le9$（$3\\,447\\,780$ 例）。',
 '下一动作：① $(U)$ 的 F24 GAP-4 小 $n$ 判定；② 含 $K_4$ minor 的 $2$-连通核上 CP 的 $t$-中间区证书；③ $(L)$ 的 value-level 单点加硬核族（R1551-B 合规重定标）；④ $(L)$ 计数塌缩（GAP-42 的 profile 律）。文档统计见 §12 末。',
])
i0 = s.find('最新 R = ')
assert s.count('最新 R = ') == 1
j0 = s.find('下一动作：', i0)
assert s.count('下一动作：') == 1
assert 0 < j0 - i0 < 6000
j1 = s.find('\n', j0)
s = s[:i0] + NEW00 + s[j1:]

E = ('导数口径（$\\partial_eZ$ 的正确读法）：Rayleigh 残差的 $\\partial_eZ$ 等于 $Z_{u\\nsim v}(G-e)$，'
     '不是 $H=G-\\{e,f\\}$ 的类计数；误译版本会让文献因子 $2$ 界在 $40\\,464/62\\,490$ 例上假失败（R2167-A）。')
AN114 = '\n### 11.4 错误案例（E 表）\n'
assert s.count(AN114) == 1
s = s.replace(AN114, '\n' + E + '\n' + AN114, 1)

assert '\r' not in s and '\t' not in s
s = s.replace('@@DELTA@@', 'TMPDELTA')
for _ in range(3):
    n1 = len(s.encode('utf-8'))
    dB = n1 - BASE
    old = 'TMPDELTA' if 'TMPDELTA' in s else ('Δ行 $+%d$，ΔB $+%d$' % (dl0, dB0))
    dl0 = s.count('\n') - l0
    dB0 = n1 - BASE
    s = s.replace(old, 'Δ行 $+%d$，ΔB $+%d$' % (dl0, dB0))
io.open(P, 'w', encoding='utf-8', newline='\n').write(s)
n2 = len(s.encode('utf-8'))
print('bytes %+d (final %d) lines %+d pipes %d dollars_even %s' % (
    n2 - BASE, n2, s.count('\n') - l0, s.count('|'), s.count('$') % 2 == 0))
