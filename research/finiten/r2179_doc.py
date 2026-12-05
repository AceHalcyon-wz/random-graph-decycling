# -*- coding: utf-8 -*-
"""Single-writer atomic update of the authoritative document for R2179.

AGENT.md 0.2 five steps:
  1 append ONE R block at the end of section 6.5;
  2 replace the 0.0 status block in place;
  3 update only 10.3 GAP-42 and 10.5 queue head (queue/GAP changed);
  4 fix the superseded statements (R2175-A(i), 0.0 wording) and log D-366 in 11.2/11.3;
  5 report (lines, bytes) delta inside the R block.
Plus: adversarial review increment in 11.6; doc statistics in 12.10.
"""
import io
import os
import re
import shutil

P = os.path.join('d:/Users/15272/Desktop/AI4MATH', '随机图去环数.md')
BK = os.path.join('d:/Users/15272/Desktop/AI4MATH', 'logs', 'backups',
                  'decycling_2026-11-04_pre_R2179.md')

RBLOCK = r'''
**R2179-A（参考 profile 的精确闭式、逐层熵平衡律、2-支配一阶矩瓶颈与 2-和显式证书；PROVED 加 CONDITIONAL 加 no-go）**

(i) 闭式（PROVED，一行 Poisson 求和加 sympy 精确恒等）：$c_j(f)=jf^{j-1}(1-f)+f^j=\Pr[\mathrm{Bin}(j,f)\ge j-1]$，故 $\pi_{\rm ref}(f;\mu)=e^{-\mu q}(1+\mu q)$、$\Lambda_{\rm ref}(f;\mu)=\mu q-\log(1+\mu q)=\Lambda^{\rm cap}(\mu q)$，$q=1-f$、$\Lambda^{\rm cap}(x)=x-\log(1+x)$；$\Lambda_{\rm ref}$ 关于 $f$ 严格下降、关于 $\mu q$ 凸（二阶导 $(1+\mu q)^{-2}$），$14$ 阶截断残差 $f^{13}\mu^{14}(13f-14)/87178291200$。四组数值锚逐位复现 $\Lambda_{\rm ref}(0;2.6)=1.319066$、$\Lambda_{\rm ref}(0.5;2.6)=0.467091$（文档 $1.3191/0.4671$），且 R2176-A(iii) 的三点表由 $f^\ast(\mu)=1-x_0/\mu$、$x_0=1.28212$（$x-\log(1+x)=0.457$ 的唯一根）统一解释：$\mu=2.1/2.6/3.0$ 给 $0.3895/0.5067/0.5726$。

(ii) 逐层熵平衡（PROVED 恒等式加 CONDITIONAL 定律）：望远镜恒等式 $\sum_{k<k_{\max}}\Lambda_k=\log\binom{n}{k_{\max}}-\log N_{k_{\max}}$ 使 $(L)$ 在参考族内等价于 $\sum_k\Lambda_{\rm ref}(f_k;c\kappa_k)=H(\kappa_q)n-o(n)$；取 $\kappa=k/n$ 的 Riemann 和得 $\sum_k\Lambda^{\rm cap}(c\kappa_k)=n\big[\frac{c\kappa_q^2}{2}-\frac{(1+\mu_q)\log(1+\mu_q)-\mu_q}{c}\big]+o(n)$，$\mu_q=c\kappa_q$。故 $(L)$ 收窄为单条显式积分方程 $\int_0^{\kappa_q}\big[\Lambda^{\rm cap}(c\kappa)-\Lambda^{\rm cap}(c\kappa(1-f(\kappa)))\big]d\kappa=\Delta(c)$，$\Delta(c)=0.05887/0.03290/0.01864/0.02956/0.03573$（$c=3/4/6/8/10$）；由 $\frac{s}{1+s}$ 递增得双侧夹逼 $\int_0^{\kappa_q}\frac{(c\kappa)^2f(1-f)}{1+c\kappa(1-f)}d\kappa\le\Delta(c)\le\int_0^{\kappa_q}\frac{(c\kappa)^2f}{1+c\kappa}d\kappa$。后果：R2175-A(v)/R2176-A(iv) 的饱和过冲 $0.654n$ 系顶层常数近似，逐层精确值 $0.4543n$（$c=3$，过冲仅 $0.0589n$）；$f^\ast\approx0.507$ 系解 $\Lambda_{\rm ref}(f;\mu_q)=H(\kappa_q)/\kappa_q$ 的点态值，逐层常量解为 $0.0875$，其余 $c=4/6/8/10$ 为 $0.0410/0.0201/0.0301/0.0359$。$\kappa<1/c$ 上 $\Lambda_k=o(1)$ whp，扣除 $\int_0^{1/c}\Lambda^{\rm cap}=0.113706/c$ 后自由亏量 $\Delta_{\rm free}(6)=-3.16\times10^{-4}$，符号在锁定五位 $\theta_{RS}(6)$ 下不可判（翻转需 $\delta\theta=1.03\times10^{-4}$），不得据此立矛盾；这是 (O1) 无余量的新实例与区间算术义务。

(iii) 2-支配一阶矩的精确瓶颈（PROVED 有限 $n$ 恒等式加 no-go）：内部边与交叉边不交，故逐图条件独立给 $\mathbb E[N^{2\rm dom}_{\kappa n}]=\mathbb E[N_{\kappa n}]\,p_2(c\kappa)^{(1-\kappa)n}$、$p_2(\mu)=1-e^{-\mu}(1+\mu)$；Fraction 精确穷举 $n=4,5,6$ 五组 $(n,k,p)$ 零偏差。以 $\frac1n\log\mathbb E[N_{\kappa n}]\to A(\kappa)=H(\kappa)-\kappa\psi(c\kappa)$（$\psi=\frac\lambda2-\log\lambda-\frac1{2\lambda}$、$\lambda=c\kappa\ge1$，否则 $A=H$）得 $\sup_{\kappa\in[0,1]}\frac1n\log\mathbb E[N^{2\rm dom}_{\kappa n}]=0.4250/0.4559/0.4653/0.4510/0.4309$（$c=3/4/6/8/10$），峰位 $\kappa=0.664/0.595/0.491/0.419/0.366$ 全在 bulk，而 $\kappa_q$ 处仅 $0.2224/0.2647/0.2811/0.2612/0.2399$。故 R2173-A(iii) 的充分条件不能由 2-支配单独认证，需额外抑制 $\ge e^{-0.425n}$（$c=3$），瓶颈精确化为"pf 加 2-支配"到"全局极大"的条件概率；D-365 的乘积伪值 $e^{-0.14n}<1$ 由此修正为正确正值。与旧结论关系：把 R1744-C 的率级 no-go 精确化到 D-365 指定的合法条件独立起点，并给出生率峰位。

(iv) 证书坐标 no-go 与 2-和显式证书（PROVED 加 COMPUTATIONALLY_VERIFIED）：五类计数坐标下 $T_{\rm c}=ab+ac+bc+c^2+cn-ne$ 在 $\mathbb R^5_{\ge0}$ 上可取负（$(n,a,b,c,e)=(T,1,1,1,T)$ 给 $4+T-T^2$，$T=3$ 时为 $-2$），且唯一负单项 $ne$ 的指数 $(1,0,0,0,1)$ 是 Newton 多面体顶点，故五计数坐标环上不存在 SOS/SONC/circuit/AM–GM 型证书，任何显式有理 witness 必须带图论等式乘子。图册 $n=5$、$m\le6$ 的 $792$ 图乘 $12$ 三元组共 $9\,504$ 例零负、$\min\frac{(a+c)(b+c)}{n(e-c)}=1$（取等）；最优线性割 $e\le\lambda(n+a+b+c)$ 为 $\lambda^\ast=1$ 且仍被负见证满足，故线性割亦不足。正面：R2174-A 的 $Y$ 项类律给 $T_{\rm c}(H)=s^2Q(v)+sXB(v,Y)+X^2Q(Y)$，$s=Z_2-X_2\succeq_{\rm coeff}0$、$X=X_2\succeq_{\rm coeff}0$ 对任意远侧自动成立；取 $H_1$ 为菱形、终端 $(0,1,2)$、界面 $(2,3)$（终端在界面，R2131-A 简化失效），三枚固定多元证书 $Q(v)=x_1(1+x_1)(1+x_2+x_4)^2$、$B(v,Y)=2x_1^2x_2+2x_1^2x_4+2x_1^2+2x_1x_2^2+2x_1x_2x_4+4x_1x_2+2x_1x_4+2x_1+x_2^2+x_2$、$Q(Y)=(x_1+x_2)(1+x_1+x_2)$ 全系数 $\ge1$，故任意长路细分 $K_4$ 的整族多元 MTP 无条件成立（含 $K_4$ minor，在 SP 闭包外）；独立引擎逐项复现 $L=1..4$ 的 $27/99/319/979$ 单项全正、转移恒等式 $4/4$，单变量特化回到 $t(1+t)(1+2t)^2$、$t(8t^2+9t+3)$、$2t(2t+1)$。近侧三证书在 $1\,236$ 例（$n=5$、$m=5$ 全图乘三种界面，加 $m=6,7$ 随机）零反例，普适性 `OPEN`。与旧结论关系：符号载体与 R2019-A 的 2-和传播同源，本条给出 R2174-A 在"终端位于界面"域的首个无限族显式证书，把 R2169-A 的 $n=5$ 单点扩到全 $L$；3-连通核未动，Kahn 状态不变。

(v) 勘误（D-366）：R2175-A(i) 把 $r_k$ 同时用作可加概率（$\bar g_k=(n-k)r_k$、(iv) 的 $R_k=\log\frac{k+1}{(n-k)r_k}$）与阻塞概率（$\Lambda_k=-\log(1-r_k)$、(ii) 的 $-\log(1-r)\ge r$）；望远镜恒等式要求 $\Lambda_k=-\log\pi_k$、$\pi_k=\frac{(k+1)N_{k+1}}{(n-k)N_k}$。显式见证 $n=5$、$\pi=(0.99,0.9,0.6,0.3)$ 给 $\sum-\log\pi_k=1.8302=\log\binom54-\log N_4$，而 $\sum-\log(1-\pi_k)=8.1807$。修法：$\pi_k$ 记可加、$b_k=1-\pi_k$ 记阻塞，(ii) 以 $b_k$ 读、(iv) 以 $\pi_k$ 读，R2175-A 的 (iii)(a)(b)(v) 与全部结论不变；§0.0 的"同一 $(r_k)$ 序列"改为 $(\pi_k,b_k)$ 两序列。R2175-A 正文已就地补注。

思想迁移（本次检索查询词 "2026 AI for math explicit rational certificate coefficientwise positivity sum of squares Lean" 与 "agent 提证书 精确有理算术 Lean 守门"）：IneqAgent（arXiv:2610.20681）的受约束 SOS 加序列有理恢复、Vasc $11$ 变量不等式的整数同余 Gram 证书、Peppy（arXiv:2609.35762）的符号恒等式加系数正性守门，共同形态为"agent 提有限证书、精确算术判定"；本项目 VC-3 弧（R1918-A/R1921-A/R1929-A/R1930-A）已是该形态，(iv) 的 no-go 说明缺的不是搜索算力而是证书所在坐标环，且 (ii)(iii) 把 $(L)$ 侧靶心由未知函数收窄为一条显式积分方程加一枚 bulk 抑制率。

门：`research/finiten/r2179_entropy_balance.py`、`r2179_cert_atlas.py`、`r2179_multivariate_cert.py`、`r2179_nearside_survey.py`；JSON `decycling_results/finiten/r2179_*.json`；日志 `logs/r2179_*.log`。KILL-GATE：度数赤字、因式分类、逐项非负、加耳插入四条判死项均不命中本轮的 2-和转移证书（R1716-C 的 $Q^c$ 负区与 $t_n$ 阈值属均匀权 Rayleigh 残差，本链只用多元系数级 $s,X\succeq0$ 与 R2017-A/R2019-A 的已证传播）；库内 F28 与 §10.5 队首①②为 OPEN 条目，库外先例见上。$(L)$、$(U)$、Kahn 状态均不变。（Δ行 @@DL@@，ΔB @@DB@@）
'''

STATUS = r'''### 0.0 当前前线（唯一状态块；每轮原位更新，不另设文件）

最新 R = R2179-A。主靶：$(L)$ 的逐层熵平衡律 $\int_0^{\kappa_q}\big[\Lambda^{\rm cap}(c\kappa)-\Lambda^{\rm cap}(c\kappa(1-f(\kappa)))\big]d\kappa=\Delta(c)$（R2179-A(ii)）；$(BL)$ 仍 `BLOCKED-BY-OPEN-CONJECTURE(Kahn)` 但只属该路线。
净结论：$\pi_{\rm ref}=e^{-\mu q}(1+\mu q)$、$\Lambda_{\rm ref}=\Lambda^{\rm cap}(\mu q)$（$q=1-f$），饱和过冲由 $0.654n$ 校正为 $0.4543n$、逐层常量靶 $f^\ast=0.0875$（$c=3$），$0.507$ 为顶层点态值；2-支配一阶矩有精确恒等式且峰在 bulk（$\sup=0.4250n$，$c=3$），不能单独认证 $(L)$；五计数坐标环上证书 no-go 与含 $K_4$ minor 的无限族多元 MTP 显式证书；R2175-A(i) 定义勘误（D-366）。
已证族（可直接引用）：割点零点与同块因子化（R2128-A/R2150-A/R2166-A）、2-和精确类律（R2174-A，含 $Y$ 项）、叶剥离（R2113-A）、终端无关块（R2115-A）、单圈合成（R2125-A）、$\theta$ 显号分解（R2126-A/R2127-A）、圈族闭式（R2109-A）、VC-3 全线（R1939-A–R1949-A）、SP 全族（Erickson，R2167-A）、$K_4$ 闭式（R2170-A）、菱形四型（R2172-A）、任意长路细分 $K_4$ 的多元 MTP（R2179-A(iv)）。
机检边界：CP $42\,124$ 例、DC $22\,886$ 例、因子 $2$ 界 $140\,808$ 值级加 $6\,876$ 系数级、割点因子化 $120/120$、五图因子 $288$ 例、2-和精确核验 $24/24$、参考 profile 四组 $\mu$；$T_{\rm c}$ 系数门 $10\,504+16\,610$；$Q_3$ 全部 $56$ 三元组 $5\,577\,260$ 单项；$\Delta\succeq0$ 穷举 $n\le6$（$514\,278$ 例）与 $n=7$ $2$-连通 $m\le9$（$3\,447\,780$ 例）；R2179 新增精确有理门 $5/5$ 有限 $n$ 恒等、$9\,504$ 例五计数图册、$27/99/319/979$ 多元单项、$4/4$ 转移恒等、$1\,236$ 例近侧三证书。
下一动作：① 由双侧夹逼与 $\Delta_{\rm free}$ 的区间算术版定 $f(\kappa)$ 形状（$c=6$ 符号待定，需 $\theta_{RS}$ 外包）；② 把 bulk 抑制率 $e^{-0.425n}$（$c=3$）写成可证形态（2-支配单独不足）；③ 近侧三证书的普适性与 3-连通核；④ 弱接触 $k_{\max}=\kappa_qn+o(n/\log n)$；⑤ M2 的 $(B)$ 侧。文档统计见 §12 末。'''

REVIEW = r'''R2179 弧审稿（增量）：档次为二区骨架的方法论级增量——把主靶由"未知函数 $f(\kappa)$ 加拟合数 $0.507$"收窄为一条带显式 $\Delta(c)$ 的积分方程加双侧夹逼，给出 2-支配一阶矩的精确 bulk 瓶颈，并首次在含 $K_4$ minor 的无限族上以三枚有限有理证书闭合多元 MTP。硬伤：(a) 全部 $(L)$ 侧结论条件于 R2176-A 的参考 profile 模型，$\pi_{\rm ref}$ 不是逐图定理，闭式只消去模型内部的口径误差，不证明 $f$ 的存在性或唯一性；(b) $\Delta_{\rm free}(6)=-3.16\times10^{-4}$ 的符号依赖锁定五位 $\theta_{RS}(6)$，未做区间算术前不得作相界或矛盾使用；(c) 2-支配 no-go 只排除"单独认证"，不排除附加 $t_S\le d-2$ 后的一阶矩，$\sup$ 用退火率 $A(\kappa)$ 的分段主阶，$\lambda<1$ 侧只给 $A=H$；(d) 近侧三证书 $1\,236$ 例零反例是门不是证明，2-和传播本身已见 R2019-A，本条新增量为显式证书与全 $L$ 族，3-连通核未动；(e) D-366 的记号更动须同步手稿及引用它的 §0.0、§10.3、§10.5。升档路径：对 (a) 用 R2177-A 的 $t_S$ 判据把 $\pi_{\rm ref}$ 换成可逐图计数的树通道量；对 (b) 先给 $\theta_{RS}(6)$ 的区间外包；对 (d) 把三证书写成 $H_1$ 的删—缩归纳（沿用 R2164-A 的 DC 骨架）。净判断：$(L)$ 与 $(U)$ 仍各自 `OPEN`，P1a 未闭合，但主靶定量口径被实质校正。

'''

ERRATA_112 = r'''R2175-A(i) 的 $r_k$ 定义双义 → D-366：望远镜恒等式要求 $\pi_k=\frac{(k+1)N_{k+1}}{(n-k)N_k}$ 为可加概率、$\Lambda_k=-\log\pi_k$；记 $b_k=1-\pi_k$ 为阻塞概率后 (ii) 以 $b_k$ 读、(iv) 以 $\pi_k$ 读，全部结论不变（R2179-A(v)）。'''

ERRATA_113 = r'''D-366（R2179-A）：R2175-A 的 $r_k$ 在 $\bar g_k=(n-k)r_k$ 与 $\Lambda_k=-\log(1-r_k)$ 两处互不相容；正确坐标是 $\pi_k$（可加）与 $b_k=1-\pi_k$（阻塞），引用该轮 (ii)/(iv) 前先核对所读序列。'''

R2175_FIX = r'''【R2179-A(v) 勘误 D-366：本条 (i) 的 $r_k$ 须拆成 $\pi_k=\frac{(k+1)N_{k+1}}{(n-k)N_k}$（可加，用于 $\bar g_k=(n-k)\pi_k$ 与 (iv) 的 $R_k$）与 $b_k=1-\pi_k$（阻塞，用于 $\Lambda_k=-\log(1-b_k)$ 与 (ii) 的 $-\log(1-b)\ge b$）；(iii)(a)(b)(v) 与全部结论不变。】'''


def replace_once(s, old, new, tag):
    cnt = s.count(old)
    assert cnt == 1, 'anchor %s count=%d' % (tag, cnt)
    return s.replace(old, new, 1)


def main():
    assert os.path.exists(P)
    os.makedirs(os.path.dirname(BK), exist_ok=True)
    shutil.copy2(P, BK)
    s = io.open(P, encoding='utf-8', newline='').read()
    n0, b0 = s.count('\n'), len(s.encode('utf-8'))
    base_pipes, base_dollars = s.count('|'), s.count('$')

    # ---- step 1: append ONE R block at the end of 6.5 -------------------
    anchor = '\n\n## 7 严格上界机器'
    assert s.count(anchor) == 1, 'R anchor'
    s = s.replace(anchor, '\n' + RBLOCK.rstrip('\n') + '\n' + anchor, 1)

    # ---- step 2: replace 0.0 status block ------------------------------
    a = s.find('### 0.0 当前前线')
    b = s.find('### 0.1 对象')
    assert a > 0 and b > a, '0.0 anchor'
    head = s[a:a + s[a:b].find('\n') + 1]
    s = s[:a] + STATUS + '\n\n' + s[b:]

    # ---- step 3: 10.3 GAP-42 and 10.5 queue head -----------------------
    old42 = 'R2175-A 进一步把两条残余都写成同一序列 $r_k$ 的显式不等式（均值式绑定、顶层点态松）。'
    new42 = ('R2175-A 进一步把两条残余都写成同一序列的显式不等式（均值式绑定、顶层点态松；'
             '$r_k$ 的双义见 D-366）。R2179-A 把 profile 律收窄为带显式 $\\Delta(c)$ 的逐层积分方程'
             '加双侧夹逼，并把 2-支配一阶矩判为 bulk 侧 no-go（$\\sup=0.4250n$，$c=3$）。')
    s = replace_once(s, old42, new42, 'GAP-42')

    s = replace_once(s, '队首（2026-11-03 第十六次改写）',
                     '队首（2026-11-04 第十七次改写）', 'queue-tag')
    s = replace_once(s,
                     '饱和端 $f=0$ 给 $\\Lambda=\\mu-\\log(1+\\mu)$、$\\sum\\Lambda=0.654n$（过冲，R2175-A 已判不可能）',
                     '饱和端 $f=0$ 给 $\\Lambda=\\mu-\\log(1+\\mu)$、逐层 $\\sum\\Lambda=0.4543n$（$c=3$，过冲 $0.0589n$；$0.654n$ 系顶层常数近似，R2179-A(ii)）',
                     'queue-cap')
    s = replace_once(s,
                     '目标均值 $0.457$（$c=3$）对应 $f^\\ast=0.507$',
                     '目标均值 $0.457$ 的顶层点态解 $f=0.507$，逐层常量解 $f^\\ast=0.0875$（R2179-A(ii)）',
                     'queue-f')
    s = replace_once(s,
                     '队列：① $f(\\kappa)$ 的亏量与熵平衡律（$\\tau(A)$ 与树分量尺寸分布的联合定律）；② 2-支配加 $t_S\\le d-2$ 的顶层计数（条件独立起点）；',
                     '队列：① 由 R2179-A(ii) 的显式积分方程与双侧夹逼定 $f(\\kappa)$ 形状，$c=6$ 先做 $\\theta_{RS}$ 区间算术；② 把 bulk 抑制率 $e^{-0.425n}$（$c=3$）写成可证形态（2-支配单独不足，R2179-A(iii)）；',
                     'queue-items')

    # ---- step 4: in-place fixes + errata -------------------------------
    fix_anchor = '(vi) 与旧结论关系：GAP-42 的 profile 律在本条落成 $(r_k)$ 序列的一条均值下界'
    assert s.count(fix_anchor) == 1, 'R2175 fix anchor'
    s = s.replace(fix_anchor,
                  R2175_FIX + '\n\n(vi) 与旧结论关系：GAP-42 的 profile 律在本条落成 $(\\pi_k,b_k)$ 两条序列的一条均值下界',
                  1)
    a112 = '### 11.3 口径与实现踩坑'
    assert s.count(a112) == 1
    s = s.replace(a112, ERRATA_112 + '\n\n' + a112, 1)
    a113 = '\n\n### 11.4 错误案例（E 表）'
    assert s.count(a113) == 1
    s = s.replace(a113, '\n\n' + ERRATA_113 + a113, 1)

    # ---- adversarial review increment in 11.6 --------------------------
    a12 = '## 12 当前状态、依赖地图与下一步'
    assert s.count(a12) == 1
    s = s.replace(a12, REVIEW + a12, 1)

    # ---- step 5: delta = R-block's own size (doc convention, no circularity)
    rb = RBLOCK.strip('\n')
    dl = '+%d' % (rb.count('\n') + 1)
    db = '+%d' % len((rb + '\n').encode('utf-8'))
    assert s.count('@@DL@@') == 1 and s.count('@@DB@@') == 1
    s = s.replace('@@DL@@', dl, 1).replace('@@DB@@', db, 1)
    s = re.sub(r'本文统计：约 \d+ 行', '本文统计：约 %d 行' % s.count('\n'), s)

    # ---- integrity checks ----------------------------------------------
    assert s.count('|') == base_pipes, 'new pipe introduced'
    assert s.count('$') % 2 == 0, 'unbalanced dollars'
    assert '\r' not in s and '\t' not in s
    assert s.count('**R2179-A（') == 1
    assert s.count('最新 R = R2179-A') == 1
    assert s.count('D-366') >= 3
    io.open(P, 'w', encoding='utf-8', newline='').write(s)
    chk = io.open(P, encoding='utf-8', newline='').read()
    assert chk == s
    print('OK lines %d -> %d (%+d) | bytes %d -> %d (%+d)'
          % (n0, chk.count('\n'), chk.count('\n') - n0,
             b0, len(chk.encode('utf-8')), len(chk.encode('utf-8')) - b0))
    print('pipes=%d dollars_even=%s CR=%d TAB=%d R2179=%d'
          % (chk.count('|'), chk.count('$') % 2 == 0,
             chk.count('\r'), chk.count('\t'), chk.count('R2179')))
    print('backup ->', BK)


if __name__ == '__main__':
    main()
