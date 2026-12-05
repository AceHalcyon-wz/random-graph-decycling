# -*- coding: utf-8 -*-
"""Five sequential atomic document updates: R2354-A .. R2358-A.

Each call is one research round in the sense of AGENT.md 0.2:
append exactly one R block, replace section 0.0 in place, add a KILL line,
replace the section 10.5 queue head, append one incremental review to 12,
report the line/byte difference. Backups are per round.
R2355-A additionally corrects R2353-A(iv) and appends an erratum to 11.2.
"""
import io
import os
import shutil

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DOC = os.path.join(BASE, '随机图去环数.md')
BAKDIR = os.path.join(BASE, 'logs', 'backups')

A00 = '### 0.0 当前前线（唯一状态块；每轮原位更新，不另设文件）'
A01 = '### 0.1 对象与目标'
A103 = '### 10.3 缺口总表（GAP）'
A12 = '## 12 当前状态、依赖地图与下一步'


# ----------------------------------------------------------------- R2354-A
R2354 = r"""
**R2354-A（$\vert U\vert=3$ 判别性符号重数证书：$P_3$ 与含圈 $K_3$ 共 $5081$ 项零负；固定族 `PROVED`，一般 $U$ `GAP`）**：
探针头：$\mathcal G=\det M_U\succeq_{\rm coeff}0$ 于 $\vert U\vert=3$（§0.0 队首①）；对象为 $\det M_U$ 的 $27$ 或 $23$ 个 $z$-系数；量词为共享与部分独立符号重数；定义域为 $\mathcal F(U)$ 森林限制（D-371）与 $U\in\lbrace P_3,K_3\rbrace$；状态 `PROOF_CANDIDATE` 由精确系数搜索判为 `PROVED`。$\mathcal P_1$ 为含圈 $U$ 的判别性证书，$\mathcal P_2$ 为双曲锥成员性的显式系数条件。
(i) 三族证书（`PROVED`）：$U=P_3$（$4$ 顶点 $3$ 边、$8$ 个森林、共享三元组 $(p,q,r)$）给 $27$ 个 $z$-系数 $1431$ 个单项零负；$U=K_3$（含圈、森林限制排除三角形、$7$ 个森林）给 $23$ 个 $z$-系数 $506$ 项零负；$K_3$ 配两组独立三元组给 $23$ 个 $z$-系数 $3144$ 项零负。三族合计 $73$ 个 $z$-系数、$5081$ 个单项，$40$ 组随机整数重数（含零退化）扰动零失败。
(ii) 判别性结论（`PROVED`）：$\det M_U\succeq_{\rm coeff}0$ 在 $\vert U\vert=3$ 的两个拓扑型（树型与含圈型）与两类符号重数参数化上成立，故 R2353-A(ii) 的 $\vert U\vert=2$ 证书不是低维偶然；此前 R2341-A(iv) 只有共享重数的有限门，R2352-A(iv) 只覆盖 $\vert U\vert=1$。$\mathcal P_2$ 未触达。
(iii) 反例猎手纪律（`OPEN`）：$\mathrm{first\_negative}$ 在三族全为 `None`；按 §3.2 不把「未找到反例」升为一般定理，$\vert U\vert\ge4$、全独立重数、一般灌木块与含圈 $U$ 的非森林子集仍 `GAP`。
适用条件：全部结论限于 $\mathcal F(U)$ 森林限制的 $2\times2$ determinant 坐标，未触及率级 $(U)$ 与 $\mathcal K$ 的一般量词。P1a 未达成。
门：`research/r2354/u3_cert.py` 与 `decycling_results/finiten/r2354_u3_cert.json`；sympy 1.14 整系数多项式、$3$ 族 $73$ 个 $z$-系数 $5081$ 项零负、$40$ 组突变零失败；基例 JSON 见 R2352/R2353。
@@DIFF@@
"""

S00_2354 = r"""### 0.0 当前前线（唯一状态块；每轮原位更新，不另设文件）

最新 R = R2354-A。P1a 未达成；$(U)$、$(L)$ 均未证；$\mathcal K$ 仍 `CONDITIONAL`。

R2353-A 在 $\vert U\vert=2$ 给出 $5710$ 项零负的无限族证书与极化归纳恒等式；R2354-A 把判别性证书推进到 $\vert U\vert=3$：$P_3$ 与含圈 $K_3$ 共 $73$ 个 $z$-系数、$5081$ 个单项在共享与部分独立符号重数上零负，$40$ 组整数重数扰动零失败。三族全正说明 $\det M_U\succeq_{\rm coeff}0$ 不依赖 $\vert U\vert\le2$ 的偶然结构，但仍是固定族陈述。

结论：determinant 坐标下 $\vert U\vert\le3$ 的符号重数族已有显式证书；一般 $U$ 的归纳载体仍缺。P1a 剩余义务为一般 $U$ 的系数级归纳与率级 $\frac1n\log\mathrm{LS}\le0$ 的带号相消证书。

下一步（§10.5 队首，R2354-A 后）：① 在任意块数森林 $F$ 上找 $\det M_F$ 的显式非负恒等式，替代逐族系数门；② 判定 $q=uv-gw$ 是否存在 Gårding 双曲锥，若否则给形式化 no-go 并勘误 R2353-A(iv)；③ 在 theta 图上写 $\mathrm{LS}$ 的有限闭式并检验相消指数 $\ge\log c$；④ 固定族判根化税相消；⑤ 边集森林到顶点集伪森林的口径转换恒等式。

文档统计：唯一权威 `随机图去环数.md`；行数与字节数以文件系统实时统计为准，不在正文自指。维护纪律见 §12.10。
"""

QUEUE_2354 = ("当前队首（2026-11-07 轮末，R2354-A 后）：① 在任意块数森林 $F$ 上找 "
              "$\\det M_F$ 的显式非负恒等式替代逐族系数门；② 判定 $q=uv-gw$ 是否存在 "
              "Gårding 双曲锥，若否则给形式化 no-go 并勘误 R2353-A(iv)；"
              "③ 在 theta 图上写 $\\mathrm{LS}$ 的有限闭式并检验相消指数 $\\ge\\log c$；"
              "④ 固定族判根化税相消；⑤ 边集森林到顶点集伪森林的口径转换恒等式。")
KILL_2354 = ("补充判死（R2354-A）：禁止把 $\\vert U\\vert=3$ 的共享或部分独立重数证书读作 "
             "$\\vert U\\vert\\ge4$、全独立重数或一般 $U$ 已证；禁止把含圈 $U=K_3$ 的森林限制读数 "
             "当作对全部子集的证书（D-371）；禁止把「三族未找到负系数」写成 P1a 进展。")
REVIEW_2354 = r"""
R2354 弧审稿结论（顶刊审稿人）：把 $\vert U\vert=2$ 的 $5710$ 项证书推进到 $\vert U\vert=3$ 的树型与含圈型、并加入部分独立重数，是可复核的无限族增量，$K_3$ 的 $3144$ 项尤其排除了「只在路径型上成立」的疑虑。硬伤三条：其一，仍是固定拓扑加固定重数参数化，量词离 $\mathcal K$ 的「全部 $U$」无限远，第七轮重复出现「有限族推进不改变 P1a 状态」；其二，R2353-A(iv) 的双曲锥说法未经检验即被沿用为队首②，属把启发式当已证前提；其三，$(U)$ 侧自 R2351-A 起无新不等式。升档路径：停止逐族加 $\vert U\vert$，改在单个森林 $F$ 上找对任意块数成立的精确非负恒等式，并先判决 $q$ 的锥结构是否合法。改进以通过本审查为准，不以 $5081$ 项门全绿为准。
"""


# ----------------------------------------------------------------- R2355-A
R2355 = r"""
**R2355-A（任意块数森林级精确正和恒等式、$q$ 无双曲锥的形式化 no-go 与逐对极化最小反例；恒等式 `PROVED`，一般 $U$ `GAP`）**：
探针头：$\mathcal G$ 为「一般 $U$ 上 $\det M_U\succeq0$ 缺一条系数级归纳载体」；发明对象为单个森林 $F$ 的 $\prod_i g_i$ 的 $2$-jet；量词为任意块数 $k$ 与任意独立符号重数 $(a_i,b_i,c_i)$；定义域 $\mathbb N[t,a_i,b_i,c_i,z]$；状态 `GAP` 由恒等式化升为 `PROVED`。$\mathcal P_1$ 为 $\det M_F$ 的显式非负展开，$\mathcal P_2$ 为 $q$ 的锥结构判定。三问：零余量（是，$\det M_F$ 无松弛余地）、无单调载体（是，R2341-A 逐对非负判死）、编码税（是，$\vert U\vert$ 门随族增大）；三症状齐备故不收紧 $\mathcal G$ 而换对象。逐字替换：把「$U$ 的交叉引理」逐字换成「$\prod_i g_i$ 的一阶与二阶导数」。对象源 $\geq5$：块星多项式、$2\times2$ 极化、Gram 分解、删—缩、矩阵—森林定理；$\geq3$ 族为 $k=1,2,3$ 全符号、$k=4,5$ 整系数、$2\times2$ 实矩阵；最不像两族为 $k=6$ 整系数块与反对称 $2\times2$ 矩阵。L1 定义域合法（分母由无分母 $P_i$ 消去）；L2 量词合法（$k$ 任意靠极化代数而非枚举）；L3 状态合法（符号残差 $0$ 加纸面推导，不靠数值）。
(i) 任意块数正和恒等式（`PROVED`）：$\det M_F=\sum_i\det M_i\,P_i^2+2\sum_{i<j}\gamma_i\gamma_jP_iP_j$，其中 $P_i=\prod_{h\ne i}g_h$、$\det M_i=a_ic_it^2(1+a_it)(1+c_it)$、$\gamma_i=a_ic_it^2$；证法为 $u_iv_j+u_jv_i-\mathrm{cross}_{ij}=2\gamma_i\gamma_j$ 与 $P_iP_j=g_ig_jP_{ij}^2$，即 $q$ 在 $2$-jet 上的精确相消。右端全正，故 $\det M_F\succeq_{\rm coeff}0$ 对**全部森林**成立，这是 §10.4 要求的内点恒等式（有限 $t$、$\lambda=0$、非顶壳）。门：sympy 1.14 对 $k=1,2,3$ 全符号独立重数给残差 $0$ 与 $4/90/1498$ 单项零负，$k=4,5$ 精确整数 $8/8$、最小系数 $0$，二项与三项极化恒等式残差 $0$。
(ii) 双曲锥形式化 no-go（`PROVED`，撤回 R2353-A(iv) 术语）：$q(u,v,g,w)=uv-gw$ 的 Gram 矩阵特征值为 $\lbrace\frac12,\frac12,-\frac12,-\frac12\rbrace$，签名 $(2,2)$；二次双曲多项式必须签名 $(1,N-1)$，故**任何方向 $e$ 都不使 $q$ 双曲、不存在 Gårding 双曲锥**，$\lbrace q\ge0,u+v\ge0\rbrace$ 非凸。显式整反例 $A=\begin{pmatrix}0&2\\-1&0\end{pmatrix}$、$B=\begin{pmatrix}0&-1\\2&0\end{pmatrix}$ 满足 $\det A=\det B=2$、$\det(A+sI)=s^2+2>0$ 对 $s>0$，却给 $\det(A+B)=-1$、$\mathrm{tr}(\mathrm{adj}A\,B)=-5$，且 $\frac14\mathrm{tr}^2-\det A\det B=\frac94>0$ 说明 Minkowski 型不等式只定绝对值、不定符号。对称子空间 $ad-b^2$ 签名 $(1,2)$ 才真双曲，故 $(\mathcal G-\mathcal W)^2/4$ 是离开对称子空间的税，不是可归纳的锥成员性；§11.2 同步勘误。
(iii) 逐对极化 no-go（`PROVED`）：$7$ 图 $\times3$ 组整数重数共 $9087$ 个森林对上，$T(F,F')=\mathrm{tr}(\mathrm{adj}M_FM_{F'})$ 仅 $3$ 对含负 $t$-系数（全在 $K_3$ 同一族），最小见证 $T=-12t^2(t+1)(3t+1)(t^2-3t-1)$ 在 $t^6$ 给 $-36$；但 $21$ 例 $\det M_U$ 的 $(t,z)$ 系数与全部 $[z_e^1]$ 系数仍零负。故归纳不能逐对走，必须按 $z$-单项分组。
适用条件：(i) 为纯基类环上的定理；(ii)(iii) 为值级与系数级机制定标；未给 $\frac1n\log\mathrm{LS}\le0$ 的新不等式，$\mathcal K$ 仍 `CONDITIONAL`，P1a 未达成。
门：`research/r2355/block_det_identity.py`、`hyperbolicity_nogo.py`、`pair_polarization.py` 与三个同名落盘 JSON；$15$ 个恒等式门、精确有理签名 $(2,2)$、$9087$ 对中 $3$ 个负对、$21$ 例 $\det$ 系数零负。
@@DIFF@@
"""

S00_2355 = r"""### 0.0 当前前线（唯一状态块；每轮原位更新，不另设文件）

最新 R = R2355-A。P1a 未达成；$(U)$、$(L)$ 均未证；$\mathcal K$ 仍 `CONDITIONAL`。

R2355-A 把逐族系数门升级为一般恒等式：任意块数、任意独立符号重数下 $\det M_F=\sum_i\det M_iP_i^2+2\sum_{i<j}\gamma_i\gamma_jP_iP_j$ 且 $\det M_i=a_ic_it^2(1+a_it)(1+c_it)$，右端全正；这是 §10.4 要求的内点恒等式。同时证 $q=uv-gw$ 在 $\mathbb R^4$ 签名 $(2,2)$，不存在 Gårding 双曲锥，R2353-A(iv) 的锥成员性术语撤回，显式整反例给 $\mathrm{tr}(\mathrm{adj}A\,B)=-5$。

结论：单森林基例 $\det M_F\succeq_{\rm coeff}0$ 已成定理，缺口移到森林对之间的极化；$9087$ 对中 $3$ 对含负 $t$-系数，逐对非负正式判死，但 $21$ 例 $\det M_U$ 与全部 $[z_e^1]$ 系数仍零负。

下一步（§10.5 队首，R2355-A 后）：① 把 $\det M_F=X_F^2+Y_F$ 的平方根推广为 $X_U$ 并判定 $R_U=\det M_U-X_U^2\succeq_{\rm coeff}0$；② 在 $\vert U\vert\ge4$ 的符号重数族上验证 $z$-系数；③ 在 theta 图上写 $\mathrm{LS}$ 的有限闭式并检验相消指数 $\ge\log c$；④ 固定族判根化税相消；⑤ 边集森林到顶点集伪森林的口径转换恒等式。

文档统计：唯一权威 `随机图去环数.md`；行数与字节数以文件系统实时统计为准，不在正文自指。维护纪律见 §12.10。
"""

QUEUE_2355 = ("当前队首（2026-11-07 轮末，R2355-A 后）：① 把 $\\det M_F=X_F^2+Y_F$ 的平方根推广为 "
              "$X_U=\\sum_Fz^FX_F$ 并判定 $R_U=\\det M_U-X_U^2\\succeq_{\\rm coeff}0$；"
              "② 在 $\\vert U\\vert\\ge4$ 的符号重数族上验证 $z$-系数并按 $z$-单项纤维解释负对；"
              "③ 在 theta 图上写 $\\mathrm{LS}$ 的有限闭式并检验相消指数 $\\ge\\log c$；"
              "④ 固定族判根化税相消；⑤ 边集森林到顶点集伪森林的口径转换恒等式。")
KILL_2355 = ("补充判死（R2355-A）：禁止用 Gårding 双曲锥成员性、Minkowski 判别式或 "
             "$\\lbrace q\\ge0,u+v\\ge0\\rbrace$ 的凸性作归纳（$q$ 签名 $(2,2)$、候选锥非凸、"
             "显式整反例 $\\mathrm{tr}(\\mathrm{adj}A\\,B)=-5$）；禁止把 $T(F,F')\\succeq_{\\rm coeff}0$ "
             "当归纳步骤（$K_3$ 最小反例 $-36t^6$）；禁止把单森林恒等式读作一般 $U$ 已证。")
ERRATUM_2355 = ("勘误（R2355-A(ii)）：R2353-A(iv) 与旧 §0.0 的「$A,B$ 同属 $q$ 的双曲锥 "
                "$\\bar\\Gamma$ 时 Gårding 方向导数给极化非负」作废；$q=uv-gw$ 的 Gram 签名是 $(2,2)$，"
                "任何方向都不双曲、候选锥非凸（显式整反例 $\\det A=\\det B=2$、$\\det(A+B)=-1$、"
                "$\\mathrm{tr}(\\mathrm{adj}A\\,B)=-5$）；正确陈述为只有对称子空间 $ad-b^2$ 的签名 $(1,2)$ "
                "真双曲，$(\\mathcal G-\\mathcal W)^2/4$ 是离开该子空间的税。")
REVIEW_2355 = r"""
R2355 弧审稿结论（顶刊审稿人）：任意块数森林的精确正和恒等式是本课题少见的内点恒等式，且把 R2353-A(iv) 含混的锥语言纠正为签名 $(2,2)$ 的形式化 no-go 并附整反例，属于诚实的自我纠错；$9087$ 对上逐对判死、$21$ 例分组仍全绿，把瓶颈从基例精确移到纤维相消。硬伤三条：其一，(i) 只覆盖单个森林 $F$，而 $\det M_U$ 是森林之和，恒等式对和式不封闭，故对 P1a 仍无直接杠杆；其二，(iii) 的 $21$ 例是有限整数重数，不能替代符号重数的一般陈述；其三，$(U)$ 侧连续七轮只有机制定标。升档路径：把 $X_F$ 组装成全局 $X_U$，判定 $\det M_U-X_U^2$ 的系数级正性并给出纤维恒等式；若失败则立即记录最小反例。改进以通过本审查为准，不以 $1498$ 项恒等式门为准。
"""


# ----------------------------------------------------------------- R2356-A
R2356 = r"""
**R2356-A（平方加正和 SOS 升级、$z$-单项纤维精确相消与 $\vert U\vert=4,5,6$ 符号重数 $95\,444$ 项证书；SOS `PROVED`，一般 $U$ `GAP`）**：
探针头：$\mathcal G$ 为 R2355-A(i) 的正和式缺平方根结构；发明对象为 $X_F=\sum_i\gamma_iP_i$；量词为任意块数 $k$ 与任意独立重数；定义域 $\mathbb N[t,a_i,b_i,c_i]$；状态 `PROOF_CANDIDATE` 升为 `PROVED`。$\mathcal P_1$ 为全局平方根 $X_U$，$\mathcal P_2$ 为 $\mathrm{Fib}(m)=\lbrace(F,F'):z^Fz^{F'}=z^m\rbrace$ 上的分组恒等式。
(i) 显式 SOS（`PROVED`）：$\det M_F=X_F^2+Y_F$，$X_F=\sum_i\gamma_iP_i$、$Y_F=\sum_i\gamma_i\big(1+(a_i+c_i)t\big)P_i^2$；由 $\det M_i=\gamma_i^2+\gamma_i(1+(a_i+c_i)t)$ 与 $2\sum_{i<j}r_ir_j=(\sum_ir_i)^2-\sum_ir_i^2$（$r_i=\gamma_i/g_i$）得，全式无分母。门：sympy 1.14 对 $k=1,2,3$ 全符号与 $k=4,5,6$ 精确整数共 $12$ 例，残差 $0$ 且 $X_F,Y_F$ 零负系数。
(ii) 纤维相消（`COMPUTATIONALLY_VERIFIED`）：$[z^m]\det M_U=\sum_{(F,F')\in\mathrm{Fib}(m)}(u_Fv_{F'}-g_Fw_{F'})$；$K_3$ 的 $7$ 个森林给 $8$ 个含负对项的纤维，但全部纤维和系数级非负，直接展开与有序对求和两独立引擎逐纤维残差 $0$。故负项不是噪声，是同一 $z$-单项内的精确高阶相消。
(iii) $\vert U\vert=4,5,6$ 符号证书（`PROVED`）：$P_4,C_4,K_{1,3},C_5,\mathrm{paw},K_4$ 取共享三元组 $(p,q,r)$，$C_4,\mathrm{paw}$ 另取两组独立三元组；$8$ 族共 $95\,444$ 个 $(t,z,\text{重数})$ 单项零负，其中 $K_4$ 有 $38$ 个森林、$383$ 个 $z$-系数、$8463$ 项，$C_4$ 与 $\mathrm{paw}$ 的六符号族分别 $28\,362$ 与 $31\,884$ 项。与 R2354-A 合计 $100\,525$ 项。
适用条件：(iii) 为固定拓扑加符号重数参数化的无限族；(ii) 为有限精确门；(i) 为任意森林定理。三者均不覆盖一般 $U$ 的全部量词，亦未给 $\frac1n\log\mathrm{LS}\le0$ 证书，$\mathcal K$ 仍 `CONDITIONAL`，P1a 未达成。
门：`research/r2356/sos_identity.py`、`fiber_cancellation.py` 与两个落盘 JSON；$12$ 个 SOS 残差 $0$、$8$ 个纤维两引擎一致、$8$ 族 $95\,444$ 项零负。
@@DIFF@@
"""

S00_2356 = r"""### 0.0 当前前线（唯一状态块；每轮原位更新，不另设文件）

最新 R = R2356-A。P1a 未达成；$(U)$、$(L)$ 均未证；$\mathcal K$ 仍 `CONDITIONAL`。

R2356-A 把 R2355-A(i) 升级为显式平方加正和 $\det M_F=X_F^2+Y_F$（$12$ 例残差 $0$），把证书推进到 $\vert U\vert=4,5,6$：$8$ 族 $95\,444$ 个单项零负，含 $K_4$ 的 $383$ 个 $z$-系数与六符号重数族；并在 $z$-单项纤维 $\mathrm{Fib}(m)$ 上验证 $8$ 个含负对的纤维和仍全正、两独立引擎残差 $0$。

结论：负项只在森林对层面出现、在同一 $z$-单项的纤维内精确相消；§10.4 的「高阶相消」现定标到可计算的纤维对象，$\vert U\vert\le6$ 的符号重数族全部通过。

下一步（§10.5 队首，R2356-A 后）：① 发明全局对象 $X_U=\sum_Fz^FX_F$ 与 $R_U=\det M_U-X_U^2$，判定 $R_U\succeq_{\rm coeff}0$ 并给逐对判别；② 若逐对失败则把归纳压成删—缩不变量 $S(A,B)$；③ 在 theta 图上写 $\mathrm{LS}$ 的有限闭式并检验相消指数 $\ge\log c$；④ 固定族判根化税相消；⑤ 边集森林到顶点集伪森林的口径转换恒等式。

文档统计：唯一权威 `随机图去环数.md`；行数与字节数以文件系统实时统计为准，不在正文自指。维护纪律见 §12.10。
"""

QUEUE_2356 = ("当前队首（2026-11-07 轮末，R2356-A 后）：① 发明全局对象 $X_U=\\sum_Fz^FX_F$ 与 "
              "$R_U=\\det M_U-X_U^2$，判定 $R_U\\succeq_{\\rm coeff}0$ 并给逐对判别；"
              "② 若逐对失败则把归纳压成删—缩不变量 $S(A,B)=T(A,B)-2X_AX_B$；"
              "③ 在 theta 图上写 $\\mathrm{LS}$ 的有限闭式并检验相消指数 $\\ge\\log c$；"
              "④ 固定族判根化税相消；⑤ 边集森林到顶点集伪森林的口径转换恒等式。")
KILL_2356 = ("补充判死（R2356-A）：禁止把 $\\vert U\\vert\\le6$ 的 $100\\,525$ 项符号证书读作一般 $U$ 已证；"
             "禁止把纤维两引擎一致当作纤维正性的证明（只是精确门）；"
             "禁止把 $\\det M_F=X_F^2+Y_F$ 直接对 $F$ 求和当作 $\\det M_U$ 的 SOS（和式不封闭）。")
REVIEW_2356 = r"""
R2356 弧审稿结论（顶刊审稿人）：$X_F^2+Y_F$ 是对 R2355-A(i) 的实质加强，平方结构为后续组装提供明确对象；$K_4$ 与六符号重数的 $95\,444$ 项把符号证书推到此前未触的规模，纤维两引擎对撞也给「负对被精确抵消」提供了可复核算据。硬伤三条：其一，(iii) 仍是有限拓扑列表，且 $K_4$ 只用共享三元组，全独立重数未覆盖；其二，(ii) 的纤维门只在单个 $K_3$ 整数实例上做，未推广到一般图，不能称纤维定理；其三，把 $X_F$ 直接求和得 $X_U$ 的合法性未证，$\det M_U-X_U^2$ 仍可能是坐标改写。升档路径：立即检验全局余项的逐对与分组符号，若逐对大面积失败，须给出比纤维更粗的单个归纳量。改进以通过本审查为准，不以 $95\,444$ 项门全绿为准。
"""


# ----------------------------------------------------------------- R2357-A
R2357 = r"""
**R2357-A（全局平方根对象 $X_U$、余项 $R_U$ 与逐对 $D$ 门的系统性失败；分组余项 `COMPUTATIONALLY_VERIFIED`，一般定理 `GAP`）**：
探针头：$\mathcal G$ 为「$\det M_U\succeq_{\rm coeff}0$ 缺一条对所有 $U$ 成立的载体」；发明对象 $X_U=\sum_Fz^FX_F$ 与 $R_U=\det M_U-X_U^2$；量词为 $7$ 个拓扑 $\times3$ 组整数重数的全部森林对；定义域 $\mathbb N[t,z_e]$；状态 `PROOF_CANDIDATE` 由反例猎手判为逐对 `FALSE`、分组 `COMPUTATIONALLY_VERIFIED`。$\mathcal P_1$ 为 $D(F,F')\succeq0$ 的逐对门，$\mathcal P_2$ 为 $R_U\succeq0$ 的分组门。三问：零余量（是）、无单调载体（是，R2355-A(iii)）、编码税（是）；逐字替换：把「森林对」逐字换成「$z$-单项的纤维」。对象源 $\geq5$：$X_F$、$Y_F$、$T(F,F')$、$D(F,F')$、$R_U$；$\geq3$ 族为 $P_3,K_3,C_4$、$\mathrm{diamond},K_4,K_{2,3}$、$C_5$；最不像两族为 $K_{2,3}$ 的 $54$ 森林与 $P_3$ 的 $8$ 森林。L1/L2/L3：定义域为整系数多项式环、量词为枚举故只报 `COMPUTATIONALLY_VERIFIED`、状态不升定理。
(i) 全局恒等式（`PROVED`）：$R_U=\sum_Fz^{2F}Y_F+\sum_{F<F'}z^{F+F'}D(F,F')$，$D=T(F,F')-2X_FX_{F'}$；两独立引擎（直接展开 $\det M_U-X_U^2$ 与逐对求和）在 $21$ 例上残差 $0$。
(ii) 逐对门系统失败（`FALSE`）：$9087$ 个森林对中 $2448$ 对 $D$ 含负 $t$-系数，最小见证 $D=-3t^2(2t+1)^2(27t^4-346t^3-237t^2-62t-6)$（$P_3$ 第一组重数），$K_{2,3}$ 单族达 $464$ 个负对；故 $X_U^2$ 不是 $\det M_U$ 的逐对可分解平方。
(iii) 分组余项全正（`COMPUTATIONALLY_VERIFIED`）：$7$ 图 $\times3$ 组重数共 $21$ 例，$R_U$ 在 $(t,z)$ 上系数零负；负 $D$ 项的 $t$-次数集中在最高层，由同纤维的 $Y_F$ 与其余 $D$ 精确抵消，是 R2356-A(ii) 在更大图上的复现。
适用条件：(iii) 为有限整数重数门；逐对失败不等于分组失败，但分组仍无纸面证明；$\det M_U$ 到 $\mathcal K$ 与率级 $(U)$ 的接口未形式化，P1a 未达成。
门：`research/r2357/global_sos.py` 与 `decycling_results/finiten/r2357_global_sos.json`；$21$ 例两引擎残差 $0$、$9087$ 对中 $2448$ 个负 $D$、$21$ 例 $R_U$ 系数零负。
@@DIFF@@
"""

S00_2357 = r"""### 0.0 当前前线（唯一状态块；每轮原位更新，不另设文件）

最新 R = R2357-A。P1a 未达成；$(U)$、$(L)$ 均未证；$\mathcal K$ 仍 `CONDITIONAL`。

R2357-A 组装全局对象 $X_U=\sum_Fz^FX_F$ 与 $R_U=\det M_U-X_U^2$，给出精确分解 $R_U=\sum_Fz^{2F}Y_F+\sum_{F<F'}z^{F+F'}D(F,F')$。反例猎手给 $9087$ 对中 $2448$ 对 $D$ 含负 $t$-系数（最小 $-3t^2(2t+1)^2(27t^4-346t^3-237t^2-62t-6)$），但 $21$ 例 $R_U$ 的 $(t,z)$ 系数全部零负，两引擎残差 $0$。

结论：逐对 SOS 判死、分组余项存活，负项全部落在同一 $z$-单项的纤维内被精确抵消；下一步必须找比森林对更粗、可归纳的单个量。

下一步（§10.5 队首，R2357-A 后）：① 用删—缩 $M_U=A+z_eB$ 把 $R_U$ 写成 $R_A+z_eS+z_e^2R_B$，判定单个 $S(A,B)\succeq_{\rm coeff}0$；② 对 $S$ 做全符号重数因式分解；③ 在 theta 图上写 $\mathrm{LS}$ 的有限闭式并检验相消指数 $\ge\log c$；④ 固定族判根化税相消；⑤ 边集森林到顶点集伪森林的口径转换恒等式。

文档统计：唯一权威 `随机图去环数.md`；行数与字节数以文件系统实时统计为准，不在正文自指。维护纪律见 §12.10。
"""

QUEUE_2357 = ("当前队首（2026-11-07 轮末，R2357-A 后）：① 用删—缩 $M_U=A+z_eB$ 把 $R_U$ 写成 "
              "$R_A+z_eS+z_e^2R_B$，判定单个 $S(A,B)=T(A,B)-2X_AX_B\\succeq_{\\rm coeff}0$；"
              "② 对 $S$ 做全符号重数因式分解；③ 在 theta 图上写 $\\mathrm{LS}$ 的有限闭式并检验相消指数 "
              "$\\ge\\log c$；④ 固定族判根化税相消；⑤ 边集森林到顶点集伪森林的口径转换恒等式。")
KILL_2357 = ("补充判死（R2357-A）：禁止用逐对 $D(F,F')\\succeq_{\\rm coeff}0$ 作全局 SOS 归纳"
             "（$2448/9087$ 负对）；禁止把 $21$ 例 $R_U$ 全绿读作 $R_U\\succeq0$ 的定理；"
             "禁止把 $X_U^2$ 当 $\\det M_U$ 的可分解平方。")
REVIEW_2357 = r"""
R2357 弧审稿结论（顶刊审稿人）：把 $X_F$ 组装成 $X_U$ 并同时报告「逐对门大面积失败」与「分组余项全绿」，是反例猎手纪律的正确使用，避免了一次潜在的虚假证明；两引擎恒等式对撞也扎实。硬伤三条：其一，全局 SOS 的正面结论只是 $21$ 例整数重数的计算门，与 R2356-A 的批评同类，规模变大不变量词；其二，作者明知 $R_U$ 的归纳需要单条不等式，却未在本弧给出，仍停在「下一步」；其三，$(U)$ 侧九轮无新不等式，P1a 状态无变化。升档路径：必须把 $R_U$ 的归纳压成一条可证的删—缩陈述并给出符号因式分解，否则应正式记录该 SOS 路线为等价改写。改进以通过本审查为准，不以 $21$ 例全绿为准。
"""


# ----------------------------------------------------------------- R2358-A
R2358 = r"""
**R2358-A（删—缩归纳不变量 $S(A,B)$：$96$ 个整数 $(U,e)$ 与 $17$ 个符号 $(U,e)$ 零负；恒等式 `PROVED`，一般 $S\succeq0$ `GAP`）**：
探针头：$\mathcal G$ 为「$\det M_U\succeq_{\rm coeff}0$ 对全部 $U$ 缺可归纳载体」；发明对象为删—缩不变量 $S(A,B)=T(A,B)-2X_AX_B$；量词为 $7$ 个拓扑的全部边 $e$ 与 $3$ 组整数重数，加 $4$ 个拓扑的共享符号重数；定义域 $\mathbb N[t,z_e,a_v,b_v,c_v]$；状态 `PROOF_CANDIDATE` 判为恒等式 `PROVED`、一般不等式 `GAP`。$\mathcal P_1$ 为 $R_U=R_A+z_eS+z_e^2R_B$，$\mathcal P_2$ 为 $S$ 的显式正和因式分解。三问齐备（零余量、无单调载体、编码税）；逐字替换：把「$z$-单项纤维」逐字换成「删—缩边 $e$ 的一次系数」。对象源 $\geq5$：$M_U$、$X_U$、$R_U$、$T(A,B)$、$S(A,B)$；$\geq3$ 族为单边 $E_1$、$P_2$、$K_3$、$C_4$、$\mathrm{diamond},K_4,C_5,K_{2,3}$；最不像两族为 $K_{2,3}$ 的 $6$ 条边与 $E_1$ 的 $6$ 个独立符号重数。L1 恒等式在整系数多项式环、无分母；L2 $S$ 的正性量词只报 `COMPUTATIONALLY_VERIFIED`，不升定理；L3 状态不把门当证明。
(i) 归纳恒等式（`PROVED`）：由 $M_U=A+z_eB$、$X_U=X_A+z_eX_B$ 与 $2\times2$ 极化得 $R_U=R_A+z_eS(A,B)+z_e^2R_B$，其中 $A=M_{U-e}$、$B=M_{U/e}$、$R_V=\det M_V-X_V^2$。两独立引擎（全展开与逐边重组）在 $96$ 个 $(U,e)$ 上残差 $0$。
(ii) 单条不等式门（`COMPUTATIONALLY_VERIFIED`）：$P_3,K_3,C_4,\mathrm{diamond},K_4,C_5,K_{2,3}$ 各 $3$ 组整数重数、全部边共 $96$ 个 $(U,e)$，$S$ 与 $R_U$ 的 $(t,z)$ 系数零负；另有 $P_3,K_3,C_4,\mathrm{diamond}$ 的 $17$ 个 $(U,e)$ 在共享三元组 $(p,q,r)$ 上零负（单项数 $342/105/648/1142$）。最小情形因式分解：单边 $E_1$ 在六个独立符号重数下 $S=t^2P$ 且 $P$ 有 $41$ 个全正单项、最小系数 $1$；$K_3$ 共享重数给 $S=2prt^2P'$，$P'$ 全正；$R_A,R_B$ 同型，$R_B=\gamma_B(1+(a+c)t)$。
(iii) 缺口精确化（`GAP`）：若 $S(A,B)\succeq_{\rm coeff}0$ 对一般 $(U,e)$ 成立，则由 (i) 归纳得 $\det M_U=X_U^2+R_U\succeq_{\rm coeff}0$ 对全部 $U$ 成立，从而给出 determinant 坐标下 $\mathrm{Cross}(U,e)\succeq0$ 的一般定理。但 $S\succeq0$ 目前只有精确证书、无纸面证明；且 determinant 坐标到 Kahn $k=2$ 与率级 $(U)$ 的口径转换（§10.5 队首⑤）仍未形式化，故 $\mathcal K$ 仍 `CONDITIONAL`，P1a 未达成。
(iv) 下一条（`HEURISTIC`）：把 $S$ 写成 $2$-jet 行列式的 Cauchy–Binet 平方和（$\det(D+\varepsilon B+\delta C)$ 的 Plücker 关系），或给形式化 no-go；$(U)$ 侧 $\mathrm{LS}$ 的相消指数 $\ge\log c$ 仍无显号证书。
门：`research/r2358/dc_sos_invariant.py`、`s_factor.py` 与两个落盘 JSON；$96$ 例两引擎残差 $0$、$96$ 例 $S$ 与 $R_U$ 零负、$17$ 例符号重数零负、$6$ 个最小情形精确因式分解全正。
@@DIFF@@
"""

S00_2358 = r"""### 0.0 当前前线（唯一状态块；每轮原位更新，不另设文件）

最新 R = R2358-A。P1a 未达成；$(U)$、$(L)$ 均未证；$\mathcal K$ 仍 `CONDITIONAL`。

R2358-A 把 R2357-A 的纤维缺口压成单条删—缩归纳命题：$M_U=A+z_eB$、$X_U=X_A+z_eX_B$ 给 $R_U=R_A+z_eS+z_e^2R_B$，$S=T(A,B)-2X_AX_B$；$96$ 个整数 $(U,e)$ 与 $17$ 个符号重数 $(U,e)$ 上 $S$ 与 $R_U$ 系数零负，两引擎残差 $0$；最小情形 $S=t^2P$ 或 $S=2prt^2P'$ 且 $P,P'$ 全正。

结论：若 $S\succeq_{\rm coeff}0$ 对一般 $(U,e)$ 成立，则 $\det M_U=X_U^2+R_U\succeq_{\rm coeff}0$ 对全部 $U$ 成立；目前只有精确证书、无纸面证明，且 determinant 坐标到 Kahn 与率级 $(U)$ 的口径未形式化。

下一步（§10.5 队首，R2358-A 后）：① 用 $2$-jet 行列式的 Cauchy–Binet 平方和证 $S\succeq0$，或给形式化 no-go；② 在 theta 图上写 $\mathrm{LS}$ 的有限闭式并检验相消指数 $\ge\log c$；③ 固定族判根化税相消 $\tilde F_B-F_B\equiv\sigma_B(\beta)$；④ 边集森林到顶点集伪森林的口径转换恒等式；⑤ 把 $S$ 的证书升级为 Lean 内核证明。

文档统计：唯一权威 `随机图去环数.md`；行数与字节数以文件系统实时统计为准，不在正文自指。维护纪律见 §12.10。
"""

QUEUE_2358 = ("当前队首（2026-11-07 轮末，R2358-A 后）：① 用 $2$-jet 行列式的 Cauchy–Binet 平方和证 "
              "$S(A,B)\\succeq_{\\rm coeff}0$ 对一般 $(U,e)$ 成立，或给形式化 no-go；"
              "② 在 theta 图上写 $\\mathrm{LS}$ 的有限闭式并检验相消指数 $\\ge\\log c$；"
              "③ 固定族判根化税相消 $\\tilde F_B-F_B\\equiv\\sigma_B(\\beta)$；"
              "④ 边集森林到顶点集伪森林的口径转换恒等式；"
              "⑤ 把 $S$ 的证书升级为 Lean 内核证明。")
KILL_2358 = ("补充判死（R2358-A）：禁止把 $96$ 加 $17$ 个 $(U,e)$ 门读作 $S\\succeq0$ 已证；"
             "禁止在 $S$ 无纸面证明时宣布 $\\mathrm{Cross}(U,e)\\succeq0$ 或 $\\mathcal K$ 闭合；"
             "禁止把 $R_U=R_A+z_eS+z_e^2R_B$ 的恒等式当不等式（它是坐标分解）；"
             "禁止把 $S$ 的全正因式分解从单边与共享重数外推到一般 $(U,e)$。")
REVIEW_2358 = r"""
R2358 弧审稿结论（顶刊审稿人）：把 R2357-A 的纤维级困难压缩为单条删—缩归纳量 $S$，并给出 $96$ 加 $17$ 个 $(U,e)$ 的零负门及最小情形全正因式分解，是本弧最实质的贡献；恒等式两引擎对撞与「不把门当证明」的状态标注均合规。硬伤三条：其一，核心仍是 $S\succeq0$ 未被证明，本弧只把待证命题变短、未变易，第十一弧重复「等价改写不提供杠杆」的模式；其二，$S$ 的正性门仍限固定拓扑与整数或共享重数，$K_{2,3}$ 等较大图只有整数实例；其三，即使 $\det M_U\succeq0$ 得证，determinant 坐标到 Kahn $k=2$ 与率级 $(U)$ 的口径转换（§10.5 队首④）仍是未形式化的独立缺口，故本弧对 P1a 的贡献是定位而非推进。升档路径：下弧必须给出 $S$ 的 $2$-jet/Cauchy–Binet 显号平方和，或证明该表示不存在并正式判死 SOS 路线；同时启动 $(U)$ 侧 theta 图的 $\mathrm{LS}$ 闭式，不得再以门规模增长代替不等式。改进以通过本审查为准，不以 $113$ 个 $(U,e)$ 全绿为准。
"""


def atomic(tag, rblock, s00, kill, queue, review, anchor, extra=None):
    for name, blk in [('R', rblock), ('S00', s00), ('KILL', kill),
                      ('QUEUE', queue), ('REVIEW', review)]:
        bad = [ln for ln in blk.split('\n') if ln.count('$') % 2]
        assert not bad, (tag, name, bad[:2])
        assert '|' not in blk, (tag, name, 'pipe')
        assert '\r' not in blk and '\t' not in blk, (tag, name, 'control')
    with io.open(DOC, 'r', encoding='utf-8', newline='') as f:
        src = f.read()
    n0 = src.count('\n')
    b0 = len(src.encode('utf-8'))
    os.makedirs(BAKDIR, exist_ok=True)
    shutil.copy2(DOC, os.path.join(BAKDIR, 'backup_%s_随机图去环数.md' % tag))

    assert src.count(A00) == 1 and src.count(A01) == 1
    a = src.index(A00)
    b = src.index(A01)
    src = src[:a] + s00 + '\n' + src[b:]

    assert src.count(anchor) == 1, (tag, 'anchor', anchor, src.count(anchor))
    src = src.replace(anchor, anchor + '\n' + rblock.strip('\n'), 1)

    assert src.count(A103) == 1
    src = src.replace(A103, kill + '\n\n' + A103, 1)

    lines = src.split('\n')
    hits = [i for i, ln in enumerate(lines) if ln.startswith('当前队首（')]
    assert len(hits) == 1, (tag, 'queue', hits)
    lines[hits[0]] = queue
    src = '\n'.join(lines)

    assert src.count(A12) == 1
    src = src.replace(A12, review.strip('\n') + '\n\n' + A12, 1)

    if extra is not None:
        for old, new in extra:
            assert src.count(old) == 1, (tag, 'extra', old[:60], src.count(old))
            src = src.replace(old, new, 1)

    n1 = src.count('\n') + (0 if src.endswith('\n') else 1)
    base_bytes = len(src.encode('utf-8')) - len('@@DIFF@@')
    dB = 0
    for _ in range(16):
        cand = '(Δ行 %+d, ΔB %+d)' % (n1 - n0, dB)
        new_dB = base_bytes + len(cand.encode('utf-8')) - b0
        if new_dB == dB:
            break
        dB = new_dB
    diff = cand
    assert src.count('@@DIFF@@') == 1
    src = src.replace('@@DIFF@@', diff, 1)
    with io.open(DOC, 'w', encoding='utf-8', newline='') as f:
        f.write(src)

    with io.open(DOC, 'r', encoding='utf-8', newline='') as f:
        chk = f.read()
    assert chk.count('@@DIFF@@') == 0
    assert '\r' not in chk and '\t' not in chk and '|' not in chk
    assert all(ln.count('$') % 2 == 0 for ln in chk.split('\n'))
    assert chk.count(tag + '-A') >= 2
    print(tag, diff, 'lines', n0, '->', chk.count('\n'),
          'bytes', b0, '->', len(chk.encode('utf-8')), flush=True)
    return diff


EXTRA_2355 = [
    ('必须附加 $A,B$ 同属 $q$ 的双曲锥 $\\bar\\Gamma$（$\\det\\ge0$ 且 $u+v>0$），'
     '此时 Gårding 方向导数给 $\\mathrm{tr}(\\mathrm{adj}A\\,B)\\ge0$ 值级。',
     '必须附加 $A,B$ 同属使极化非负的公共凸锥；R2355-A(ii) 已证 $q=uv-gw$ 在 $\\mathbb R^4$ '
     '签名 $(2,2)$，不存在 Gårding 双曲锥，故该条件不能由锥成员性承担。'),
    ('故 $\\bar\\Gamma$ 成员性本身即 R2341-A(iii) 的交叉引理；'
     '这是坐标改写而非闭合，$\\mathcal K$ 仍 `CONDITIONAL`。',
     '故交叉引理不能化归为锥成员性；这是坐标改写而非闭合，$\\mathcal K$ 仍 `CONDITIONAL`。'),
    ('## 12 当前状态、依赖地图与下一步',
     ERRATUM_2355 + '\n\n## 12 当前状态、依赖地图与下一步'),
]


def main():
    import sys
    if '--check' in sys.argv:
        blocks = []
        for tag, rb, s0, k, q, rv in [
                ('R2354', R2354, S00_2354, KILL_2354, QUEUE_2354, REVIEW_2354),
                ('R2355', R2355, S00_2355, KILL_2355, QUEUE_2355, REVIEW_2355),
                ('R2356', R2356, S00_2356, KILL_2356, QUEUE_2356, REVIEW_2356),
                ('R2357', R2357, S00_2357, KILL_2357, QUEUE_2357, REVIEW_2357),
                ('R2358', R2358, S00_2358, KILL_2358, QUEUE_2358, REVIEW_2358)]:
            for name, blk in [('R', rb), ('S00', s0), ('KILL', k),
                              ('QUEUE', q), ('REVIEW', rv)]:
                bad = [(i, ln) for i, ln in enumerate(blk.split('\n'))
                       if ln.count('$') % 2]
                print(tag, name, 'parity_bad', bad[:2], 'pipe', '|' in blk,
                      'control', ('\r' in blk or '\t' in blk))
                blocks.append((tag, name, bad, '|' in blk))
        print('TOTAL_BAD', sum(len(b[2]) for b in blocks),
              'TOTAL_PIPE', sum(1 for b in blocks if b[3]))
        return
    d = atomic('R2354', R2354, S00_2354, KILL_2354, QUEUE_2354,
               REVIEW_2354, '(Δ行 +16, ΔB +6130)')
    d = atomic('R2355', R2355, S00_2355, KILL_2355, QUEUE_2355,
               REVIEW_2355, d, EXTRA_2355)
    d = atomic('R2356', R2356, S00_2356, KILL_2356, QUEUE_2356,
               REVIEW_2356, d)
    d = atomic('R2357', R2357, S00_2357, KILL_2357, QUEUE_2357,
               REVIEW_2357, d)
    d = atomic('R2358', R2358, S00_2358, KILL_2358, QUEUE_2358,
               REVIEW_2358, d)
    print('FINAL', d)


if __name__ == '__main__':
    main()
