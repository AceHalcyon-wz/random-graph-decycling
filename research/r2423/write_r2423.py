# -*- coding: utf-8 -*-
"""Single atomic writer for R2423-A. Backup + unique-prefix assertions + delta report."""
import io, os, shutil, hashlib, datetime, sys
sys.stdout.reconfigure(encoding='utf-8')

DOC = '随机图去环数.md'
raw = io.open(DOC, 'rb').read()
assert raw.decode('utf-8') is not None
s = io.open(DOC, encoding='utf-8', newline='').read()
n0, b0 = len(s.split('\n')), len(raw)
sha0 = hashlib.sha256(raw).hexdigest()

bk = 'logs/backups/随机图去环数_pre-r2423_%s.md' % datetime.date.today().isoformat()
if not os.path.exists(bk):
    shutil.copy2(DOC, bk)
assert os.path.exists(bk) and hashlib.sha256(io.open(bk, 'rb').read()).hexdigest() == sha0
print('BACKUP OK', bk, sha0[:16])


def rep(old, new, tag):
    global s
    assert s.count(old) == 1, (tag, s.count(old))
    s = s.replace(old, new, 1)
    print('REPL', tag)


# ---------------- 1. replace the unique state block ----------------
head = s.index('### 0.0 当前前线')
tail = s.index('### 0.1 对象与目标')
STATE = r'''### 0.0 当前前线

最新 R = R2423-A。P1a 未达成；$(U)$、$(L)$ 均未证；$\mathcal K$ 仍 `CONDITIONAL`。

R2422-A 给 $\frac{\det(I+\lambda L_G)}{I_H(\lambda)}=(1+\lambda)^{E_0}\frac{\hat Q(p)}{Q(p)}$ 的全 $\lambda$ 精确 Bernstein 恒等式与 $0/14$ 系数级 no-go；R2423-A 把见证超图部分和写成 $C_j=-\tilde\chi(\Delta_j)$、给首个负号的 $\tilde\beta_0$ 唯一承载定理并证全局 $\mu_{L^+}(\hat0,\hat1)\equiv0$。

R2423-A 另给三条形式化 no-go（全局 Euler 零信息、Greene 有界性不迁移、$\tilde\beta_0$ 单独不足），把 GAP-11 剩余义务精确化为分层 Betti／Morse 临界胞腔带号和在二项核下的相消载体。状态 `PROVED` 加 `COMPUTATIONALLY_VERIFIED` 加 `GAP`。

下一步：① 给 $\Delta_\bullet$ 构造规范离散 Morse 匹配使临界胞腔维数奇偶可判定；② 把 $\tilde Q/(Z_B\text{ 基准})$ 写成显式有限和给 $\sigma_B(\beta)$ 的 $o(n)$ 相消判据；③ 在 $n\le66$ 精确谱按 $\mu_K=1$ 剔除退化类后定标分层 Betti 与相消预算；④ 在 ER 2-核上估 $\sum_j\tilde\chi(\Delta_j)(\pi_j-\pi_{j+1})$ 的率；⑤ 把 $N_k$ 整数性写成内点显号证书。

主靶：$(L)$ 侧 GAP-11 的分层同调显号载体。已证／已否：`PROVED` 全称定理 3 条、形式化 no-go 3 条、`GAP` 率级义务 1 条。机检边界：$n\le7$、$\vert\mathcal W\vert\le16$、Betti 门 $\vert\mathcal W\vert\le9$、$522$ 实例。文档统计：行数与字节数以文件系统实时统计为准；正文已越 $900000$ B 压缩阈值，压缩轮独立执行。

'''
s = s[:head] + STATE + s[tail:]
print('REPL state block')

# ---------------- 2. append the R block at end of section 2.4 ----------------
RBLOCK = r'''
**R2423-A（见证超图的分层横截复形同调：$C_j=-\tilde\chi(\Delta_j)$、首个负号的 $0$ 维承载与三条形式化 no-go；状态 `PROVED` 加 `COMPUTATIONALLY_VERIFIED` 加 `GAP`）**：T 校准为队首① 的 crosscut／order complex 坐标转换（非同坐标门加密）；对象为有限简单图 $G$、$K=k_{\max}$、极小非 pf 见证超图 $\mathcal W$、并半格 $L=\{\cup\mathcal T:\mathcal T\subseteq\mathcal W\}$、分层复形 $\Delta_j=\{\mathcal T\subseteq\mathcal W:\vert\cup\mathcal T\vert\le j\}$；量词为一切 $K<n$ 的有限简单图与一切 $j\le n$；定义域为 P1a 定义域（§0.4(d)），显式剔除 $\mu_K=1$ 退化类（R2421-A），无 surrogate gauge、无空腔读数入链。
(i) 分层 Euler 恒等式（`PROVED`-全称，平凡性已声明）：$M_H(w)=\sum_{\mathcal T\subseteq\mathcal W}(-1)^{\vert\mathcal T\vert}w^{\vert\cup\mathcal T\vert}=\sum_jc_jw^j$、$C_j=\sum_{i\le j}c_i=\sum_{\mathcal T\in\Delta_j}(-1)^{\vert\mathcal T\vert}=-\tilde\chi(\Delta_j)$；$\Delta_0=\{\varnothing\}$、$\Delta_n=2^{\mathcal W}$ 可缩给 $C_0=1$、$C_n=0$；$c_j=\sum_{S\in L,\vert S\vert=j}\mu_L(\hat0,S)$、$\mu_L(\hat0,S)=\tilde\chi(\Gamma_S)$（$\Gamma_S$ 为区间 $[\hat0,S]$ 的 crosscut 复形），故 $C_j=\sum_{\vert S\vert\le j}\tilde\chi(\Gamma_S)$。这些是 Rota crosscut 定理与 Euler 示性数的定义级重排（平凡），增量只在 (ii)--(vii)。
(ii) 逐维同调承载（`PROVED`-全称）：Euler–Poincaré 给 $C_j=\tilde\beta_{-1}(\Delta_j)+\sum_{k\ge0}(-1)^{k+1}\tilde\beta_k(\Delta_j)$，故 $C_j<0\iff$ 偶维约化 Betti 总和大于奇维总和；相对层给 $c_j=m_{-1}^{(j)}-\sum_{k\ge0}(-1)^k\dim H_k(\Delta_j,\Delta_{j-1})$（$m_{-1}^{(j)}=\delta_{j,0}$）；由 $\Delta_n$ 可缩得滤过总相消 $\sum_j\sum_k(-1)^k\dim H_k(\Delta_j,\Delta_{j-1})=0$。
(iii) 首个负号的同调唯一承载（`PROVED`-全称）：任意两个不同的 $\vert W\vert=s_{\min}$ 见证并集大小 $\ge s_{\min}+1$，故 $\Delta_{s_{\min}}$ 恰为 $W_{s_{\min}}$ 个孤立顶点，$\tilde\beta_0=W_{s_{\min}}-1$、其余 $\tilde\beta_k=0$、$\tilde\beta_{-1}=0$，给 $C_{s_{\min}}=1-W_{s_{\min}}$、$j_0=s_{\min}\iff W_{s_{\min}}\ge2$；这把 R2411-A(iii) 的组合判据升为同调承载定理并给 $(L)$ 必要条件的显号载体，相消预算 $\sum_{j>s_{\min}}c_j=W_{s_{\min}}-1$ 精确。
(iv) 形式化 no-go 甲（`PROVED`-全称，排除队首① 字面路线）：加外顶元 $\hat1$ 后 $\mu_{L^+}(\hat0,\hat1)=-\sum_{S\in L}\mu_L(\hat0,S)=-C_n\equiv0$，等价 $\Gamma_{\hat1}=2^{\mathcal W}$ 可缩、$\tilde\chi=0$；故「用全局 $\mu(0,1)+1=\chi$ 给 $C_j<0$ 显号」恒零信息，符号只在 filtration $\{\Delta_j\}$ 的分层同调里。精确见证：`er_n6_c3_s11_9` 给 $C_\bullet=[1,1,1,1,-5,2,0]$ 而 $\mu_{L^+}(\hat0,\hat1)=0$。
(v) 形式化 no-go 乙（`PROVED`-精确见证）：Greene 的区间并格 $\mu\in\{-1,0,1\}$ 不迁移到集合并半格；最小见证 $n=5$、$m=3$、$\mathcal W=\{1111,10111,11011\}$（二进制顶点掩码）、$S=V$ 给 $\mu_L(\hat0,S)=2$（三个二元子族并集已达 $V$、三元子族给 $-1$，净 $3-1$）；故「用 Möbius 有界性给显号结构」整族排除。
(vi) 形式化 no-go 丙（`PROVED`-精确见证）：$\tilde\beta_0$ 单独不决定 $C_j$ 符号；`er_n6_c3_s11_9` 在 $j=5$ 给 $\tilde\beta_\bullet(\Delta_5)=(0,2,0,0)$、$C_4=-5\to C_5=+2\to C_6=0$；故显号载体必须是奇／偶维 Betti 交错和，不得用 $0$ 维连通性或任何单维同调单独承担。
(vii) 率级义务改写（`GAP`）：由 Abel $\mu_K=\sum_{j<K}C_j(\pi_j-\pi_{j+1})$ 与 (i) 得 $\mu_K=-\sum_{j<K}\tilde\chi(\Delta_j)(\pi_j-\pi_{j+1})$，其中 $\pi_j-\pi_{j+1}=\binom{n-1-j}{E_0-1}/\binom nK\ge0$；$(L)\iff$ 该分层 Euler 示性数加权和相消到 $e^{-H(\kappa)n+o(n)}$。GAP-11 剩余义务由「构造体现负 $C_j$ 相消的率级证书」精确定为「给 $\Delta_\bullet$ 的奇／偶维 Betti 或离散 Morse 临界胞腔带号和在二项核下的显号相消载体」；跨模型接口 $M_H(p)=(1-p)^{E_0}Q(p)$ 与 R2422-A 合给 $\frac{\det(I+\lambda L_G)}{I_H(\lambda)}=\frac{\hat Q(p)}{M_H(p)}$，分母 $M_H$ 系数带号，解释 R2422-A(iii) 的 $n$ 次 Bernstein 基逐系数比较 $0/14$ 的结构原因。率级陈述条件于 $K/n\to\kappa$（§2.3 仅 `COMPUTATIONALLY_VERIFIED`）；不给 $(U)$／$(L)$／P1a 结论。
门：`research/r2423/crosscut_homology.py`、`crosscut_gate.py`；`decycling_results/finiten/r2423_crosscut_homology.json`、`r2423_crosscut_gate.json`；`logs/r2423_homology_run.log`、`r2423_gate_run.log`。$522$ 个非退化实例（$n\le5$ 全标号图、$n=6,7$ 的 ER 精确图），sympy 符号残差 $0$（$I_H(z)=(1+z)^nM_H(z/(1+z))$ 与 $(1-1)^m=0$）、Fraction 精确 $\pi_j$ 与 $\mu_K$、全 $2^{\vert\mathcal W\vert}$ 枚举对并半格 Möbius 递推 $522/522$、$\mathbb Q$ 边界矩阵秩与 sympy `Matrix.rank` 独立引擎 $506/506$、判别性 control $11/11$（接收 $1$ 正确解、拒绝 $8$ 个故意错解与 $2$ 项同源 mutation）；$m\le9$ 的 Betti 门覆盖 $506/522$，$m>9$ 的 $16$ 例仅恒等式门、记计算上限；退化类 $\mu_K=1$ 显式剔除。适用：有限简单图、$\mathbb Q$ 系数、$n\le7$、$m>16$ 未扫；三条 no-go 只排除所列具体路线，不排除其他同调／拓扑载体；不得把全局 $\mu\equiv0$ 读作 $(L)$ 判否，也不得把门全绿读作证明。
@@DL@@
'''
rep('### 2.5 三枚障碍与同源核', RBLOCK.lstrip('\n') + '\n### 2.5 三枚障碍与同源核', 'R block')

# ---------------- 3. GAP-11 fourteenth update ----------------
GAP14 = r'''GAP-11 十四更新（R2423-A）：R2422-A 把义务隔离为 $N_k$ 整数性／$k\ge s_{\min}$ 高阶约束；R2423-A 把 $\mathcal W$-Möbius 部分和识别为分层横截复形 $\Delta_j=\{\mathcal T\subseteq\mathcal W:\vert\cup\mathcal T\vert\le j\}$ 的约化 Euler 示性数 $C_j=-\tilde\chi(\Delta_j)$，证全局 $\mu_{L^+}(\hat0,\hat1)\equiv0$ 恒零信息、Greene 有界性与单维 Betti 显号均不迁移，并给首个负号的 $\tilde\beta_0(\Delta_{s_{\min}})=W_{s_{\min}}-1$ 唯一承载。剩余义务精确为「给 $\Delta_\bullet$ 的奇／偶维 Betti 或离散 Morse 临界胞腔带号和在二项核 $\pi_j-\pi_{j+1}$ 下的显号相消载体，使 $-\sum_{j<K}\tilde\chi(\Delta_j)(\pi_j-\pi_{j+1})=e^{-H(\kappa)n+o(n)}$」；三条 no-go 不得读作同调整族判死。状态 `GAP`。

'''
rep('### 10.4 统一障碍', GAP14 + '### 10.4 统一障碍', 'GAP-11 update')

# ---------------- 4. replace current queue head ----------------
OLDQ = '规则：每轮开工先读本节取队首；队首两轮无实质推进则写清障碍并降级、把下一项提为队首。当前队首（R2422-A 后）：'
assert s.count(OLDQ) == 1
i = s.index(OLDQ)
j = s.index('\n', i)
NEWQ = r'''规则：每轮开工先读本节取队首；队首两轮无实质推进则写清障碍并降级、把下一项提为队首。当前队首（R2423-A 后）：① 给分层横截复形 $\Delta_\bullet$ 构造规范离散 Morse 匹配，使临界胞腔的维数奇偶可判定，把 $C_j$ 写成有限显号带号和（最高价值）；② 把 $\tilde Q/(Z_B\text{ 基准})$ 写成显式有限和给 $\sigma_B(\beta)$ 的 $o(n)$ 相消判据；③ 在 $n\le66$ 精确谱按 $\mu_K=1$ 剔除退化类后定标分层 Betti 与相消预算 $\sum_{j>s_{\min}}c_j$；④ 在 ER 2-核配置模型上估 $-\sum_{j<K}\tilde\chi(\Delta_j)(\pi_j-\pi_{j+1})$ 的率并接 R2351-A 相消指数 $\ge\log c$；⑤ 把 $N_k$ 整数性写成内点显号证书。禁止再用全局 $\mu(0,1)+1=\chi$ 给 $C_j$ 显号（R2423-A(iv)）、Greene 型 $\mu$ 有界性（R2423-A(v)）、单维 Betti 显号（R2423-A(vi)），以及下列历史队首已列的全部禁止项。'''
s = s[:i] + NEWQ + s[j:]
print('REPL queue head')

# ---------------- 5. section 11.2 old->new line ----------------
S112 = r'''旧值→替代（R2423-A）：§0.0 与 §10.5 队首① 原写「把 $C_j$ 识别为 crosscut／order complex 的同调不变量，用 $\mu(0,1)+1=\chi$ 给 $C_j<0$ 的显号结构」；替代为「全局 $\mu_{L^+}(\hat0,\hat1)\equiv0$ 恒零信息，显号只在分层复形 $\Delta_\bullet$ 的奇／偶维 Betti 交错和与离散 Morse 临界胞腔里」，同轮原位改写 §0.0 与 §10.5，不保留旧段落作历史。R2422-A 与 R2410-A 的全部结论不受影响。

'''
rep('### 11.2 撤回与勘误（引用旧值前必查）\n\n',
    '### 11.2 撤回与勘误（引用旧值前必查）\n\n' + S112, '11.2')

# ---------------- 6. section 11.4 external precedent ----------------
E28 = r'''E-28 库外先例（R2423-A，查询词 = Rota crosscut theorem Möbius reduced Euler characteristic lattice atoms union-closed family；discrete Morse matching critical cells Möbius sign Greene union lattice shellable）：Rota crosscut 定理 $\mu(\hat0,x)=\sum_{\mathcal B\subseteq\mathcal A,\vee\mathcal B=x}(-1)^{\vert\mathcal B\vert}$（arXiv:1404.5480v2 式 (24)、arXiv:2011.03171v2 Lemma 10）、Hall 定理（顶元非原子 join 给 $\mu=0$，arXiv:1509.01862 Thm 8）、Greene 的区间并格 $\mu\in\{-1,0,1\}$（arXiv:2011.03171v2 Proof 5.2）、Babson–Hersh 的「$\mu$ 等于 Morse 数交错和」（arXiv:math/0311265v2 摘要）确含被归属结果；四者均只提供**证书／验证格式**，不含 $(U)$／$(L)$／P1a 结论，与已证严格界不相交；标 `UNVERIFIED`、不入证明链、不写入判死清单、不固化为拒绝某方向的前提。本轮增量只在分层对象 $\Delta_\bullet$、三条 no-go 与率级义务改写。

'''
rep('### 11.4 错误案例（E 表）\n\n', '### 11.4 错误案例（E 表）\n\n' + E28, '11.4')

# ---------------- 7. section 11.6 adversarial review ----------------
REV = r'''R2423 弧：自审（顶刊审稿人标准，不使用子代理）。档次：中科院二区固定图精确证书加三条形式化 no-go，不推进 $(U)$／$(L)$／P1a 完成；价值在把队首① 从「找同调不变量」精确化为「分层复形 $\Delta_\bullet$ 的奇／偶维 Betti 交错和」，并排除三条自然显号路线。硬伤：H1 平凡性（$C_j=-\tilde\chi(\Delta_j)$、$\mu_{\rm global}=0$ 与 Rota／Hall 恒等式均为定义级重排，优先权让出；增量只能表述为 no-go 与瓶颈改写）；H2 定义域（$n\le7$、$\vert\mathcal W\vert\le16$、Betti 门 $\vert\mathcal W\vert\le9$、$16$ 例仅恒等式门；$\mu_K=1$ 退化类显式剔除；$\mathbb Q$ 系数）；H3 率级（全部陈述是有限图恒等式，$\mu_K$ 的分层加权和相消到 $e^{o(n)}$ 未给任何率级界，标 `GAP`，条件于 $K/n\to\kappa$）；H4 必要性（三条 no-go 只排除全局 Euler、Greene 有界、单维 Betti 三条具体路线，不得写成「同调整族判死」）；H5 门覆盖（$522$ 实例以 $n\le5$ 全图为主；两主引擎同源于 $2^m$ 枚举与并半格 Möbius 递推，独立路径由 sympy 符号残差、Fraction、sympy `Matrix.rank`、主动反例见证与判别性 control 承担）；H6 文献（两次库外检索均为摘要级，四篇未核原文，标 `UNVERIFIED`）；H7 statement fidelity（全局 $\mu\equiv0$ 不得读作 $(L)$ 判否；门全绿与 $522/522$ 不得读作证明；$\Delta_n$ 可缩是组合事实而非率级）；H8 平凡性自证（(i) 恒等式与 (ii) Euler–Poincaré 已显式标平凡）。升档路径：甲（最高价值）给 $\Delta_\bullet$ 的规范离散 Morse 匹配使临界胞腔维数奇偶可判定并把 $C_j$ 写成有限显号带号和；乙在 $n\le66$ 精确谱按 $\mu_K=1$ 剔除退化类后定标分层 Betti 与相消预算；丙把 $\hat Q/M_H$ 的分母带号性接到 $\sigma_B(\beta)$ 的 $o(n)$ 相消判据；丁在 ER 2-核配置模型上估 $\sum_j\tilde\chi(\Delta_j)(\pi_j-\pi_{j+1})$ 的率并与 $\gamma_{\rm alg}=\log c+o(1)$ 对表。改进以通过审查为准：H1–H8 已如实标注，未宣称 $(U)$／$(L)$／P1a 进展。

'''
rep('## 12 当前状态、依赖地图与下一步', REV + '## 12 当前状态、依赖地图与下一步', '11.6 review')

# ---------------- 8. delta report ----------------
n1 = len(s.split('\n'))
b1 = len(s.encode('utf-8'))
DL = r'$(\Delta\text{行},\Delta B)$：+%d, +%d。' % (n1 - n0, b1 - b0)
assert s.count('@@DL@@') == 1
s = s.replace('@@DL@@', DL, 1)
for _ in range(6):                       # fixed-point iteration on the self-referential line
    n1 = len(s.split('\n'))
    b1 = len(s.encode('utf-8'))
    DL2 = r'$(\Delta\text{行},\Delta B)$：+%d, +%d。' % (n1 - n0, b1 - b0)
    if DL2 == DL:
        break
    assert s.count(DL) == 1
    s = s.replace(DL, DL2, 1)
    DL = DL2
print('DELTA', DL)

# ---------------- 9. atomic write ----------------
tmp = DOC + '.r2423.tmp'
with io.open(tmp, 'w', encoding='utf-8', newline='') as f:
    f.write(s)
os.replace(tmp, DOC)

# ---------------- 10. post-write four checks ----------------
raw2 = io.open(DOC, 'rb').read()
s2 = raw2.decode('utf-8')
lines2 = s2.split('\n')
print('CHECK lines', len(lines2), 'bytes', len(raw2), 'pipes', s2.count('|'),
      'tabs', s2.count('\t'), 'CR', s2.count('\r'), 'BOM', raw2[:3] == b'\xef\xbb\xbf')
print('CHECK dollar parity per line (odd count lines):',
      sum(1 for ln in lines2 if ln.count('$') % 2 == 1))
print('CHECK state block lines:',
      len(s2[s2.index('### 0.0 当前前线'):s2.index('### 0.1 对象与目标')].split('\n')) - 1)
print('CHECK R2423-A anchors', s2.count('R2423-A'), 'sha', hashlib.sha256(raw2).hexdigest()[:16])
