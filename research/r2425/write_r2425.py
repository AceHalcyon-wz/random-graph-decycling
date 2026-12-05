# -*- coding: utf-8 -*-
"""Atomic writer for R2425-A: new R block, in-place fixes of R2423/R2424, state, GAP, queue, 11.2, 11.3, 11.6."""
import io, os, shutil, hashlib, datetime, re, sys
sys.stdout.reconfigure(encoding='utf-8')

DOC = '随机图去环数.md'
raw = io.open(DOC, 'rb').read()
s = io.open(DOC, encoding='utf-8', newline='').read()
n0, b0 = len(s.split('\n')), len(raw)
sha0 = hashlib.sha256(raw).hexdigest()
bk = 'logs/backups/随机图去环数_pre-r2425_%s.md' % datetime.date.today().isoformat()
if not os.path.exists(bk):
    shutil.copy2(DOC, bk)
assert os.path.exists(bk) and hashlib.sha256(io.open(bk, 'rb').read()).hexdigest() == sha0
print('BACKUP OK', bk, sha0[:16])


def rep(old, new, tag):
    global s
    assert s.count(old) == 1, (tag, s.count(old))
    s = s.replace(old, new, 1)
    print('REPL', tag)


# ---- 1. fix R2423-A(vii): full support of Abel identity ----
rep(r'由 Abel $\mu_K=\sum_{j<K}C_j(\pi_j-\pi_{j+1})$ 与 (i) 得 $\mu_K=-\sum_{j<K}\tilde\chi(\Delta_j)(\pi_j-\pi_{j+1})$，其中 $\pi_j-\pi_{j+1}=\binom{n-1-j}{E_0-1}/\binom nK\ge0$；',
    r'由 Abel $\mu_K=\sum_{j=0}^{n-1}C_j(\pi_j-\pi_{j+1})$（完整支撑含 $j=K$ 项，R2425-A 修正）与 (i) 得 $\mu_K=-\sum_{j=0}^{n-1}\tilde\chi(\Delta_j)(\pi_j-\pi_{j+1})$，其中 $\pi_j-\pi_{j+1}=\binom{n-1-j}{E_0-1}/\binom nK\ge0$ 且 $w_K=\binom nK^{-1}>0$；',
    'R2423 vii')

# ---- 2. fix degenerate-class wording in R2423 header and gate line ----
rep('定义域为 P1a 定义域（§0.4(d)），显式剔除 $\\mu_K=1$ 退化类（R2421-A），无 surrogate gauge、无空腔读数入链。',
    '定义域为 P1a 定义域（§0.4(d)），剔除 $K=n$ 与 $N_K=0$，$\\mu_K=1$ 退化类在门内保留并单列（R2425-A 口径收窄），无 surrogate gauge、无空腔读数入链。',
    'R2423 header')
rep('$522$ 个非退化实例（$n\\le5$ 全标号图、$n=6,7$ 的 ER 精确图）',
    '$522$ 个实例（含 $104$ 例 $\\mu_K=1$ 退化类；$n\\le5$ 全标号图、$n=6,7$ 的 ER 精确图）',
    'R2423 gate count')
rep('退化类 $\\mu_K=1$ 显式剔除。适用：',
    '退化类按 R2425-A 单列，全部全称恒等式在其上仍成立。适用：',
    'R2423 gate tail')

# ---- 3. fix R2424 header and (iii) obligation ----
rep('定义域为 P1a 定义域（§0.4(d)），$\\mu_K=1$ 退化类显式剔除，$\\mathbb Q$ 系数',
    '定义域为 P1a 定义域（§0.4(d)），$\\mu_K=1$ 退化类在门内保留并单列（R2425-A 口径收窄），$\\mathbb Q$ 系数',
    'R2424 header')
rep('GAP-11 剩余义务由「同调带号和的率级相消」精确定为「临界胞腔数的率级：指数增长为 $(L)$ 必要、亚指数为 $(L)$ 否证」；这是必要条件，不得循环读作 $(L)$ 已证或已否。',
    'GAP-11 剩余义务按 R2425-A 进一步收窄为「带号差 $N_{\\rm even}-N_{\\rm odd}$ 的率级相消」，单估 $\\#\\mathrm{Crit}$ 的率级不足以交付 $(L)$；这是必要条件，不得循环读作 $(L)$ 已证或已否。',
    'R2424 iii')

# ---- 4. append R2425-A block ----
RB = r'''
**R2425-A（二项核的全支撑 Abel 恒等式、非负载体绝对值上界的率级 no-go 与 $(L)$ 相消指数的精确化；状态 `PROVED` 加 `COMPUTATIONALLY_VERIFIED` 加 `GAP`）**：T 校准为队首① 从「临界胞腔数的率」换到「带号差在二项核下的率级相消」（量词级换靶，非同坐标加密）；对象为 $w_j=\pi_j-\pi_{j+1}=\binom{n-1-j}{E_0-1}/\binom nK\ge0$（$j=0..n-1$）、$\mu_K=N_K/\binom nK$、$C_j$、$\mathrm{Crit}(\Delta_j)$ 与 $\Delta_j$（R2423-A／R2424-A）；量词为一切 $K<n$ 有限简单图；定义域为 P1a 定义域（§0.4(d)），无 surrogate gauge、无空腔读数入链，$\mu_K=1$ 退化类显式单列。
(i) 全支撑 Abel 恒等式（`PROVED`-全称，修正 R2423-A(vii)）：$\pi_K=\binom nK^{-1}>0$、$\pi_{K+1}=0$ 给 $w_K=\binom nK^{-1}>0$，故 $\mu_K=\sum_{j=0}^{n-1}C_jw_j=-\sum_{j=0}^{n-1}\tilde\chi(\Delta_j)w_j$，截断到 $j<K$ 的亏量恰为 $C_Kw_K$。精确见证 `n4_g31`（$n=4,K=3$）：$\mu_K=1$、$\sum_{j<K}C_jw_j=3/4$、亏量 $1/4=C_K/\binom43$；sympy 给 $\pi_0=1$、$\pi_1=K/n$、$w_0=(n-K)/n$、反射律与望远镜残差全 $0$。
(ii) 形式化 no-go（`PROVED`-全称，率级）：对任意非负载体 $A_j\ge\vert C_j\vert$（含 $A_j=\#\mathrm{Crit}(\Delta_j)$、$A_j=\vert\Delta_j\vert$），由 $\Delta_0=\{\varnothing\}$ 给 $C_0=1$、$\#\mathrm{Crit}(\Delta_0)=1$、$w_0=1-\kappa$，得 $\sum_{j=0}^{n-1}A_jw_j\ge1-\kappa=\Theta(1)$，故 $\frac1n\log\sum_jA_jw_j\to0$，永不能交付 $(L)$ 所需的 $\frac1n\log\mu_K\to-H(\kappa)<0$；所有以 $\sum_jA_jw_j$ 型非负载体绝对值上界交付 $(L)$ 的路线在二项核上原理上空洞。这是 §10.4 (O1) 无余量在分层同调坐标的精确形式。最小精确读数 `er_n7_c3_s13_3` 给 $U_{\rm crit}=4/7\ge w_0=1/7$。
(iii) 相消指数精确化（`GAP`）：由 (ii) 与 $\mu_K=\sum_j(N_{\rm even}-N_{\rm odd})w_j$，$(L)$ 要求带号差把首项 $C_0w_0=1-\kappa$ 相消到 $e^{-H(\kappa)n+o(n)}$，所需相消指数 $\ge H(\kappa)$（与 R2351-A 的 $\ge\log c$ 同型、不同率函数）；与 R2424-A(iii) 的 $\max_j\#\mathrm{Crit}\ge e^{n\varphi(j_0/n)-O(\log n)}$ 相容且必须同时成立，即指数多临界胞腔的奇偶计数相消到 $e^{o(n)}$。GAP-11 剩余义务由「估 $\#\mathrm{Crit}$ 的率」精确定为「估 $N_{\rm even}-N_{\rm odd}$ 的带号率级相消」，队首① 同轮改写；率级陈述条件于 $K/n\to\kappa$（§2.3 仅 `COMPUTATIONALLY_VERIFIED`），不给 $(U)$／$(L)$／P1a 结论。
(iv) statement fidelity 修正（`PROVED`-口径）：R2423-A 与 R2424-A 声明「显式剔除 $\mu_K=1$ 退化类」与实现不符，实现只剔除 $K=n$ 或 $N_K=0$；$522$ 例中 $104$ 例为 $\mu_K=1$，全部全称恒等式（S1–S8、$C_j=N_{\rm even}-N_{\rm odd}$、Morse 界、Abel 全支撑）在其上仍成立，但率级解读须按 R2421-A 另行剔除；同轮改正文并在 §11.2 登记。
门：`research/r2425/rate_nogo.py`；`decycling_results/finiten/r2425_rate_nogo.json`；`logs/r2425_rate_nogo_run.log`。$506$ 记录乘 $3134$ 层，精确 Fraction 双引擎（反射形式 $w_j$ 对直接 $\pi_j-\pi_{j+1}$ 形式 $506/506$ 一致）、sympy $5$ 项符号残差 $0$、S1–S7 各 $506/506$、$12$ 项判别性 control 全判别（接收 $1$ 正确解、拒绝 $8$ 个故意错解与 $2$ 项同源 mutation，含「截断 $j<K$ 的 Abel 仍精确」错解被 `n4_g31` 拒绝）；退化类显式计数 $104$、截断亏量精确见证 $1/4$。适用：有限简单图、$\mathbb Q$ 系数、$n\le7$、$m\le9$；no-go 只排除 $\sum_jA_jw_j$ 型非负载体上界形态，不排除其他带号或非二项核载体；不得由门全绿或 $\mu_K=1$ 退化类读数循环读出 $(L)$ 已证或已否。
@@DL@@
'''
rep('### 2.5 三枚障碍与同源核', RB.lstrip('\n') + '\n### 2.5 三枚障碍与同源核', 'R2425 block')

# ---- 5. state block ----
head = s.index('### 0.0 当前前线')
tail = s.index('### 0.1 对象与目标')
STATE = r'''### 0.0 当前前线

最新 R = R2425-A。P1a 未达成；$(U)$、$(L)$ 均未证；$\mathcal K$ 仍 `CONDITIONAL`。

R2423-A 给 $C_j=-\tilde\chi(\Delta_j)$ 与首个负号的 $\tilde\beta_0$ 唯一承载；R2424-A 给规范离散 Morse 匹配的 $C_j=N_{\rm even}-N_{\rm odd}$ 与临界胞腔指数下界必要条件；R2425-A 修正 Abel 求和的完整支撑（$j=K$ 项 $w_K=\binom nK^{-1}$），并证任意非负载体绝对值上界 $\sum_jA_jw_j\ge1-\kappa=\Theta(1)$，故此类上界原理上不能交付 $(L)$。

R2425-A 把 GAP-11 剩余义务精确定为「带号差 $N_{\rm even}-N_{\rm odd}$ 在二项核下的率级相消，所需相消指数 $\ge H(\kappa)$」，并同轮修正 R2423-A／R2424-A 的退化类口径（$522$ 例中 $104$ 例 $\mu_K=1$ 显式单列）。状态 `PROVED` 加 `COMPUTATIONALLY_VERIFIED` 加 `GAP`。

下一步：① 估 $N_{\rm even}-N_{\rm odd}$ 在 ER 2-核配置模型上的 $\frac1n\log$ 带号率级相消（最高价值，直接对准 $(L)$）；② 把 $\tilde Q/(Z_B\text{ 基准})$ 写成显式有限和给 $\sigma_B(\beta)$ 的 $o(n)$ 相消判据；③ 在 $n\le66$ 精确谱按 $\mu_K=1$ 剔除退化类后定标带号差与相消预算；④ 重提 $\delta_{\rm H}\le C$ 的结构证明作为绕开公开猜想的独立入口；⑤ 把 $N_k$ 整数性写成内点显号证书。

主靶：$(L)$ 侧 GAP-11 的带号率级相消。已证／已否：全称恒等式 3 条、形式化 no-go 7 条、率级必要条件 1 条、statement fidelity 修正 2 处。机检边界：$n\le7$、$m\le9$、$522$ 实例（含 $104$ 例退化类）与 $3134$ 层。文档统计：行数与字节数以文件系统实时统计为准；正文已越 $900000$ B 压缩阈值，压缩轮独立执行。

'''
s = s[:head] + STATE + s[tail:]
print('REPL state')

# ---- 6. GAP-11 16th ----
G16 = r'''GAP-11 十六更新（R2425-A）：R2424-A 把义务定为临界胞腔数的率级；R2425-A 证对任意非负载体 $A_j\ge\vert C_j\vert$ 有 $\sum_{j=0}^{n-1}A_jw_j\ge C_0w_0=1-\kappa=\Theta(1)$，故 $\frac1n\log\sum A_jw_j\to0$，此类绝对值上界不能交付 $(L)$；同时修正 Abel 求和必须取完整支撑 $j=0..n-1$（$w_K=\binom nK^{-1}$，R2423-A(vii) 的 $j<K$ 已同轮改正）。剩余义务精确定为「带号差 $N_{\rm even}-N_{\rm odd}$ 在二项核下的率级相消到 $e^{-H(\kappa)n+o(n)}$，相消指数 $\ge H(\kappa)$」，并与 R2424-A(iii) 的 $\max_j\#\mathrm{Crit}\ge e^{n\varphi-O(\log n)}$ 同时成立；单估 $\#\mathrm{Crit}$ 的率级不足。状态 `GAP`。

'''
rep('### 10.4 统一障碍', G16 + '### 10.4 统一障碍', 'GAP 16')

# ---- 7. queue head ----
OLDQ = '规则：每轮开工先读本节取队首；队首两轮无实质推进则写清障碍并降级、把下一项提为队首。当前队首（R2424-A 后'
assert s.count(OLDQ) == 1
i = s.index(OLDQ)
j = s.index('\n', i)
NEWQ = r'''规则：每轮开工先读本节取队首；队首两轮无实质推进则写清障碍并降级、把下一项提为队首。当前队首（R2425-A 后，T2 量词换靶：由非负载体率级改为带号率级相消）：① 估 $N_{\rm even}-N_{\rm odd}$ 在 ER 2-核配置模型上的 $\frac1n\log$ 带号率级相消，检验所需相消指数 $\ge H(\kappa)$ 是否可达（最高价值，直接对准 $(L)$）；② 把 $\tilde Q/(Z_B\text{ 基准})$ 写成显式有限和给 $\sigma_B(\beta)$ 的 $o(n)$ 相消判据（跨模型）；③ 在 $n\le66$ 精确谱按 $\mu_K=1$ 剔除退化类后定标带号差与相消预算 $\sum_{j>s_{\min}}c_j$；④ 重提 $\delta_{\rm H}\le C$ 的结构证明（度序近简并层数 $\tau$ 判据）作为绕开公开猜想的第二入口，配 R2240-A 的 $\delta_{\rm H}=o(n/\log n)\Rightarrow(L)$；⑤ 把 $N_k$ 整数性写成内点显号证书。禁止再用全局 $\mu(0,1)+1=\chi$ 给 $C_j$ 显号（R2423-A(iv)）、Greene 型 $\mu$ 有界性（R2423-A(v)）、单维 Betti 显号（R2423-A(vi)）、冗余见证对合消去（R2424-A(iv)）、锥点可缩（R2424-A(v)）、规范匹配单一奇偶临界胞腔（R2424-A(vi)）、非负载体 $\sum_jA_jw_j$ 型绝对值上界（R2425-A(ii)）、截断 $j<K$ 的 Abel 求和（R2425-A(i)），以及下列历史队首已列的全部禁止项。'''
s = s[:i] + NEWQ + s[j:]
print('REPL queue')

# ---- 8. 11.2 two lines ----
S112 = r'''旧值→替代（R2425-A）：R2423-A(vii) 原写 $\mu_K=\sum_{j<K}C_j(\pi_j-\pi_{j+1})=-\sum_{j<K}\tilde\chi(\Delta_j)(\pi_j-\pi_{j+1})$；替代为完整支撑 $\mu_K=\sum_{j=0}^{n-1}C_jw_j=-\sum_{j=0}^{n-1}\tilde\chi(\Delta_j)w_j$，因 $\pi_K=\binom nK^{-1}>0$ 使 $w_K=\binom nK^{-1}$ 非零，截断亏量恰为 $C_Kw_K$（精确见证 $n=4,K=3$：$\mu_K=1$ 对截断 $3/4$、亏量 $1/4$）。同轮改正文 (vii) 与 §10.5，不保留旧段落作历史；R2423-A 其余结论不受影响。

口径收窄（R2425-A）：R2423-A 与 R2424-A 声明「显式剔除 $\mu_K=1$ 退化类」与实现不符——实现只剔除 $K=n$ 或 $N_K=0$，$522$ 例中 $104$ 例为 $\mu_K=1$；全部全称恒等式在该类上仍成立（R2425-A 门 S1–S7 各 $506/506$），但率级解读须按 R2421-A 剔除条件 $\mu_K=1$ 另行处理；同轮改两处正文。

'''
rep('### 11.2 撤回与勘误（引用旧值前必查）\n\n',
    '### 11.2 撤回与勘误（引用旧值前必查）\n\n' + S112, '11.2')

# ---- 9. 11.3 D-375 ----
D375 = r'''D-375（R2425-A）：Abel 求和 $\mu_K=\sum_jC_j(\pi_j-\pi_{j+1})$ 的支撑是 $j=0..n-1$ 而非 $j<K$；$\pi_K=\binom nK^{-1}>0$、$\pi_{K+1}=0$ 使 $j=K$ 项 $w_K=\binom nK^{-1}$ 非零，在 $\mu_K=1$ 退化类上截断会亏 $1/\binom nK$（$n=4,K=3$ 给 $3/4$ 对 $1$）。凡引用 R2413-A(i) 反射权重 $\pi_j-\pi_{j+1}=\binom{n-1-j}{E_0-1}/\binom nK$ 者须取 $j\le n-1$，并对 $j>K$ 令 $\binom{n-1-j}{E_0-1}=0$。

'''
rep('### 11.3 口径与实现踩坑（D 表精简）\n\n',
    '### 11.3 口径与实现踩坑（D 表精简）\n\n' + D375, '11.3')

# ---- 10. 11.6 review ----
REV = r'''R2425 弧：自审（顶刊审稿人标准，不使用子代理）。档次：中科院二区偏上的全称率级 no-go 加一处 statement fidelity 修正，不推进 $(U)$／$(L)$／P1a 完成；价值在把队首① 从「估 $\#\mathrm{Crit}$ 的率」按精确见证修正为「估带号差 $N_{\rm even}-N_{\rm odd}$ 的率级相消」，并把所需相消指数定量为 $\ge H(\kappa)$。硬伤：H1 平凡性（$\mu_K\le\sum_j\vert C_j\vert w_j\le\sum_jA_jw_j$ 是三角不等式，$\Delta_0=\{\varnothing\}$ 与 $w_0=1-\kappa$ 是定义级；增量只在 no-go、指数精确化与 fidelity 修正）；H2 定义域（$n\le7$、$m\le9$、$506$ 记录；$104$ 例 $\mu_K=1$ 退化类显式单列；$\mathbb Q$ 精确有理，无浮点入门）；H3 率级（$(L)$ 的 $\frac1n\log\mu_K\to-H(\kappa)$ 与相消指数 $\ge H(\kappa)$ 均条件于 $K/n\to\kappa$，未给带号差的任何 ER 率级界，标 `GAP`）；H4 必要性（no-go 只排除 $\sum_jA_jw_j$ 型非负载体绝对值上界，不排除其他带号载体、非二项核权重或全新坐标，不得写成「绝对值路线整族判死」）；H5 statement fidelity（不得由 $\mu_K=1$ 退化类、门全绿或对称化恒等式循环读出 $(L)$ 已证或已否；R2423-A／R2424-A 的退化类声明与实现不符已同轮改正）；H6 门覆盖（两主引擎同源于 $2^m$ 枚举；独立路径由 sympy 符号残差、直接 $\pi_j$ 与反射形式双算、Fraction 精确、显式截断亏量见证与 $12$ 项判别性 control 承担）；H7 文献（本轮无新库外检索，沿用 E-28／E-29 的 `UNVERIFIED` 登记，未把任何检索判断固化为前提）。升档路径：甲（最高价值）在 ER 2-核配置模型上给 $\sum_j(N_{\rm even}-N_{\rm odd})w_j$ 的带号率级双侧界；乙构造使 $N_{\rm even}-N_{\rm odd}$ 显式相消的规范配对（跨层而非逐层）；丙把相消指数 $\ge H(\kappa)$ 与 R2351-A 的 $\ge\log c$ 在零点／围道坐标对表；丁在 $n\le66$ 精确谱按 $\mu_K=1$ 剔除后定标带号差。改进以通过审查为准：H1–H7 已如实标注，未宣称 $(U)$／$(L)$／P1a 进展。

'''
rep('## 12 当前状态、依赖地图与下一步', REV + '## 12 当前状态、依赖地图与下一步', '11.6')

# ---- 11. delta fixed point ----
n1 = len(s.split('\n'))
b1 = len(s.encode('utf-8'))
DL = r'$(\Delta\text{行},\Delta B)$：+%d, +%d。' % (n1 - n0, b1 - b0)
assert s.count('@@DL@@') == 1
s = s.replace('@@DL@@', DL, 1)
for _ in range(6):
    n1 = len(s.split('\n'))
    b1 = len(s.encode('utf-8'))
    DL2 = r'$(\Delta\text{行},\Delta B)$：+%d, +%d。' % (n1 - n0, b1 - b0)
    if DL2 == DL:
        break
    assert s.count(DL) == 1
    s = s.replace(DL, DL2, 1)
    DL = DL2
print('DELTA', DL)

# ---- 12. atomic write + checks ----
tmp = DOC + '.r2425.tmp'
with io.open(tmp, 'w', encoding='utf-8', newline='') as f:
    f.write(s)
os.replace(tmp, DOC)
raw2 = io.open(DOC, 'rb').read()
s2 = raw2.decode('utf-8')
lines2 = s2.split('\n')
print('CHECK lines', len(lines2), 'bytes', len(raw2), 'pipes', s2.count('|'),
      'tabs', s2.count('\t'), 'CR', s2.count('\r'), 'BOM', raw2[:3] == b'\xef\xbb\xbf')
print('CHECK dollar odd lines', sum(1 for ln in lines2 if ln.count('$') % 2 == 1))
print('CHECK state lines',
      len(s2[s2.index('### 0.0 当前前线'):s2.index('### 0.1 对象与目标')].split('\n')) - 1)
print('CHECK maxR', max(int(x) for x in re.findall(r'R(\d{4})-A', s2)),
      'R2425', s2.count('R2425-A'), 'SHA', hashlib.sha256(raw2).hexdigest()[:16])
