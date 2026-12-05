# -*- coding: utf-8 -*-
"""Atomic writer for R2426-A: rate duality, cancellation depth, one-sided no-go."""
import io, os, shutil, hashlib, datetime, re, sys
sys.stdout.reconfigure(encoding='utf-8')

DOC = '随机图去环数.md'
raw = io.open(DOC, 'rb').read()
s = io.open(DOC, encoding='utf-8', newline='').read()
n0, b0 = len(s.split('\n')), len(raw)
sha0 = hashlib.sha256(raw).hexdigest()
bk = 'logs/backups/随机图去环数_pre-r2426_%s.md' % datetime.date.today().isoformat()
if not os.path.exists(bk):
    shutil.copy2(DOC, bk)
assert os.path.exists(bk) and hashlib.sha256(io.open(bk, 'rb').read()).hexdigest() == sha0
print('BACKUP OK', bk, sha0[:16])


def rep(old, new, tag):
    global s
    assert s.count(old) == 1, (tag, s.count(old))
    s = s.replace(old, new, 1)
    print('REPL', tag)


# ---- 1. state block ----
head = s.index('### 0.0 当前前线')
tail = s.index('### 0.1 对象与目标')
STATE = r'''### 0.0 当前前线

最新 R = R2426-A。P1a 未达成；$(U)$、$(L)$ 均未证；$\mathcal K$ 仍 `CONDITIONAL`。

R2425-A 修正 Abel 全支撑并证非负载体绝对值上界空洞；R2426-A 给 $\frac1n\log\pi_{\alpha n}=-\varphi(\alpha)$ 与 $\frac1n\log w_{\alpha n}=-\varphi(\alpha)+O(\frac{\log n}{n})$（$\varphi$ 为 R2411-A 率定位函数，Stirling 级全称恒等式），把 R2411-A 的率函数与二项核精确对接。

R2426-A 推出 $(L)\Rightarrow\max_j\vert C_j\vert w_j=e^{o(n)}$（层项 $\Theta(1)$ 量级），而 $\mu_K=\sum_jC_jw_j=e^{-H(\kappa)n+o(n)}$，故 $(L)$ 要求 $\Theta(n)$ 个 $\Theta(1)$ 量级带号层项精确相消，相消深度 $\Theta(n)$ 与 R2409-A(vi) 的截断深度 $\ge n-K$ 精确对齐；并证只控制 $\max\vert C_j\vert$ 或只控制 $\max w_j$ 的单侧估计不能交付 $(L)$。状态 `PROVED` 加 `COMPUTATIONALLY_VERIFIED` 加 `GAP`。

下一步：① 构造 $\Theta(n)$ 个层项 $C_jw_j$ 的双侧精确配对（跨层符号抵消，最高价值）；② 估 $T_n=\sum_j\vert C_j\vert w_j=\Theta(n)$ 与相消比 $\mu_K/T_n$ 的率级，给 $H(\kappa)$ 的显号载体；③ 把 $\tilde Q/(Z_B\text{ 基准})$ 写成显式有限和给 $\sigma_B(\beta)$ 的 $o(n)$ 相消判据；④ 在 $n\le66$ 精确谱按 $\mu_K=1$ 剔除退化类后定标 $T_n$ 与逐层量级；⑤ 重提 $\delta_{\rm H}\le C$ 的结构证明作为绕开公开猜想的独立入口。

主靶：$(L)$ 侧 GAP-11 的 $\Theta(n)$ 层项双侧精确相消。已证／已否：全称率恒等式 1 条、形式化 no-go 8 条、率级必要条件 2 条、statement fidelity 修正 2 处。机检边界：$n\le7$ 精确门 $522$ 实例、mpmath 大 $n\le10^4$ 的 $36$ 点、sympy 符号与 $40$ 位数值。文档统计：行数与字节数以文件系统实时统计为准；正文已越 $900000$ B 压缩阈值，压缩轮独立执行。

'''
s = s[:head] + STATE + s[tail:]
print('REPL state')

# ---- 2. R2426-A block ----
RB = r'''
**R2426-A（二项核率函数与 R2411-A 率定位函数的精确对偶、$(L)$ 相消深度 $\Theta(n)$ 与单侧率估计的形式化 no-go；状态 `PROVED` 加 `COMPUTATIONALLY_VERIFIED` 加 `GAP`）**：T 校准为队首① 的率级对象（从带号差定性相消改到逐层量级与项数的可判定形式，换量词而非同坐标加密）；对象为 $\kappa=K/n$、$\alpha=j/n$、$\pi_j=\binom{n-j}{K-j}/\binom nK$、$w_j=\pi_j-\pi_{j+1}$、$\varphi(x)=\int_0^x\log\frac{1-t}{\kappa-t}dt$（R2411-A(ii)）、$C_j$ 与 $T_n=\sum_{j=0}^{n-1}\vert C_j\vert w_j$；量词为 $0\le\alpha<\kappa<1$ 与一切 $K<n$ 有限简单图；定义域为 P1a 定义域（§0.4(d)），率级陈述条件于 $(L)$ 与 $K/n\to\kappa$（§2.3 仅 `COMPUTATIONALLY_VERIFIED`），无 surrogate gauge、无空腔读数入链，$\mu_K=1$ 退化类按 R2425-A 单列。
(i) 精确率对偶（`PROVED`-全称，Stirling 级；平凡性已声明）：记 $L(\alpha)=(1-\alpha)H(\frac{\kappa-\alpha}{1-\alpha})-H(\kappa)$、$\Phi(\alpha)=-(1-\alpha)\log(1-\alpha)+(\kappa-\alpha)\log(\kappa-\alpha)-\kappa\log\kappa$，则 $\frac{\mathrm dL}{\mathrm d\alpha}=-\frac{\mathrm d\Phi}{\mathrm d\alpha}=\log\frac{\kappa-\alpha}{1-\alpha}$、$L(0)=\Phi(0)=0$，故 $L+\Phi\equiv0$；Stirling 给 $\frac1n\log\pi_{\alpha n}=-\varphi(\alpha)+O(\frac{\log n}{n})$，且 $w_j/\pi_j=(1-\kappa)/(1-\alpha)=\Theta(1)$ 给 $\frac1n\log w_{\alpha n}=-\varphi(\alpha)+O(\frac{\log n}{n})$，$\varphi(\kappa)=H(\kappa)$。这是 Stirling 加二元熵的定义级重排（平凡），增量只在 (ii)--(iv)：R2411-A 的 $\varphi$ 首次与二项核 $\pi_j$ 精确对接，此前文档只把两者并列。
(ii) 相消深度与逐层量级（`PROVED`-推论，率级）：由 R2411-A(ii) 的 $(L)\Rightarrow\max_{j\ge j_0}\vert C_j\vert\ge e^{n\varphi(j_0/n)-O(\log n)}$ 与 (i) 的 $w_j=e^{-n\varphi(j/n)+O(\log n)}$，得 $(L)\Rightarrow\max_j\vert C_j\vert w_j=e^{O(\log n)}=e^{o(n)}$，即活跃层项 $C_jw_j$ 是 $\Theta(1)$ 量级；而 $\mu_K=\sum_jC_jw_j=e^{-H(\kappa)n+o(n)}$，故 $(L)$ 要求 $\Theta(n)$ 个 $\Theta(1)$ 量级带号层项精确相消到指数小。相消深度 $\Theta(n)$ 与 R2409-A(vi) 的「所需 Bonferroni 截断深度 $\ge n-K$」精确对齐；相消指数有可判定定义 $H(\kappa)=-\lim_n\frac1n\log\frac{\mu_K}{T_n}$，$T_n=\Theta(n)$。这把 $(L)$ 从「指数多带号项的次指数性」（R1747-A／R2349-A(iii)）精确化为「$\Theta(n)$ 个 $\Theta(1)$ 项的 $e^{-H(\kappa)n}$ 相消」。
(iii) 形式化 no-go（`PROVED`-率级）：任何只控制 $\max_j\vert C_j\vert$ 上界、或只控制 $\max_jw_j$ 上界的单侧估计都不能交付 $(L)$，因为乘积 $\vert C_j\vert w_j=\Theta(1)$ 需要跨层双侧精确配对；这与 R2425-A(ii) 的非负载体 $\sum_jA_jw_j$ 绝对值上界 no-go 互补（一个排除绝对值和上界，一个排除单侧率估计），二者共同把剩余义务压成「带号层项的双侧配对」。不得把本条写成「一切率级估计整族判死」。
(iv) 门与适用：`research/r2426/rate_duality.py`；`decycling_results/finiten/r2426_rate_duality.json`；`logs/r2426_rate_duality_run.log`。sympy 闭式残差 $0$（$\mathrm dL/\mathrm d\alpha-\log\frac{\kappa-\alpha}{1-\alpha}$）、$9$ 个有理点 $40$ 位数值残差最大 $2.59\times10^{-172}$、$\varphi(\kappa)-H(\kappa)=0$、$L(0)=\Phi(0)=0$；mpmath dps 50 的 `loggamma` 在 $\kappa\in\{0.6,0.7,0.8,0.9\}$、$n\in\{200,1000,10000\}$、$\alpha\in\{0.05,0.15,0.35\}$ 共 $36$ 点给 $\vert\frac1n\log\pi_{\alpha n}+\varphi(\alpha)\vert$ 最大 $1.11\times10^{-3}$ 且随 $n$ 下降（$200\to1000$ 降约 $5$ 倍），错解 $-\alpha\log\kappa$ 误差 $0.419$、同源符号翻转 mutation 最小误差 $1.08\times10^{-2}$；精确 Fraction 在 $522$ 记录上给 Abel 全支撑、$T_n\ge w_0$、$\mu_K\le T_n$ 各 $522/522$，相消比 $\frac{\mu_K}{T_n}\in[0.027,1]$；$10$ 项判别性 control 全判别。适用：$0<\alpha<\kappa<1$、$n\le7$ 有限门、大 $n$ 为解析 Stirling 而非 ER 抽样；$n\le7$ 的相消比只作 `HEURISTIC` 标度不入证明链；未给 $C_jw_j$ 的双侧配对证书，$(U)$／$(L)$／P1a 未证。
@@DL@@
'''
rep('### 2.5 三枚障碍与同源核', RB.lstrip('\n') + '\n### 2.5 三枚障碍与同源核', 'R2426 block')

# ---- 3. GAP-11 17th ----
G17 = r'''GAP-11 十七更新（R2426-A）：R2425-A 把义务定为带号差 $N_{\rm even}-N_{\rm odd}$ 的率级相消；R2426-A 给 $\frac1n\log\pi_{\alpha n}=-\varphi(\alpha)$ 与 $\frac1n\log w_{\alpha n}=-\varphi(\alpha)+O(\frac{\log n}{n})$，把 R2411-A 率定位函数与二项核精确对接，推出 $(L)\Rightarrow\max_j\vert C_j\vert w_j=e^{o(n)}$（层项 $\Theta(1)$ 量级）而 $\mu_K=e^{-H(\kappa)n+o(n)}$，故相消义务精确定为「$\Theta(n)$ 个 $\Theta(1)$ 量级带号层项的双侧精确配对，相消深度 $\Theta(n)$、相消指数 $H(\kappa)=-\lim_n\frac1n\log\frac{\mu_K}{T_n}$，$T_n=\sum_j\vert C_j\vert w_j=\Theta(n)$」；只控制 $\max\vert C_j\vert$ 或只控制 $\max w_j$ 的单侧估计判死。状态 `GAP`。

'''
rep('### 10.4 统一障碍', G17 + '### 10.4 统一障碍', 'GAP 17')

# ---- 4. queue head ----
OLDQ = '规则：每轮开工先读本节取队首；队首两轮无实质推进则写清障碍并降级、把下一项提为队首。当前队首（R2425-A 后'
assert s.count(OLDQ) == 1
i = s.index(OLDQ)
j = s.index('\n', i)
NEWQ = r'''规则：每轮开工先读本节取队首；队首两轮无实质推进则写清障碍并降级、把下一项提为队首。当前队首（R2426-A 后，T2 量词换靶：由带号差定性相消改为 $\Theta(n)$ 层项的双侧精确配对）：① 构造跨层符号配对使 $\sum_jC_jw_j$ 写成有限显号正和（或给形式化 no-go），直接交付 $(L)$ 的 $e^{-H(\kappa)n+o(n)}$ 相消（最高价值）；② 估 $T_n=\sum_j\vert C_j\vert w_j=\Theta(n)$ 与相消比 $\mu_K/T_n$ 的率级，给 $H(\kappa)$ 的显号载体；③ 把 $\tilde Q/(Z_B\text{ 基准})$ 写成显式有限和给 $\sigma_B(\beta)$ 的 $o(n)$ 相消判据（跨模型）；④ 在 $n\le66$ 精确谱按 $\mu_K=1$ 剔除退化类后定标 $T_n$ 与逐层量级；⑤ 重提 $\delta_{\rm H}\le C$ 的结构证明作为绕开公开猜想的第二入口，配 R2240-A 的 $\delta_{\rm H}=o(n/\log n)\Rightarrow(L)$。禁止再用全局 $\mu(0,1)+1=\chi$ 给 $C_j$ 显号（R2423-A(iv)）、Greene 型 $\mu$ 有界性（R2423-A(v)）、单维 Betti 显号（R2423-A(vi)）、冗余见证对合消去（R2424-A(iv)）、锥点可缩（R2424-A(v)）、规范匹配单一奇偶临界胞腔（R2424-A(vi)）、非负载体 $\sum_jA_jw_j$ 型绝对值上界（R2425-A(ii)）、截断 $j<K$ 的 Abel 求和（R2425-A(i)）、单侧 $\max\vert C_j\vert$ 或 $\max w_j$ 率估计（R2426-A(iii)），以及下列历史队首已列的全部禁止项。'''
s = s[:i] + NEWQ + s[j:]
print('REPL queue')

# ---- 5. 11.2 narrowing ----
S112 = r'''口径收窄（R2426-A）：R2425-A(iii) 把 $(L)$ 的相消指数写为 $\ge H(\kappa)$；R2426-A 给其精确定义 $H(\kappa)=-\lim_n\frac1n\log\frac{\mu_K}{T_n}$（$T_n=\sum_{j=0}^{n-1}\vert C_j\vert w_j=\Theta(n)$），并给逐层量级 $\vert C_j\vert w_j=\Theta(1)$、相消项数 $\Theta(n)$ 与相消深度 $\Theta(n)$（对齐 R2409-A(vi)）；R2411-A(ii) 率定位引理的 $\varphi$ 与二项核 $\pi_j$ 的精确对偶 $\frac1n\log\pi_{\alpha n}=-\varphi(\alpha)$ 属 Stirling 加二元熵的定义级重排（平凡），增量只在对接后的逐层量级与 no-go。R2425-A 的结论不受影响。

'''
rep('### 11.2 撤回与勘误（引用旧值前必查）\n\n',
    '### 11.2 撤回与勘误（引用旧值前必查）\n\n' + S112, '11.2')

# ---- 6. 11.6 review ----
REV = r'''R2426 弧：自审（顶刊审稿人标准，不使用子代理）。档次：中科院二区偏上的率级解析恒等式加一条形式化 no-go，不推进 $(U)$／$(L)$／P1a 完成；价值在把 R2411-A 的率定位函数 $\varphi$ 与二项核 $\pi_j$ 精确对接，并把 $(L)$ 的相消义务从「指数多带号项的次指数性」精确定为「$\Theta(n)$ 个 $\Theta(1)$ 层项的 $e^{-H(\kappa)n}$ 相消」。硬伤：H1 平凡性（$\frac1n\log\pi_{\alpha n}=-\varphi(\alpha)$ 是 Stirling 加二元熵的定义级重排，优先权让出；增量只能表述为对接后的逐层量级、项数、双侧配对 no-go 与相消指数的精确定义）；H2 率级（全部率陈述条件于 $(L)$ 与 $K/n\to\kappa$，$\varphi$ 与 $\pi_j$ 的对偶是解析 Stirling 恒等式、不是 ER 抽样结论；$n\le7$ 相消比 $[0.027,1]$ 仅 `HEURISTIC`）；H3 充分性（$\max_j\vert C_j\vert w_j=e^{o(n)}$ 是 $(L)$ 的必要条件，双侧配对证书未给，标 `GAP`，不得循环读作 $(L)$ 已证）；H4 必要性（单侧率估计 no-go 只排除只控 $\max\vert C_j\vert$ 或只控 $\max w_j$ 的形态，不排除跨层双侧配对、非二项核权重或全新坐标，不得写成「一切率级估计整族判死」）；H5 门覆盖（sympy 闭式残差 $0$、$9$ 点 $40$ 位残差 $2.59\times10^{-172}$、mpmath `loggamma` 大 $n$ 的 $36$ 点、精确 Fraction $522$ 记录、$10$ 项判别性 control 含同源符号翻转；大 $n$ 点是解析 Stirling 而非 ER 图样本）；H6 文献（本轮无新库外检索，沿用 E-28／E-29 的 `UNVERIFIED` 登记，未把任何检索判断固化为前提）；H7 statement fidelity（不得由门全绿、$36$ 点误差下降或 $\mu_K=1$ 退化类读数循环读出 $(L)$ 已证或已否；R2425-A／R2424-A 的必要条件与本弧推论相容而非互斥）。升档路径：甲（最高价值）构造 $\Theta(n)$ 个层项 $C_jw_j$ 的跨层双侧精确配对，把 $\mu_K$ 写成有限显号正和；乙在 ER 2-核配置模型上严格估 $T_n$ 与 $\mu_K/T_n$ 的率，给 $H(\kappa)$ 的显号载体；丙把相消指数 $H(\kappa)$ 与 R2351-A 的 $\ge\log c$、R2392-A(iii) 的 $\gamma_{\rm alg}$ 在零点／围道坐标对表；丁在 $n\le66$ 精确谱按 $\mu_K=1$ 剔除退化类后定标 $T_n$ 与逐层量级。改进以通过审查为准：H1–H7 已如实标注，未宣称 $(U)$／$(L)$／P1a 进展。

'''
rep('## 12 当前状态、依赖地图与下一步', REV + '## 12 当前状态、依赖地图与下一步', '11.6')

# ---- 7. delta ----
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

# ---- 8. atomic write + checks ----
tmp = DOC + '.r2426.tmp'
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
      'R2426', s2.count('R2426-A'), 'SHA', hashlib.sha256(raw2).hexdigest()[:16])
