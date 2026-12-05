# -*- coding: utf-8 -*-
"""Atomic writer for R2427-A: binomial-layer no-go, in-place target re-ranking, E-30, review."""
import io, os, shutil, hashlib, datetime, re, sys
sys.stdout.reconfigure(encoding='utf-8')

DOC = '随机图去环数.md'
raw = io.open(DOC, 'rb').read()
s = io.open(DOC, encoding='utf-8', newline='').read()
n0, b0 = len(s.split('\n')), len(raw)
sha0 = hashlib.sha256(raw).hexdigest()
bk = 'logs/backups/随机图去环数_pre-r2427_%s.md' % datetime.date.today().isoformat()
if not os.path.exists(bk):
    shutil.copy2(DOC, bk)
assert os.path.exists(bk) and hashlib.sha256(io.open(bk, 'rb').read()).hexdigest() == sha0
print('BACKUP OK', bk, sha0[:16])


def rep(old, new, tag):
    global s
    assert s.count(old) == 1, (tag, s.count(old))
    s = s.replace(old, new, 1)
    print('REPL', tag)


# ---- 1. fix R2426-A(ii) obligation sentence (same-round correction) ----
rep('相消义务精确定为「$\\Theta(n)$ 个 $\\Theta(1)$ 量级带号层项的双侧精确配对，相消深度 $\\Theta(n)$、相消指数 $H(\\kappa)=-\\lim_n\\frac1n\\log\\frac{\\mu_K}{T_n}$，$T_n=\\sum_j\\vert C_j\\vert w_j=\\Theta(n)$」；只控制 $\\max\\vert C_j\\vert$ 或只控制 $\\max w_j$ 的单侧估计判死。',
    '逐层量级与深度诊断成立，但相消义务按 R2427-A 收窄为「$N_K$ 的图依赖结构」：该层相消在 $N_k$ 坐标由 $(1-1)^{K-k}$ 逐层自动完成，跨层双侧配对是二项反演投影的坐标伪影；相消指数 $H(\\kappa)=-\\lim_n\\frac1n\\log\\frac{\\mu_K}{T_n}$ 与 $T_n=\\sum_j\\vert C_j\\vert w_j=\\Theta(n)$ 保留为诊断量。只控制 $\\max\\vert C_j\\vert$ 或只控制 $\\max w_j$ 的单侧估计判死。',
    'R2426 ii')

# ---- 2. state block ----
head = s.index('### 0.0 当前前线')
tail = s.index('### 0.1 对象与目标')
STATE = r'''### 0.0 当前前线

最新 R = R2427-A。P1a 未达成；$(U)$、$(L)$ 均未证；$\mathcal K$ 仍 `CONDITIONAL`。

R2426-A 给 $\frac1n\log\pi_{\alpha n}=-\varphi(\alpha)$ 与层项 $\vert C_j\vert w_j=\Theta(1)$、相消深度 $\Theta(n)$；R2427-A 证二项反演内层 $\Sigma_k=\binom{n-k}{K-k}(1-1)^{K-k}=\delta_{k,K}$，故 $\mu_K=\frac1{\binom nK}\sum_kN_k\Sigma_k=\frac{N_K}{\binom nK}$ 中每个 $k<K$ 层贡献精确为 0，跨层双侧配对是坐标伪影。

R2427-A 由此排除队首① 字面路线，并显式重估主次靶：R2423–R2426 的拓扑组合／率对偶坐标降级为诊断工具，主攻改回 $N_K$ 的图依赖整数性／$k\ge s_{\min}$ 高阶约束与跨模型 $\sigma_B(\beta)$ 的 $o(n)$ 相消。状态 `PROVED` 加 `COMPUTATIONALLY_VERIFIED` 加 `GAP`。

下一步：① 把 $N_k$ 整数性／$k\ge s_{\min}$ 高阶图依赖约束写成 $N_K$ 的内点显号证书，并在 R2421-A 共轭族上验证不成立；② 把 $\tilde Q/(Z_B\text{ 基准})$ 写成显式有限和给 $\sigma_B(\beta)$ 的 $o(n)$ 相消判据；③ 在 $n\le66$ 精确谱按 $\mu_K=1$ 剔除退化类后定标 $N_K$ 与 $T_n$；④ 重提 $\delta_{\rm H}\le C$ 的结构证明作为绕开公开猜想的第二入口；⑤ 用 R2426-A 的率对偶作诊断而非主攻。

主靶：$(L)$ 侧 GAP-11 的 $N_K$ 图依赖结构。已证／已否：率恒等式 2 条、形式化 no-go 9 条、statement fidelity 修正 3 处。机检边界：$n\le12$ 的 $54$ 个 $(n,K)$ 精确枚举、$522$ 实例、mpmath 大 $n\le10^4$。文档统计：行数与字节数以文件系统实时统计为准；正文已越 $900000$ B 压缩阈值，压缩轮独立执行。

'''
s = s[:head] + STATE + s[tail:]
print('REPL state')

# ---- 3. R2427-A block ----
RB = r'''
**R2427-A（二项反演内层的逐层精确零和、跨层配对为坐标伪影的形式化 no-go 与主次靶重估；状态 `PROVED` 加 `COMPUTATIONALLY_VERIFIED` 加 `GAP`）**：T 校准为对队首① 的判别性检验（换坐标到 $N_k$ 而非同坐标加密）；对象为 $N_k$（整数 pf 计数，$k\le K$）、$c_j$、$\pi_j=\binom{n-j}{K-j}/\binom nK$、$\mu_K=N_K/\binom nK$、$\Sigma_k=\sum_{j=k}^{K}(-1)^{j-k}\binom{n-k}{j-k}\binom{n-j}{K-j}$；量词为一切 $K<n$ 有限简单图与一切 $0\le k\le K$；定义域为 P1a 定义域（§0.4(d)），无 surrogate gauge、无空腔读数入链，$\mu_K=1$ 退化类按 R2425-A 单列。
(i) 逐层精确零和（`PROVED`-全称，平凡性已声明）：由因子分解 $\binom{n-k}{j-k}\binom{n-j}{K-j}=\binom{n-k}{K-k}\binom{K-k}{j-k}$ 得 $\Sigma_k=\binom{n-k}{K-k}(1-1)^{K-k}=\delta_{k,K}$；配 R2414-A(i) 的 $c_j=\sum_{k\le j}N_k(-1)^{j-k}\binom{n-k}{j-k}$，交换求和给 $\mu_K=\sum_jc_j\pi_j=\frac1{\binom nK}\sum_{k\le K}N_k\Sigma_k=\frac{N_K}{\binom nK}$，即每个 $k<K$ 层的贡献逐 $k$ 精确为 0，仅 $k=K$ 层留存。这是 $(1-1)^m$ 加二项因子分解的定义级重排（平凡），增量只在 (ii)--(iv)。
(ii) 形式化 no-go（`PROVED`-全称）：R2426-A 把 $(L)$ 的相消义务定位为「$\Theta(n)$ 个 $\vert C_j\vert w_j=\Theta(1)$ 层项的双侧精确配对」；本条证该相消在 $N_k$ 坐标已由 $(1-1)^{K-k}$ 逐层自动完成，跨层配对不改变到 $(L)$ 的距离，是二项反演投影的坐标伪影。故队首① 字面路线排除（此前未排除），剩余义务重新定位为 $N_K$ 的图依赖结构：整数性或 $k\ge s_{\min}$ 高阶约束（R2409-A(x)／R2421-A）。精确见证 `er_n6_c3_s11_1`（$n=6,K=5,k=2$）给 $\Sigma_2$ 的展开 $[4,-12,12,-4]$、和 $0$；$n=6,K=4$ 给 $\Sigma=[0,0,0,0,1]$。
(iii) 主次靶重估（显式登记，证据驱动）：R2423-A／R2424-A 的拓扑组合坐标与 R2425-A／R2426-A 的率对偶坐标全部恒等式与 no-go 仍真，但降级为**诊断工具**；主攻改回 $N_K$ 的图依赖结构与跨模型 $\sigma_B(\beta)$ 的 $o(n)$ 相消（§0.0 与 §10.5 同轮改写）。不得把本条读作「R2423–R2426 的结论被推翻」，也不得由 $\mu_K=N_K/\binom nK$ 循环读出 $(L)$ 已证：该恒等式是 $\mu_K$ 的定义重述，$(L)$ 仍需 $N_K=e^{o(n)}$。
(iv) 门与适用：`research/r2427/binomial_layer.py`；`decycling_results/finiten/r2427_binomial_layer.json`；`logs/r2427_binomial_layer_run.log`。sympy 因子残差 $0$ 与交错和 $0$；$n=4..12$ 共 $54$ 个 $(n,K)$ 精确整数枚举 $\Sigma_k=\delta_{k,K}$ 全过；精确 Fraction 在 $522$ 记录上给 $\mu_K$ 由 $N_k$ 层重建、每个 $k<K$ 层为零、$c_j$ 二项反演、$\mu_K=\sum_jc_j\pi_j$ 四引擎各 $522/522$；$9$ 项判别性 control 全判别（含接收 $1$ 正确解、拒绝 $6$ 个故意错解与 $2$ 项同源 mutation）。适用：有限简单图、$n\le12$ 恒等式门、$522$ 记录 $n\le7$；no-go 只排除「跨层双侧配对」这一具体路线，不排除 $N_k$ 坐标内的新证书、跨模型载体或其他量词；率级陈述条件于 $K/n\to\kappa$；未给 $N_K$ 的显号证书，$(U)$／$(L)$／P1a 未证。
@@DL@@
'''
rep('### 2.5 三枚障碍与同源核', RB.lstrip('\n') + '\n### 2.5 三枚障碍与同源核', 'R2427 block')

# ---- 4. GAP-11 18th ----
G18 = r'''GAP-11 十八更新（R2427-A）：R2426-A 把义务定为 $\Theta(n)$ 个 $\Theta(1)$ 层项的双侧精确配对；R2427-A 证二项反演内层 $\Sigma_k=\delta_{k,K}$，故每个 $k<K$ 层贡献精确为 0、$\mu_K=N_K/\binom nK$，跨层配对是坐标伪影、该路线判死。剩余义务重新定位为「$N_K$ 的图依赖整数性／$k\ge s_{\min}$ 高阶约束的内点显号证书」与「跨模型 $\sigma_B(\beta)$ 的 $o(n)$ 相消判据」；R2423–R2426 的坐标降为诊断工具。状态 `GAP`。

'''
rep('### 10.4 统一障碍', G18 + '### 10.4 统一障碍', 'GAP 18')

# ---- 5. queue head ----
OLDQ = '规则：每轮开工先读本节取队首；队首两轮无实质推进则写清障碍并降级、把下一项提为队首。当前队首（R2426-A 后'
assert s.count(OLDQ) == 1
i = s.index(OLDQ)
j = s.index('\n', i)
NEWQ = r'''规则：每轮开工先读本节取队首；队首两轮无实质推进则写清障碍并降级、把下一项提为队首。当前队首（R2427-A 后，主次靶重估：R2423–R2426 的拓扑组合／率对偶坐标降为诊断工具，主攻改回 $N_K$ 图依赖结构与跨模型税）：① 把 $N_k$ 整数性／$k\ge s_{\min}$ 高阶图依赖约束写成 $N_K$ 的内点显号证书，并在 R2421-A 共轭族上验证不成立（最高价值）；② 把 $\tilde Q/(Z_B\text{ 基准})$ 写成显式有限和给 $\sigma_B(\beta)$ 的 $o(n)$ 相消判据；③ 在 $n\le66$ 精确谱按 $\mu_K=1$ 剔除退化类后定标 $N_K$、$T_n$ 与逐层量级；④ 重提 $\delta_{\rm H}\le C$ 的结构证明（度序近简并层数 $\tau$ 判据）作为绕开公开猜想的第二入口，配 R2240-A 的 $\delta_{\rm H}=o(n/\log n)\Rightarrow(L)$；⑤ 用 R2426-A 的 $\frac1n\log\pi_{\alpha n}=-\varphi(\alpha)$ 率对偶诊断新证书的量级，不作主攻。禁止再用全局 $\mu(0,1)+1=\chi$ 给 $C_j$ 显号（R2423-A(iv)）、Greene 型 $\mu$ 有界性（R2423-A(v)）、单维 Betti 显号（R2423-A(vi)）、冗余见证对合消去（R2424-A(iv)）、锥点可缩（R2424-A(v)）、规范匹配单一奇偶临界胞腔（R2424-A(vi)）、非负载体 $\sum_jA_jw_j$ 型绝对值上界（R2425-A(ii)）、截断 $j<K$ 的 Abel 求和（R2425-A(i)）、单侧 $\max\vert C_j\vert$ 或 $\max w_j$ 率估计（R2426-A(iii)）、跨层双侧配对（R2427-A(ii)），以及下列历史队首已列的全部禁止项。'''
s = s[:i] + NEWQ + s[j:]
print('REPL queue')

# ---- 6. 11.2 old->new ----
S112 = r'''旧值→替代（R2427-A）：§0.0 与 §10.5 队首① 原写「构造 $\Theta(n)$ 个层项 $C_jw_j$ 的双侧精确配对，把 $\mu_K$ 写成有限显号正和」；替代为「该配对是二项反演投影的坐标伪影：由 $\Sigma_k=\binom{n-k}{K-k}(1-1)^{K-k}=\delta_{k,K}$，每个 $k<K$ 层贡献精确为 0，$\mu_K=N_K/\binom nK$，剩余义务是 $N_K$ 的图依赖整数性／高阶约束」，同轮原位改写 §0.0、§10.5、R2426-A(ii) 与 GAP-11，不保留旧段落作历史。R2423–R2426 的全部恒等式与 no-go 仍真，只降级为诊断工具。

'''
rep('### 11.2 撤回与勘误（引用旧值前必查）\n\n',
    '### 11.2 撤回与勘误（引用旧值前必查）\n\n' + S112, '11.2')

# ---- 7. 11.4 E-30 ----
E30 = r'''E-30 库外先例（R2427-A，查询词 = maximum induced pseudoforest count subexponential random graph feedback vertex set asymptotic constant rigorous proof 2026；signed expansion with exact cancellation binomial inversion）：arXiv:2611.02548v1（Mengyang Wu、Minghao Wang，2026-11-02，cs.DS，27 页）在 Boolean tensor contraction hypothesis 下给一般图 FVS 全尺寸分布的确定性亚指数计数算法，摘要确含「whole-edge forest identity: signed expansion with exact cancellation」「coefficientwise cancellation preserves the forest identity within each tested object class」「binomial inversion recovers multiplicities」；可迁移者仅**验证格式**（带号展开的逐类系数级相消、二项反演恢复重数、判别性 control 需按 tested object class 分层），与本项目 $\Sigma_k=\delta_{k,K}$、$c_j\leftrightarrow N_k$ 反演、D-371 森林限制同型。不可迁移其数学结论：该文是算法时间界，文档 §3.6 M14 已判「算法时间界对计数界零信息，$2^{o(n)}$ 可算与计数 $=e^{o(n)}$ 逻辑独立」；且不含 ER 去环数、$(U)$／$(L)$、Bethe 自由能或 Kahn $k=2$。未核原文全文，标 `UNVERIFIED`，不入证明链、不写入判死清单、不固化为拒绝某方向的前提。

'''
rep('### 11.4 错误案例（E 表）\n\n',
    '### 11.4 错误案例（E 表）\n\n' + E30, '11.4')

# ---- 8. 11.6 review ----
REV = r'''R2427 弧：自审（顶刊审稿人标准，不使用子代理）。档次：中科院二区偏上的坐标级 no-go 加主次靶重估，不推进 $(U)$／$(L)$／P1a 完成；价值在由 $\Sigma_k=\delta_{k,K}$ 证明 R2426-A 定位的「跨层双侧配对」是二项反演投影的坐标伪影，并把义务重新定位到 $N_K$ 的图依赖结构。硬伤：H1 平凡性（$\Sigma_k=\binom{n-k}{K-k}(1-1)^{K-k}$ 是二项因子分解加 $(1-1)^m$ 的定义级恒等式，$\mu_K=N_K/\binom nK$ 是定义重述；增量只能表述为坐标伪影判定、队首 no-go 与主次靶重估）；H2 定义域（$n\le12$ 的 $54$ 个 $(n,K)$ 恒等式门、$522$ 记录 $n\le7$、精确整数与 Fraction，无浮点入门）；H3 statement fidelity（不得由 $\mu_K=N_K/\binom nK$ 或门全绿循环读出 $(L)$ 已证，$(L)$ 仍需 $N_K=e^{o(n)}$；不得把本条读作 R2423–R2426 结论被推翻，它们只降级为诊断工具）；H4 必要性（no-go 只排除「跨层双侧配对」这一具体路线，不排除 $N_k$ 坐标内的新证书、跨模型载体或其他量词）；H5 门覆盖（sympy 符号残差 $0$、$54$ 点精确枚举、$522$ 记录四引擎、显式见证 $[4,-12,12,-4]$ 与 $[0,0,0,0,1]$、$9$ 项判别性 control 含同源 mutation）；H6 文献（E-30 为摘要级 `UNVERIFIED`，只迁移验证格式，算法时间界结论不可迁移）；H7 主次靶重估的证据充分性（重估由一条全称恒等式驱动，但未给 $N_K$ 新证书，故只改主攻方向、不宣称距离缩短的完成）。升档路径：甲（最高价值）把 $N_k$ 整数性／$k\ge s_{\min}$ 高阶约束写成 $N_K$ 的内点显号证书并在共轭族上验证不成立；乙把 $\tilde Q/(Z_B\text{ 基准})$ 写成显式有限和给 $\sigma_B(\beta)$ 的 $o(n)$ 相消判据；丙在 $n\le66$ 精确谱按 $\mu_K=1$ 剔除退化类后定标 $N_K$ 与 $T_n$；丁把 R2426-A 率对偶用作新证书量级的诊断。改进以通过审查为准：H1–H7 已如实标注，未宣称 $(U)$／$(L)$／P1a 进展。

'''
rep('## 12 当前状态、依赖地图与下一步', REV + '## 12 当前状态、依赖地图与下一步', '11.6')

# ---- 9. delta ----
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

# ---- 10. atomic write + checks ----
tmp = DOC + '.r2427.tmp'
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
      'R2427', s2.count('R2427-A'), 'SHA', hashlib.sha256(raw2).hexdigest()[:16])
