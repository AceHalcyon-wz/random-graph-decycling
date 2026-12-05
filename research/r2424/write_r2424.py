# -*- coding: utf-8 -*-
"""Single atomic writer for R2424-A: one R block, in-place state block, queue/GAP/review updates."""
import io, os, shutil, hashlib, datetime, sys
sys.stdout.reconfigure(encoding='utf-8')

DOC = '随机图去环数.md'
raw = io.open(DOC, 'rb').read()
s = io.open(DOC, encoding='utf-8', newline='').read()
n0, b0 = len(s.split('\n')), len(raw)
sha0 = hashlib.sha256(raw).hexdigest()

bk = 'logs/backups/随机图去环数_pre-r2424_%s.md' % datetime.date.today().isoformat()
if not os.path.exists(bk):
    shutil.copy2(DOC, bk)
assert os.path.exists(bk) and hashlib.sha256(io.open(bk, 'rb').read()).hexdigest() == sha0
print('BACKUP OK', bk, sha0[:16])


def rep(old, new, tag):
    global s
    assert s.count(old) == 1, (tag, s.count(old))
    s = s.replace(old, new, 1)
    print('REPL', tag)


# ---------------- 1. in-place state block ----------------
head = s.index('### 0.0 当前前线')
tail = s.index('### 0.1 对象与目标')
STATE = r'''### 0.0 当前前线

最新 R = R2424-A。P1a 未达成；$(U)$、$(L)$ 均未证；$\mathcal K$ 仍 `CONDITIONAL`。

R2423-A 把见证超图部分和写成 $C_j=-\tilde\chi(\Delta_j)$、给首个负号的 $\tilde\beta_0$ 唯一承载，并证全局 $\mu_{L^+}(\hat0,\hat1)\equiv0$；R2424-A 在 $\Delta_\bullet$ 上构造规范离散 Morse 匹配，给有限显号和 $C_j=N_{\rm even}-N_{\rm odd}$、Morse 界 $\vert C_j\vert\le\#\mathrm{Crit}(\Delta_j)$，并把率定位引理升成临界胞腔数的指数下界必要条件。

R2424-A 另给三条形式化 no-go（冗余见证对合不封闭、区间复形无锥点、临界胞腔奇偶不可分离），并把 GAP-11 剩余义务改写为可判定率级量 $\max_j\#\mathrm{Crit}(\Delta_j)$。状态 `PROVED` 加 `COMPUTATIONALLY_VERIFIED` 加 `CONDITIONAL` 加 `GAP`。

下一步：① 在 ER 2-核配置模型上估 $\#\mathrm{Crit}(\Delta_j)$ 的率（换量词到率级组合量，检验新必要条件）；② 把 $\tilde Q/(Z_B\text{ 基准})$ 写成显式有限和给 $\sigma_B(\beta)$ 的 $o(n)$ 相消判据；③ 在 $n\le66$ 精确谱按 $\mu_K=1$ 剔除退化类后定标临界胞腔与相消预算；④ 重提 $\delta_{\rm H}\le C$ 的结构证明作为绕开公开猜想的独立入口；⑤ 把 $N_k$ 整数性写成内点显号证书。

主靶：$(L)$ 侧 GAP-11 的临界胞腔率级必要条件；已连续两轮落在拓扑组合坐标，下一弧须换到率级或跨模型量词（T2 坐标饱和登记）。已证／已否：全称恒等式 2 条、形式化 no-go 6 条、率级必要条件 1 条。机检边界：$n\le7$、$m\le9$ Betti 门、$m\le7$ 无环性显式检验、$522$ 实例与 $3134$ 层。文档统计：行数与字节数以文件系统实时统计为准；正文已越 $900000$ B 压缩阈值，压缩轮独立执行。

'''
s = s[:head] + STATE + s[tail:]
print('REPL state block')

# ---------------- 2. R2424-A block ----------------
RB = r'''
**R2424-A（分层复形的规范离散 Morse 匹配、临界胞腔有限显号和与三条形式化 no-go；状态 `PROVED` 加 `COMPUTATIONALLY_VERIFIED` 加 `CONDITIONAL` 加 `GAP`）**：T 校准为队首① 的匹配构造（与 R2423-A 的 Betti 坐标不同对象：临界胞腔而非同调群）；对象为 R2423-A 的 $\Delta_j=\{\mathcal T\subseteq\mathcal W:\vert\cup\mathcal T\vert\le j\}$、按见证掩码全序 $v_1<\cdots<v_m$ 的初等坍缩匹配 $\mathcal M$（逐顶点把未匹配面 $\mathcal T$ 与 $\mathcal T\cup\{v_i\}$ 配对，$\mathcal T\cup\{v_i\}$ 仍为未匹配面者）、临界胞腔集 $\mathrm{Crit}(\Delta_j)$；量词为一切 $K<n$ 有限简单图与一切 $j\le n$；定义域为 P1a 定义域（§0.4(d)），$\mu_K=1$ 退化类显式剔除，$\mathbb Q$ 系数，无 surrogate gauge、无空腔读数入链。
(i) 有限显号和（`PROVED`-全称，平凡性已声明）：配对消去成对相反号的胞腔，故 $C_j=\sum_{\mathcal T\in\mathrm{Crit}(\Delta_j)}(-1)^{\vert\mathcal T\vert}=N_{\rm even}-N_{\rm odd}$，其中 $N_{\rm even}=\#\{\mathcal T\in\mathrm{Crit}:\vert\mathcal T\vert\ \text{偶}\}$；这是 Forman 离散 Morse 定理加 Euler 交错的定义级重排（平凡），增量只在 (ii)--(vi)。由 $N_{\rm even}+N_{\rm odd}=\#\mathrm{Crit}$ 立得 $\vert C_j\vert\le\#\mathrm{Crit}(\Delta_j)$（平凡）。
(ii) Morse 界与无环性（`COMPUTATIONALLY_VERIFIED`）：$\sum_k\tilde\beta_k(\Delta_j)\le\#\mathrm{Crit}(\Delta_j)$ 在 $3134$ 个（图，层）上零违例；匹配的有向 Forman 图显式无环检验 $3080$ 层（$m\le7$）零环，$m>7$ 记计算上限；临界胞腔对面数的平均压缩比 $0.7076$（$n\le7$ 有限门，率级未验）。
(iii) 率级必要条件（新，`CONDITIONAL` 于 $(L)$ 与 $K/n\to\kappa$）：由 R2411-A(ii) 的 $(L)\Rightarrow\max_{j\ge j_0}\vert C_j\vert\ge e^{n\varphi(j_0/n)-O(\log n)}$（$\varphi(\kappa)=H(\kappa)$）与 (i) 的 $\vert C_j\vert\le\#\mathrm{Crit}(\Delta_j)$，得 $(L)\Rightarrow\max_j\#\mathrm{Crit}(\Delta_j)\ge e^{n\varphi(j_0/n)-O(\log n)}$；逆否给出可判定攻击面：在同一条件集下，若 whp $\max_j\#\mathrm{Crit}(\Delta_j)=e^{o(n)}$ 则 $(L)$ 不成立。GAP-11 剩余义务由「同调带号和的率级相消」精确定为「临界胞腔数的率级：指数增长为 $(L)$ 必要、亚指数为 $(L)$ 否证」；这是必要条件，不得循环读作 $(L)$ 已证或已否。
(iv) 形式化 no-go 甲（`PROVED`-精确见证）：冗余见证对合 $\mathcal T\mapsto\mathcal T\triangle\{W_i\}$ 在纤维 $\mathcal F(S)=\{\mathcal T\subseteq\mathcal W:\cup\mathcal T=S\}$ 上不封闭，故「以冗余见证对合消去全部交错项」整族判死；最小见证 $n=5$、$m=3$、$\mathcal W=\{1111,10111,11011\}$、$S=V$ 给三个见证全冗余（去掉任一个其余仍并成 $S$）而 $\mu_L(\hat0,S)=2\ne0$，$\mathcal F(S)=\{3,5,6,7\}$（子族位掩码）上对合失败 $6$ 次。
(v) 形式化 no-go 乙（`PROVED`-精确见证）：区间复形 $\mathcal I(S)=\{\mathcal T\subseteq\mathcal W_S:\cup\mathcal T\subsetneq S\}$ 一般无锥点、不可缩；同一 $n=5$ 见证给 $\vert\mathcal I(S)\vert=4$、$\tilde\chi(\mathcal I(S))=2$、锥点集为空，故「cone／collapse 到一点给 $\mu=0$」整族判死。
(vi) 形式化 no-go 丙（`PROVED`-精确见证）：临界胞腔维数奇偶不可分离；`er_n7_c3_s13_4` 在 $j=5$ 给 $\#\mathrm{Crit}=5$、$N_{\rm even}=3$、$N_{\rm odd}=2$、$C_5=1$，故「把 $\Delta_j$ 配对到只剩单一奇偶临界胞腔」的证书在该规范匹配族内不存在，队首① 的「维数奇偶可判定」须按 (i) 的 $N_{\rm even}-N_{\rm odd}$ 差值读。
门：`research/r2424/morse_critical.py`；`decycling_results/finiten/r2424_morse_critical.json`；`logs/r2424_morse_run.log`。$506$ 记录乘 $3134$ 层，$C_j=N_{\rm even}-N_{\rm odd}$ 恒等式 $3134/3134$、Morse 界 $\sum_k\tilde\beta_k\le\#\mathrm{Crit}$ 与 $\vert C_j\vert\le\#\mathrm{Crit}$ 各 $3134/3134$；独立引擎为精确 $\mathbb Q$ 边界矩阵秩、显式有向环检验、全 $2^m$ 枚举与 $8$ 项判别性 control（接收 $1$ 正确解、拒绝 $6$ 个故意错解与 $2$ 项同源 mutation，$8/8$ 判别）；三条 no-go 均带显式见证。适用：有限简单图、$n\le7$、$m\le9$、$m>16$ 未扫；三条 no-go 只排除所列具体对合／锥点／规范匹配族，不排除其他 Morse 函数或纯组合配对；$0.7076$ 压缩比是有限门读数、`HEURISTIC`，不入证明链。未给 $(U)$／$(L)$／P1a 结论。
@@DL@@
'''
rep('### 2.5 三枚障碍与同源核', RB.lstrip('\n') + '\n### 2.5 三枚障碍与同源核', 'R2424 block')

# ---------------- 3. GAP-11 fifteenth update ----------------
G15 = r'''GAP-11 十五更新（R2424-A）：R2423-A 把义务定为分层 Betti 带号和在二项核下的相消；R2424-A 的规范离散 Morse 匹配给 $C_j=N_{\rm even}-N_{\rm odd}$ 与 $\vert C_j\vert\le\#\mathrm{Crit}(\Delta_j)$，配 R2411-A(ii) 率定位引理得 $(L)$ 的必要条件 $\max_j\#\mathrm{Crit}(\Delta_j)\ge e^{n\varphi(j_0/n)-O(\log n)}$（条件于 $K/n\to\kappa$），逆否给出可判定否证面「临界胞腔数亚指数则 $(L)$ 不成立」。剩余义务精确定为「估 $\#\mathrm{Crit}(\Delta_j)$ 在 ER 2-核配置模型上的率」；三条 no-go（冗余见证对合、锥点可缩、单一奇偶临界胞腔）不得读作拓扑组合证书整族判死。状态 `GAP`。

'''
rep('### 10.4 统一障碍', G15 + '### 10.4 统一障碍', 'GAP-11 15th')

# ---------------- 4. queue head: switch branch (T2 saturation) ----------------
OLDQ = '规则：每轮开工先读本节取队首；队首两轮无实质推进则写清障碍并降级、把下一项提为队首。当前队首（R2423-A 后）：'
assert s.count(OLDQ) == 1
i = s.index(OLDQ)
j = s.index('\n', i)
NEWQ = r'''规则：每轮开工先读本节取队首；队首两轮无实质推进则写清障碍并降级、把下一项提为队首。当前队首（R2424-A 后，T2 坐标饱和换分支：连续两轮落在 crosscut／Morse 拓扑组合坐标，本轮起主攻量词换到率级组合量与跨模型税）：① 在 ER 2-核配置模型上估 $\#\mathrm{Crit}(\Delta_j)$ 的 $\frac1n\log$ 率，检验 R2424-A(iii) 的必要条件是否可满足（最高价值，直接对准 $(L)$ 的可判定否证面）；② 把 $\tilde Q/(Z_B\text{ 基准})$ 写成显式有限和给 $\sigma_B(\beta)$ 的 $o(n)$ 相消判据（跨模型）；③ 在 $n\le66$ 精确谱按 $\mu_K=1$ 剔除退化类后定标 $\#\mathrm{Crit}(\Delta_j)$、$C_j$ 与相消预算 $\sum_{j>s_{\min}}c_j$；④ 重提 $\delta_{\rm H}\le C$ 的结构证明（度序近简并层数 $\tau$ 判据）作为绕开公开猜想的第二入口，配 R2240-A 的 $\delta_{\rm H}=o(n/\log n)\Rightarrow(L)$；⑤ 把 $N_k$ 整数性写成内点显号证书。禁止再用全局 $\mu(0,1)+1=\chi$ 给 $C_j$ 显号（R2423-A(iv)）、Greene 型 $\mu$ 有界性（R2423-A(v)）、单维 Betti 显号（R2423-A(vi)）、冗余见证对合消去（R2424-A(iv)）、锥点可缩（R2424-A(v)）、规范匹配单一奇偶临界胞腔（R2424-A(vi)），以及下列历史队首已列的全部禁止项。'''
s = s[:i] + NEWQ + s[j:]
print('REPL queue head')

# ---------------- 5. 11.2 old->new ----------------
S112 = r'''旧值→替代（R2424-A）：§0.0 与 §10.5 队首① 原写「给 $\Delta_\bullet$ 构造规范离散 Morse 匹配，使临界胞腔的维数奇偶可判定」；替代为「匹配已构造且给出 $C_j=N_{\rm even}-N_{\rm odd}$ 的有限显号和，但临界胞腔奇偶一般不可分离（R2424-A(vi) 显式见证），符号由 $N_{\rm even}-N_{\rm odd}$ 的差值承载，率级义务改写为 $\#\mathrm{Crit}(\Delta_j)$ 的指数下界必要条件」，同轮原位改写 §0.0 与 §10.5，不保留旧段落作历史。R2423-A 全部结论不受影响。

'''
rep('### 11.2 撤回与勘误（引用旧值前必查）\n\n',
    '### 11.2 撤回与勘误（引用旧值前必查）\n\n' + S112, '11.2')

# ---------------- 6. 11.4 external precedent ----------------
E29 = r'''E-29 库外先例（R2424-A，查询词 = discrete Morse matching critical cells Möbius function sign Euler characteristic union lattice Greene theorem shellable）：Forman 离散 Morse 定理与 Chari 的无环匹配对应（arXiv:0812.1165v1 Thm 2.1、arXiv:2504.15729v1 Thm 2.3）、Babson–Hersh 的字典序匹配给「$\mu$ 等于 Morse 数交错和」（arXiv:math/0311265v2 摘要）确含被归属结果；只可迁移**证书／验证格式**（有限显号和、临界胞腔计数、无环性检验），不可迁移其数学结论（$\Pi_n/S_\lambda$ 的同伦型等）；与本课题 ER 去环数、$(U)$／$(L)$、Bethe 自由能无交集。标 `UNVERIFIED`、不入证明链、不写入判死清单。

'''
rep('### 11.4 错误案例（E 表）\n\n', '### 11.4 错误案例（E 表）\n\n' + E29, '11.4')

# ---------------- 7. 11.6 adversarial review ----------------
REV = r'''R2424 弧：自审（顶刊审稿人标准，不使用子代理）。档次：中科院二区固定图精确证书加三条形式化 no-go 加一条率级必要条件，不推进 $(U)$／$(L)$／P1a 完成；价值在把队首① 的「临界胞腔奇偶可判定」按显式见证修正为 $N_{\rm even}-N_{\rm odd}$ 差值，并把 $(L)$ 的瓶颈改写成可判定的临界胞腔率级量。硬伤：H1 平凡性（$C_j=N_{\rm even}-N_{\rm odd}$ 与 $\vert C_j\vert\le\#\mathrm{Crit}$ 是 Forman 定理加 Euler 交错的定义级重排，优先权让出；增量只能表述为 no-go、率级必要条件与瓶颈改写）；H2 定义域（$n\le7$、$m\le9$、无环性只 $m\le7$ 的 $3080$ 层显式检验、$m>16$ 未扫、$\mathbb Q$ 系数、$\mu_K=1$ 退化类剔除）；H3 率级（(iii) 条件于 $(L)$ 与 $K/n\to\kappa$，未给 $\#\mathrm{Crit}$ 在 ER 2-核上的任何率级界，标 `CONDITIONAL` 加 `GAP`；$0.7076$ 压缩比是 $n\le7$ 有限门读数，不得外推）；H4 必要非充分（指数下界是 $(L)$ 的必要条件，逆否否证面须与接触假设同时成立，不得读作 $(L)$ 已证或已否）；H5 门覆盖（$506$ 记录以 $n\le5$ 全图为主，两主引擎同源于 $2^m$ 枚举；独立路径由精确 $\mathbb Q$ 秩、显式有向环检验、主动见证与 $8$ 项判别性 control 承担）；H6 必要性（三条 no-go 只排除冗余见证对合、锥点可缩、规范匹配单一奇偶三条具体路线，不得写成「离散 Morse 整族判死」）；H7 优先权（Forman／Chari／Babson–Hersh 标准格式，E-29 已登记，摘要级标 `UNVERIFIED`）；H8 statement fidelity（不得由对称化恒等式循环读出 $(L)$ 已证，不得把门全绿、$3134/3134$ 或压缩比读作证明）。升档路径：甲（最高价值）在 ER 2-核配置模型上给 $\#\mathrm{Crit}(\Delta_j)$ 的 $\frac1n\log$ 双侧率界，直接检验 R2424-A(iii)；乙给出非规范 Morse 函数使临界胞腔数显著少于规范匹配并给率级上界；丙把临界胞腔奇偶计数差接 $\sigma_B(\beta)$ 的 $o(n)$ 相消判据；丁在 $n\le66$ 精确谱按 $\mu_K=1$ 剔除退化类后定标临界胞腔增长阶。改进以通过审查为准：H1–H8 已如实标注，未宣称 $(U)$／$(L)$／P1a 进展；T2 坐标饱和已登记并在 §10.5 换到率级／跨模型量词。

'''
rep('## 12 当前状态、依赖地图与下一步', REV + '## 12 当前状态、依赖地图与下一步', '11.6')

# ---------------- 8. delta fixed point ----------------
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

# ---------------- 9. atomic write + four checks ----------------
tmp = DOC + '.r2424.tmp'
with io.open(tmp, 'w', encoding='utf-8', newline='') as f:
    f.write(s)
os.replace(tmp, DOC)
raw2 = io.open(DOC, 'rb').read()
s2 = raw2.decode('utf-8')
lines2 = s2.split('\n')
print('CHECK lines', len(lines2), 'bytes', len(raw2), 'pipes', s2.count('|'),
      'tabs', s2.count('\t'), 'CR', s2.count('\r'), 'BOM', raw2[:3] == b'\xef\xbb\xbf')
print('CHECK dollar parity odd lines', sum(1 for ln in lines2 if ln.count('$') % 2 == 1))
print('CHECK state lines',
      len(s2[s2.index('### 0.0 当前前线'):s2.index('### 0.1 对象与目标')].split('\n')) - 1)
print('CHECK anchors R2424-A', s2.count('R2424-A'), 'maxR', max(
    [int(x) for x in __import__('re').findall(r'R(\d{4})-A', s2)]))
print('SHA', hashlib.sha256(raw2).hexdigest()[:16])
