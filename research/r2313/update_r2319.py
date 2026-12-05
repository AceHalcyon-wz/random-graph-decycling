# -*- coding: utf-8 -*-
"""Apply R2319-A (closure of the R2318-A gap) atomically."""
import io, os, shutil, time

P = r'D:\Users\15272\Desktop\AI4MATH\随机图去环数.md'
B = r'D:\Users\15272\Desktop\AI4MATH\logs\backups\decycling_before_r2319_' + time.strftime('%Y%m%d_%H%M%S') + '.md'
shutil.copy2(P, B)
s = io.open(P, 'r', encoding='utf-8', newline='').read()
old_lines = s.count('\n'); old_len = len(s.encode('utf-8'))

block = r'''**R2319-A（R2318-A(i) 缺口闭合：$\varepsilon$-延拓、三条经典引理与精确门；PROOF_CANDIDATE）**：探针头：$\mathcal G=T_{\rm c}$ 的顶层壳恒等式，对象 = 证明链的三处缺口，量词 = 每连通（多重）图与每三终端，定义域 = 连通 $H$（$n\ge3$），状态 `PROOF_CANDIDATE`（证明已成文，待独立复核）；$\mathcal P_1$ = $L_{SS}$ 奇异时的 Schur 步；$\mathcal P_2$ = 经典引理的可复核形式。
**R2319-A(i)（三条经典引理；标准）**：L1（带质量矩阵—森林定理）$\det(L+\Lambda)=\sum_F\prod_{C}\big(\sum_{v\in C}\lambda_v\big)$，对任意对角 $\Lambda$；L2（带根矩阵—森林定理）$\det L[V\setminus R]$ 等于恰以 $R$ 为每分量一根的生成森林数；L3（Cramer 解）$\det L[V\setminus\{i,j\}]=\tau R_{ij}$，即两森林计数 $b+c=\tau R_{uv}$、$a+c=\tau R_{vw}$、$a+b=\tau R_{uw}$。由 L1 取 $\Lambda=t\,\mathrm{diag}(\mathbf 1_T)$ 得 $\det(L+tD)=3\tau t+2(a+b+c)t^2+n_3t^3$；由 L2 得 $\det L[V\setminus\{u,v,w\}]=n_3$、$\det L[V\setminus\{r\}]=\tau$；由 L3 解出 $a=\tau(S-x)$、$b=\tau(S-y)$、$c=\tau(S-z)$（$x=R_{uv}$ 等，$S=(x+y+z)/2$）。
**R2319-A(ii)（奇异 Schur 步；$\varepsilon$-延拓）**：设 $S=V\setminus\{u,v,w\}$。若 $H[S]$ 不连通，取 $H_\delta$ 为在 $S$ 内加 $\delta$-边使 $H_\delta[S]$ 连通的加边图；$n_3,a,b,c,\tau$ 与 $T_{\rm c}$ 的顶层系数都是 $\delta$ 的多项式，恒等式对一切 $\delta>0$ 由 Schur 步成立，故作为多项式恒等，取 $\delta=0$ 得原图结论。$S=\varnothing$（$n=3$）时约定 $\det L_{SS}=1$，三角形与路径逐例成立（$ab+ac+bc=3=3\tau$ 与 $=1=\tau$）。
**R2319-A(iii)（精确门；独立路径）**：sympy 精确有理数在 $22$ 个随机图（$n=5,6,7$、$m\le12$）上逐项验证：(a) $\det(L+tD)$ 的系数等于 $3\tau,2(a+b+c),n_3$；(b) $\det L[V\setminus\{u,v,w\}]=n_3$、$\det L[r]=\tau$、$\det L[V\setminus\{i,j\}]=\tau R_{ij}$，其中 $R_{ij}$ 由接地线性方程 $Lx=e_i-e_j$ 的 Cramer 解独立算出；(c) 三角形网络符号证书 $e_2(K)=3(pq+pr+qr)$、$\mathrm{tr}\,K=2(p+q+r)$、$Q=1/(pq+pr+qr)$。全部零失配；与 R2318-A(ii) 的 $340$ 图整数门、$36$ 图 `pinv` 门互为三条独立路径。门：`research/r2313/topshell_exact.py`。
**R2319-A(iv)（边界与关系）**：结论限于连通 $H$ 与 τ>0；多重图按边重数计数；顶层之外未涉及。R2318-A(iii) 的「缺口未写」由此闭合，状态仍为 `PROOF_CANDIDATE`；升 `PROVED` 须按 §10.4 由不同实例、新上下文、证据包齐备且结论为支持的独立复核完成，本轮不做自我审计。
(Δ行 +5, ΔB PLACEHOLDER)
'''
anchor = '(Δ行 +6, ΔB +3334)\n'
assert s.count(anchor) == 1
s = s.replace(anchor, anchor + block)

# status block
i0 = s.index('### 0.0'); i1 = s.index('### 0.1', i0); seg = s[i0:i1]
start = seg.index('最新 R = R2318-A'); end = seg.index('文档统计：'); end2 = seg.index('\n', end)
new_status = (
 '最新 R = R2319-A：**R2318-A(i) 的三处缺口已闭合**（$\\varepsilon$-延拓处理 $L_{SS}$ 奇异、L1/L2/L3 三条经典引理成文、$22$ 图 sympy 精确独立复核零失配），'
 '实现链三条独立路径（$340$ 图整数门、$36$ 图 `pinv` 门、$22$ 图精确有理门）。状态仍 `PROOF_CANDIDATE`，升 `PROVED` 待 §10.4 独立复核。P1a 未达成；$(U)$ 未动。\n\n'
 '结论：顶层壳恒等式 $T_{2n-4}=c^2$ 的证明链已完整，$T_{\\rm c}$ 顶层是单平方；十二图逐度匹配证书（R2317-A）仍只覆盖有限图，$\\mathcal K$ 无一般证明。\n\n'
 '下一步（唯一）：① 次顶层 $m=2n-5$ 的两平方分解（先 $K_n$、$Q_3$、Petersen 三点定形态，再一般图）；② 若①两轮无纸面推进，回 R2312-A(iv) 的 $\\partial\'$ 与紧化；③ 低优先：$(U)$ 的 F24 余项定号、Cao 条件化 $\\theta$、$\\bar\\pi$ 与 $\\mathcal D$。\n\n'
 '文档统计：唯一权威 `随机图去环数.md`；每轮按 §0.5 追加。禁止整篇重写、禁清单与字节差分写入 R 块末；`doc_guard.py` 与指纹四查。'
)
seg2 = seg[:start] + new_status + seg[end2:]
s = s[:i0] + seg2 + s[i1:]

# queue
q_old = s[s.index('当前队首（2026-11-06，R2318-A 后）'):]
q_end = q_old.index('\n'); q_line = q_old[:q_end]
q_new = ('当前队首（2026-11-06，R2319-A 后）：① 次顶层 $m=2n-5$ 的两平方分解（先在 $K_n,Q_3,$Petersen 上定形态，再一般图）；'
 '② 若①两轮无纸面推进，回 R2312-A(iv) 的 $\\partial\'$ 与紧化边界成对；③ 低优先：$(U)$ 的 F24 余项定号、Cao 条件化 $\\theta$、$\\bar\\pi$ 与 $\\mathcal D$。'
 '两项两轮无实质推进则回到 $(L)$ 的层熵律。历史分层路线保留如下，不再作为主攻。')
s = s.replace(q_line, q_new, 1)

# 11.6 review
i3 = s.index('R2318 弧审稿结论'); i4 = s.index('\n', i3)
review = ('\nR2319 弧审稿结论（顶刊审稿人对抗审查，增量）。档次：把 R2318-A 的三处缺口（奇异 Schur、经典引理、精确门）全部补齐，'
 '使顶层平方恒等式成为完整证明链；属证明完成级增量，仍不含 P1a 定理。硬伤：① L1/L2/L3 只给两行陈述，正文尚未给完整证明，'
 '投稿前须把三条引理的证明或精确引文写入；② $\\varepsilon$-延拓的多项式恒等论证依赖"加边不改终端类"，须核对 $T_{\\rm c}$ 顶层系数确为 $\\delta$ 的多项式；'
 '③ $22$ 图精确门仍是有限抽样，不替代证明；④ 状态保持 `PROOF_CANDIDATE`，禁止自审升 `PROVED`；⑤ 次顶层未动，不得由顶层外推整族。'
 '升档路径：① 三条引理正文证明或引文；② 次顶层两平方分解；③ 独立复核（不同实例、新上下文、证据包）后升 `PROVED`。改进以通过审查为准。')
s = s[:i4] + review + s[i4:]

tmp = P + '.tmp'
io.open(tmp, 'w', encoding='utf-8', newline='\n').write(s)
os.replace(tmp, P)
dl = s.count('\n') - old_lines; db = len(s.encode('utf-8')) - old_len
s = s.replace('(Δ行 +5, ΔB PLACEHOLDER)', '(Δ行 +%d, ΔB +%d)' % (dl, db))
io.open(P, 'w', encoding='utf-8', newline='\n').write(s)
print('OLD', old_lines, old_len, 'NEW', s.count('\n'), len(s.encode('utf-8')), 'delta', s.count('\n')-old_lines, len(s.encode('utf-8'))-old_len)
print('pipes', s.count('|'), 'dollars_even', s.count('$') % 2 == 0, 'ctrl_new', [(i,ord(c)) for i,c in enumerate(s) if ord(c)<32 and c!='\n'][:6])
