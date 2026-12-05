# -*- coding: utf-8 -*-
"""Apply R2318-A (top-shell square identity) atomically."""
import io, os, shutil, time, re

P = r'D:\Users\15272\Desktop\AI4MATH\随机图去环数.md'
B = r'D:\Users\15272\Desktop\AI4MATH\logs\backups\decycling_before_r2318_' + time.strftime('%Y%m%d_%H%M%S') + '.md'
shutil.copy2(P, B)
s = io.open(P, 'r', encoding='utf-8', newline='').read()
old_lines = s.count('\n'); old_len = len(s.encode('utf-8'))

block = r'''**R2318-A（顶层壳精确平方恒等式 $T_{2n-4}(H)=c_{n-2}(H)^2$；PROOF_CANDIDATE 加精确门）**：探针头：$\mathcal G=T_{\rm c}\succeq_{\rm coeff}0$（均匀 $t$、单图、内点，取自 §0.0 的 $\mathcal K$），对象 = 顶层壳 $m=2n-4$ 的森林对，量词 = 每连通图与每三终端，定义域 = 连通（多重）图，状态 `PROOF_CANDIDATE`；$\mathcal P_1$ = 顶层系数的平方结构；$\mathcal P_2$ = 向一般度壳的推广接口。
**R2318-A(i)（恒等式与证明骨架；PROOF_CANDIDATE）**：设 $m=2n-4$ 为 $T_{\rm c}$ 的最高次。记 $a,b,c$ 为恰两分量的森林数，其中两终端同分量、第三终端分离（$a$：$u\sim v$；$b$：$v\sim w$；$c$：$u\sim w$），$n_3$ 为三分量且三终端互异的森林数，$\tau$ 为生成树数（顶层壳上分别取 $n-2,n-2,n-2,n-3,n-1$ 条边）。则$$T_{2n-4}=(b+c)(a+c)-n_3\tau=c^2,\qquad\text{等价地}\qquad ab+ac+bc=n_3\tau.$$ 骨架：$n_3=\det L[V\setminus\{u,v,w\}]$、$\tau=\det L[r]$（矩阵—森林定理）；对 $D=\mathrm{diag}(\mathbf 1_u,\mathbf 1_v,\mathbf 1_w)$，Schur 分解给 $\det(L+tD)=\det L_{SS}\det(tI_3+K)$，$K$ 为三终端 Dirichlet--Neumann 矩阵，故 $n_3=\det L_{SS}$ 且 $e_2(K)=3\tau/n_3$；三角形等效电导 $p,q,r$ 下 $e_2(K)=3(pq+qr+rp)$，而有效电阻 $x=R_{uv},y=R_{vw},z=R_{uw}$ 给 $Q:=xy+yz+zx-(x+y+z)^2/4=1/(pq+qr+rp)=3/e_2(K)=n_3/\tau$；又两森林—电阻恒等式给 $a=\tau(y+z-x)/2$、$b=\tau(x+z-y)/2$、$c=\tau(x+y-z)/2$，故 $ab+ac+bc=\tau^2Q=n_3\tau$。
**R2318-A(ii)（精确门；整数）**：九个具名图（$K_4,K_5,K_6,Q_3,W_4,W_5,C_5,K_{3,3}$、Petersen）上 $T_{2n-4}=c^2$ 逐位成立，值为 $16,625,46656,6400,144,1089,1,729,160000$（平方根 $4,25,216,80,12,33,1,27,400$）；$340$ 个随机图（$n=5..8$、$m\le15$）上 $ab+ac+bc=n_3\tau$ 零违例；另 $36$ 个随机图上用 $\mathrm{pinv}(L)$ 独立复核 $Q=n_3/\tau$、$c=\tau(S-z)$、$ab+ac+bc=n_3\tau$ 三者零违例。门：`research/r2313/topcoef_probe.py`、`topshell_gate.py`、`topshell_resistance.py`。
**R2318-A(iii)（边界与关系）**：恒等式只对连通 $H$ 陈述（$\tau>0$）；$H\setminus\{u,v,w\}$ 不连通时 Schur 步须以 $L+\varepsilon I$ 或加小电导的极限处理，尚未写成正文，故整体标 `PROOF_CANDIDATE`。与 R1898-A 的平方和靶一致：顶层壳恰是单平方 $c^2$，这是 $\Delta=\sum_i t^{a_i}(1+t)^{b_i}P_i^2$ 形态在 $T_{\rm c}$ 顶层的首个无条件实例；不证明其余壳，也不构成 $\mathcal K$ 的证明。
(Δ行 +7, ΔB PLACEHOLDER)
'''
anchor = '(Δ行 +11, ΔB +4907)\n'
assert s.count(anchor) == 1
s = s.replace(anchor, anchor + block)

# status block
i0 = s.index('### 0.0'); i1 = s.index('### 0.1', i0); seg = s[i0:i1]
start = seg.index('最新 R = R2317-A'); end = seg.index('文档统计：'); end2 = seg.index('\n', end)
new_status = (
 '最新 R = R2318-A：**顶层壳精确平方恒等式 $T_{2n-4}(H)=c_{n-2}(H)^2$，等价 $ab+ac+bc=n_3\\tau$**（连通 $H$；`PROOF_CANDIDATE`）。'
 '证明骨架经矩阵—森林定理、三终端 Schur 分解 $\\det(L+tD)=\\det L_{SS}\\det(tI_3+K)$、$e_2(K)=3\\tau/n_3$ 与有效电阻 $Q=n_3/\\tau$ 闭合；'
 '九具名图（$K_4..$Petersen）与 $340$ 随机图（$n=5..8$）整数零违例，$36$ 图电阻三式独立复核零违例。缺口：$L_{SS}$ 奇异时的极限步未写。P1a 未达成；$(U)$ 未动。\n\n'
 '结论：$T_{\\rm c}$ 的顶层壳是单平方 $c^2$，与 R1898-A 的平方和靶一致；十二图逐度匹配证书（R2317-A）仍只覆盖有限图。$\\mathcal K$ 仍无一般证明。\n\n'
 '下一步（唯一）：① 写全 $L_{SS}$ 奇异时的极限步与两条经典引理的完整引用，把 R2318-A 升为 `PROVED`；② 把顶层恒等式推进到次顶层 $m=2n-5$（预期为两平方项之和）；③ 若②两轮无纸面推进，回 R2312-A(iv) 的 $\\partial\'$ 与紧化；④ 低优先：$(U)$ 的 F24 余项定号、Cao 条件化 $\\theta$、$\\bar\\pi$ 与 $\\mathcal D$。\n\n'
 '文档统计：唯一权威 `随机图去环数.md`；每轮按 §0.5 追加。禁止整篇重写、禁清单与字节差分写入 R 块末；`doc_guard.py` 与指纹四查。'
)
seg2 = seg[:start] + new_status + seg[end2:]
s = s[:i0] + seg2 + s[i1:]

# queue
q_old = s[s.index('当前队首（2026-11-06，R2317-A 后）'):]
q_end = q_old.index('\n'); q_line = q_old[:q_end]
q_new = ('当前队首（2026-11-06，R2318-A 后）：① 完成 R2318-A 的 $L_{SS}$ 奇异极限步与经典引理引用（升 `PROVED`）；'
 '② 顶层恒等式推到次顶层 $m=2n-5$（预期两平方项之和）；③ 若②两轮无纸面推进，回 R2312-A(iv) 的 $\\partial\'$ 与紧化边界成对；'
 '④ 低优先：$(U)$ 的 F24 余项定号、Cao 条件化 $\\theta$、$\\bar\\pi$ 与 $\\mathcal D$。'
 '两项两轮无实质推进则回到 $(L)$ 的层熵律。历史分层路线保留如下，不再作为主攻。')
s = s.replace(q_line, q_new, 1)

# 11.6 review
i3 = s.index('R2317 弧审稿结论'); i4 = s.index('\n', i3)
review = ('\nR2318 弧审稿结论（顶刊审稿人对抗审查，增量）。档次：顶层壳精确平方恒等式 $T_{2n-4}=c^2$ 是 $T_{\\rm c}\\succeq0$ 的首个全图无条件结构定理候选，'
 '把顶层从"系数级不等式"升为"平方恒等式"，属结构定理级增量；若 $L_{SS}$ 奇异极限步闭合，可作短讯发表，但不推进 P1a 的 $(U)$ 半边。'
 '硬伤：① 两条经典引理（两森林—电阻恒等式、矩阵—森林定理）尚未在正文给引用与量词；② $H\\setminus\\{u,v,w\\}$ 不连通时 Schur 步无效，须极限处理；'
 '③ 多项图只证 $\\tau>0$；④ 次顶层及以上未动，不得由顶层平方外推整族；⑤ 电阻三式复核用浮点 `pinv`，与整数门互为独立路径但不是证明。'
 '升档路径：① 补齐两条经典引理与奇异极限；② 次顶层 $m=2n-5$ 的两平方分解；③ 把顶层结论接入 R1898-A 的平方和格式。改进以通过审查为准。')
s = s[:i4] + review + s[i4:]

# write with delta
tmp = P + '.tmp'
io.open(tmp, 'w', encoding='utf-8', newline='\n').write(s)
os.replace(tmp, P)
dl = s.count('\n') - old_lines; db = len(s.encode('utf-8')) - old_len
s = s.replace('(Δ行 +7, ΔB PLACEHOLDER)', '(Δ行 +%d, ΔB +%d)' % (dl, db))
io.open(P, 'w', encoding='utf-8', newline='\n').write(s)
print('OLD', old_lines, old_len, 'NEW', s.count('\n'), len(s.encode('utf-8')), 'delta', s.count('\n')-old_lines, len(s.encode('utf-8'))-old_len)
print('pipes', s.count('|'), 'dollars_even', s.count('$') % 2 == 0, 'ctrl', [(i,ord(c)) for i,c in enumerate(s) if ord(c)<32 and c!='\n'][:5])
