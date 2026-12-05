# -*- coding: utf-8 -*-
"""Apply R2322-A (no-go for ab+ac+bc>=ne; Gram identity; deficit target) atomically."""
import io, os, shutil, time

P = r'D:\Users\15272\Desktop\AI4MATH\随机图去环数.md'
B = r'D:\Users\15272\Desktop\AI4MATH\logs\backups\decycling_before_r2322_' + time.strftime('%Y%m%d_%H%M%S') + '.md'
shutil.copy2(P, B)
s = io.open(P, 'r', encoding='utf-8', newline='').read()
old_lines = s.count('\n'); old_len = len(s.encode('utf-8'))

block = r'''**R2322-A（$ab+ac+bc\succeq ne$ 的精确否证、Gram--Lagrange 恒等式与亏量靶；COMPUTATIONALLY_VERIFIED 加 no-go）**：探针头：$\mathcal G=T_{\rm c}\succeq_{\rm coeff}0$（取自 §0.0 的 $\mathcal K$），对象 = 类计数多项式的乘积分解，量词 = 每图每度，定义域 = 九个具名图，状态 `COMPUTATIONALLY_VERIFIED` 加结构恒等式；$\mathcal P_1$ = 最短充分条件是否成立；$\mathcal P_2$ = 失败后亏量的精确载体。
**R2322-A(i)（短路线判否；精确）**：由 $T_{\rm c}=ab+ac+bc+c^2+cn-ne$，若 $ab+ac+bc\succeq_{\rm coeff}ne$ 则 $\mathcal K$ 立即成立（$c^2,cn$ 皆非负）。该不等式在八图失败：亏量 $D_m=ne-(ab+ac+bc)$ 的非零段为 $K_4$ 的度 $3$：$1$；$K_5$ 的 $3,4,5$：$2,22,50$；$K_6$ 的 $3$--$7$：$3,72,657,2\,592,3\,888$；$Q_3$ 的 $5$--$11$：$1,20,158,655,1\,555,2\,067,1\,224$；$W_5$ 的 $5,6,7$：$3,13,17$；$W_4$ 的 $4,5$：$2,5$；$K_{3,3}$ 的 $3$--$7$：$3,36,162,324,243$；Petersen 的 $6$--$15$：$6,118,1\,082,6\,074,22\,986,60\,838,112\,922,142\,530,112\,048,42\,400$。仅 $C_5$ 取等（$D\equiv0$）。
**R2322-A(ii)（Gram--Lagrange 恒等式；PROVED-恒等式）**：以 $\{F\}$ 为 $t^{|F|/2}$ 加权的正交基，令 $x=\sum_{F\in A}[F]$、$y=\sum_{F\in B}[F]$，其中 $A=\{n,b,c\}$、$B=\{n,a,c\}$。则 $\langle x,x\rangle=Z_A$、$\langle y,y\rangle=Z_B$、$\langle x,y\rangle=n+c$，Lagrange 恒等式 $Z_AZ_B=(n+c)^2+\Vert x\wedge y\Vert^2$ 给出逐系数恒等式$$Z_AZ_B=(n+c)^2+W_1,\qquad W_1=n(a+b)+ab+ac+bc=\sum_{\{F,G\}\in\mathcal E}t^{\vert F\vert+\vert G\vert}\succeq_{\rm coeff}0,$$$\mathcal E$ 为「一者在 $A\triangle B$、一者在 $B\triangle A$ 或一者在 $A\cap B$、一者在 $(A\triangle B)\cup(B\triangle A)$ 之外」的交叉对；等价地 $T_{\rm c}=c^2+cn-D$，$D:=ne-(ab+ac+bc)$。$W_1$ 是显号平方和，故 $\mathcal K$ 的全部残余恰是单条亏量不等式 $D\preceq_{\rm coeff}c(c+n)$。
**R2322-A(iii)（新靶与边界）**：$D\preceq c(c+n)$ 与 $T_{\rm c}\succeq0$ 逐字等价，但把困难集中在 $D$ 的组合解释上；$c(c+n)$ 是单个乘积，其非负性显然。下一步：(a) 给 $D$ 的组合计数解释（哪些 $(n,e)$ 对未被 $(a,b),(a,c),(b,c)$ 覆盖）；(b) 在 $c(c+n)$ 内找匹配。本条只否证短路线，不否证 $\mathcal K$；门：`research/r2313/sufficient_ne.py`。
(Δ行 +6, ΔB PLACEHOLDER)
'''
anchor = '(Δ行 +9, ΔB +2972)\n'
assert s.count(anchor) == 1
s = s.replace(anchor, anchor + block)

# status
i0 = s.index('### 0.0'); i1 = s.index('### 0.1', i0); seg = s[i0:i1]
start = seg.index('最新 R = R2321-A'); end = seg.index('文档统计：'); end2 = seg.index('\n', end)
new_status = (
 '最新 R = R2322-A：**短路线 $ab+ac+bc\\succeq ne$ 被八图精确否证（亏量 $D=ne-(ab+ac+bc)$ 非零段已列）；Gram--Lagrange 恒等式 $Z_AZ_B=(n+c)^2+W_1$ 给出 $\\mathcal K$ 的等价单条亏量靶 $D\\preceq c(c+n)$**。'
 '顶层 $T_{2n-4}=c^2$ 与 R2318/R2319 证明链不变。P1a 未达成；$(U)$ 未动。\n\n'
 '结论：$\\mathcal K$ 的全部残余被压成 $D\\preceq_{\\rm coeff}c(c+n)$ 一条；短路线（忽略 $c^2+cn$）判否。$\\mathcal K$ 无一般证明。\n\n'
 '下一步（唯一）：① 给 $D=ne-(ab+ac+bc)$ 的组合计数解释并在 $c(c+n)$ 中找匹配；② 若①两轮无纸面推进，回 R2312-A(iv) 的 $\\partial\'$ 与紧化；③ 低优先：$(U)$ 的 F24 余项定号、Cao 条件化 $\\theta$、$\\bar\\pi$ 与 $\\mathcal D$。\n\n'
 '文档统计：唯一权威 `随机图去环数.md`；每轮按 §0.5 追加。禁止整篇重写、禁清单与字节差分写入 R 块末；`doc_guard.py` 与指纹四查。'
)
seg2 = seg[:start] + new_status + seg[end2:]
s = s[:i0] + seg2 + s[i1:]

# queue
import re as _re
_m = _re.search(r'当前队首（2026-11-06，R[0-9]{4}-A 后）[^\n]*', s)
assert _m is not None
q_line = _m.group(0)
q_new = ('当前队首（2026-11-06，R2322-A 后）：① 亏量 $D=ne-(ab+ac+bc)$ 的组合计数解释与 $D\\preceq c(c+n)$ 的匹配证书；'
 '② 若①两轮无纸面推进，回 R2312-A(iv) 的 $\\partial\'$ 与紧化边界成对；③ 低优先：$(U)$ 的 F24 余项定号、Cao 条件化 $\\theta$、$\\bar\\pi$ 与 $\\mathcal D$。'
 '两项两轮无实质推进则回到 $(L)$ 的层熵律。历史分层路线保留如下，不再作为主攻。')
s = s.replace(q_line, q_new, 1)

# 11.6 review
i3 = s.index('R2321 弧审稿结论'); i4 = s.index('\n', i3)
review = ('\nR2322 弧审稿结论（顶刊审稿人对抗审查，增量）。档次：一条精确否证（短路线）加一条 Gram--Lagrange 恒等式，把 $\\mathcal K$ 的残余压成单条亏量不等式；属瓶颈刻画级增量，不含 P1a 定理。'
 '硬伤：① 否证只在九图（$C_5$ 取等），但已足以杀死「忽略 $c^2+cn$」的证明形态；② $W_1$ 的交叉对描述须逐类核对 $(A\\triangle B)$ 语义；③ $D\\preceq c(c+n)$ 是等价改写，不是新证据；'
 '④ 亏量数值为精确整数门，须脚本复跑；⑤ 不得把 $W_1\\succeq0$ 读作 $T_{\\rm c}\\succeq0$ 已证。升档路径：① $D$ 的组合解释；② 在 $c(c+n)$ 内的匹配；③ 独立复核顶层链后升 `PROVED`。')
s = s[:i4] + review + s[i4:]

tmp = P + '.tmp'
io.open(tmp, 'w', encoding='utf-8', newline='\n').write(s)
os.replace(tmp, P)
dl = s.count('\n') - old_lines; db = len(s.encode('utf-8')) - old_len
s = s.replace('(Δ行 +6, ΔB PLACEHOLDER)', '(Δ行 +%d, ΔB +%d)' % (dl, db))
io.open(P, 'w', encoding='utf-8', newline='\n').write(s)
print('OLD', old_lines, old_len, 'NEW', s.count('\n'), len(s.encode('utf-8')), 'delta', s.count('\n')-old_lines, len(s.encode('utf-8'))-old_len)
print('pipes', s.count('|'), 'dollars_even', s.count('$') % 2 == 0, 'ctrl_new', [(i,ord(c)) for i,c in enumerate(s) if ord(c)<32 and c!='\n'][:6])
