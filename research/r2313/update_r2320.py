# -*- coding: utf-8 -*-
"""Apply R2320-A (second-top shell values; naive square-extension no-go) atomically."""
import io, os, shutil, time, re

P = r'D:\Users\15272\Desktop\AI4MATH\随机图去环数.md'
B = r'D:\Users\15272\Desktop\AI4MATH\logs\backups\decycling_before_r2320_' + time.strftime('%Y%m%d_%H%M%S') + '.md'
shutil.copy2(P, B)
s = io.open(P, 'r', encoding='utf-8', newline='').read()
old_lines = s.count('\n'); old_len = len(s.encode('utf-8'))

block = r'''**R2320-A（次顶层壳 $m=2n-5$ 的精确值与平方延伸的两种最简形态判否；COMPUTATIONALLY_VERIFIED 加 no-go）**：探针头：$\mathcal G=T_{\rm c}$ 的次顶层壳，对象 = 精确整数 $T_{2n-5}(H)$，量词 = 九个具名图，定义域 = 所列图，状态 `COMPUTATIONALLY_VERIFIED`；$\mathcal P_1$ = 顶层平方结构是否延伸到次顶层；$\mathcal P_2$ = $c_{n-2}\mid T_{2n-5}$ 是否普遍。
**R2320-A(i)（精确值；全森林枚举）**：$K_4:47$（素数）；$K_5:2\,050=2\cdot5^2\cdot41$；$K_6:159\,408=2^4\cdot3^5\cdot41$；$Q_3:113\,848=2^3\cdot7\cdot19\cdot107$；$W_5:6\,319=71\cdot89$；$W_4:619$（素数）；$C_5:33=3\cdot11$；$K_{3,3}:4\,131=3^5\cdot17$；Petersen：$4\,240\,800=2^5\cdot3^2\cdot5^2\cdot19\cdot31$。计算式 $T_{2n-5}=A_2B_3+A_3B_2-n_3Z_2-n_4\tau$（$A_r,B_r$ 为类计数和，$Z_2$ 为全部 $n-2$ 边森林数）。门：`research/r2313/second_top_probe.py`。
**R2320-A(ii)（两种最简形态判否）**：九个值无一为完全平方，故「次顶层为单项平方」判否；$c_{n-2}\mid T_{2n-5}$ 只在 $K_5,K_6,K_{3,3},$Petersen 成立（$C_5$ 的 $c=1$ 平凡），在 $Q_3$（$113\,848/80\notin\mathbb Z$）与 $W_5$（$6\,319/33\notin\mathbb Z$）失败，故「$T_{2n-5}=c\cdot(\cdot)$」判否。结论：顶层 $T_{2n-4}=c^2$ 的平方结构不向次顶层自然延伸；不排除其他分解（如一般整数表为多平方和），故本条只否证上述两种形态。
**R2320-A(iii)（边界与新靶）**：只给九个具名图的精确值；「无平方」是有限否证，不构成渐近定理。下一步从「逐壳平方」转向 Gram/行列式表示：若 $T_{\rm c}$ 是某矩阵的行列式或 Schur 余，则顶层平方应是 Cauchy--Binet 的一次项，次顶层应由同一行列式的下一项给出；该猜测与 R2312-A(iv) 的 $\mathcal C_\bullet$ 同向，尚未构造。
(Δ行 +4, ΔB PLACEHOLDER)
'''
anchor = '(Δ行 +7, ΔB +3347)\n'
assert s.count(anchor) == 1
s = s.replace(anchor, anchor + block)

# status
i0 = s.index('### 0.0'); i1 = s.index('### 0.1', i0); seg = s[i0:i1]
start = seg.index('最新 R = R2319-A'); end = seg.index('文档统计：'); end2 = seg.index('\n', end)
new_status = (
 '最新 R = R2320-A：**次顶层 $T_{2n-5}$ 的九图精确值（$47,2\\,050,159\\,408,113\\,848,6\\,319,619,33,4\\,131,4\\,240\\,800$）；'
 '「单项平方」零例、$c\\mid T$ 仅 $5/9$，故顶层平方结构不向次顶层自然延伸（两种最简形态判否）**。'
 '顶层 $T_{2n-4}=c^2$ 仍是孤立现象；R2318/R2319 的证明链不受影响。P1a 未达成；$(U)$ 未动。\n\n'
 '结论：$T_{\\rm c}$ 的顶层是单平方，次顶层无同型结构；逐壳平方路线降级，改走 Gram/行列式表示（与 $\\mathcal C_\\bullet$ 同向）。$\\mathcal K$ 无一般证明。\n\n'
 '下一步（唯一）：① 搜 $T_{\\rm c}$ 的 Gram/行列式表示（先 $K_4,K_5,Q_3$ 的小矩阵拟合并精确验证）；② 若①无纸面推进，回 R2312-A(iv) 的 $\\partial\'$ 与紧化；③ 低优先：$(U)$ 的 F24 余项定号、Cao 条件化 $\\theta$、$\\bar\\pi$ 与 $\\mathcal D$。\n\n'
 '文档统计：唯一权威 `随机图去环数.md`；每轮按 §0.5 追加。禁止整篇重写、禁清单与字节差分写入 R 块末；`doc_guard.py` 与指纹四查。'
)
seg2 = seg[:start] + new_status + seg[end2:]
s = s[:i0] + seg2 + s[i1:]

# queue
q_old = s[s.index('当前队首（2026-11-06，R2319-A 后）'):]
q_end = q_old.index('\n'); q_line = q_old[:q_end]
q_new = ('当前队首（2026-11-06，R2320-A 后）：① 搜 $T_{\\rm c}$ 的 Gram/行列式或 Schur 余表示（先在 $K_4,K_5,Q_3$ 上拟合并精确验证，再接入 $\\mathcal C_\\bullet$）；'
 '② 若①两轮无纸面推进，回 R2312-A(iv) 的 $\\partial\'$ 与紧化边界成对；③ 低优先：$(U)$ 的 F24 余项定号、Cao 条件化 $\\theta$、$\\bar\\pi$ 与 $\\mathcal D$。'
 '两项两轮无实质推进则回到 $(L)$ 的层熵律。历史分层路线保留如下，不再作为主攻。')
s = s.replace(q_line, q_new, 1)

# review
i3 = s.index('R2319 弧审稿结论'); i4 = s.index('\n', i3)
review = ('\nR2320 弧审稿结论（顶刊审稿人对抗审查，增量）。档次：次顶层九图精确值与两种最简平方形态的否证，属瓶颈刻画级负结果。'
 '硬伤：① 只有九图，值虽精确但不构成渐近结论；② 「无平方」不等于「无平方和」，判否范围须逐字按 (ii) 引用；'
 '③ 次顶层公式 $A_2B_3+A_3B_2-n_3Z_2-n_4\\tau$ 依赖 $n_2=0$ 与 $Z_A(n-1)=Z_B(n-1)=0$，两点须在引用时声明；'
 '④ Gram/行列式表示只是新靶，未构造；⑤ 不得由顶层平方外推整族。升档路径：① 小矩阵 Gram 拟合与精确验证；② 若失败，回 $\\partial\'$/紧化；③ 独立复核 R2318/R2319 后升 `PROVED`。')
s = s[:i4] + review + s[i4:]

tmp = P + '.tmp'
io.open(tmp, 'w', encoding='utf-8', newline='\n').write(s)
os.replace(tmp, P)
dl = s.count('\n') - old_lines; db = len(s.encode('utf-8')) - old_len
s = s.replace('(Δ行 +4, ΔB PLACEHOLDER)', '(Δ行 +%d, ΔB +%d)' % (dl, db))
io.open(P, 'w', encoding='utf-8', newline='\n').write(s)
print('OLD', old_lines, old_len, 'NEW', s.count('\n'), len(s.encode('utf-8')), 'delta', s.count('\n')-old_lines, len(s.encode('utf-8'))-old_len)
print('pipes', s.count('|'), 'dollars_even', s.count('$') % 2 == 0, 'ctrl_new', [(i,ord(c)) for i,c in enumerate(s) if ord(c)<32 and c!='\n'][:6])
