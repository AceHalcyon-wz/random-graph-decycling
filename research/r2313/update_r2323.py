# -*- coding: utf-8 -*-
"""Apply R2323-A (deficit nonnegativity lemma candidate) atomically."""
import io, os, shutil, time, re

P = r'D:\Users\15272\Desktop\AI4MATH\随机图去环数.md'
B = r'D:\Users\15272\Desktop\AI4MATH\logs\backups\decycling_before_r2323_' + time.strftime('%Y%m%d_%H%M%S') + '.md'
shutil.copy2(P, B)
s = io.open(P, 'r', encoding='utf-8', newline='').read()
old_lines = s.count('\n'); old_len = len(s.encode('utf-8'))

block = r'''**R2323-A（亏量非负引理 $ne\succeq_{\rm coeff}ab+ac+bc$；COMPUTATIONALLY_VERIFIED 加结构接口）**：探针头：$\mathcal G=T_{\rm c}\succeq_{\rm coeff}0$（取自 §0.0 的 $\mathcal K$），对象 = 亏量 $D=ne-(ab+ac+bc)$，量词 = 每图每度，定义域 = 九个具名图与随机图族，状态 `COMPUTATIONALLY_VERIFIED`；$\mathcal P_1$ = 亏量的下界；$\mathcal P_2$ = 与 $T_{\rm c}$ 分解的接口。
**R2323-A(i)（陈述与门）**：对每图每度 $(ne)_m\ge(ab+ac+bc)_m$，即 $D\succeq_{\rm coeff}0$。门：九具名图（$K_4,K_5,K_6,Q_3,W_5,W_4,C_5,K_{3,3}$、Petersen）与 $520$ 个随机图（$n=5..10$、$m\le16$，两批各 $220$ 与 $300$ 个）逐度零违例；等号在最简单树族取到（$u$--$v$--$w$ 路径与 $K_{1,3}$ 的 $D\equiv0$，同时 $T_{\rm c}\equiv0$）。门：`research/r2313/deficit_gate.py`。
**R2323-A(ii)（接口；恒等式）**：由 R2322-A(ii) 的 $T_{\rm c}=c^2+cn-D$，$\mathcal K$ 等价于单条支配不等式 $D\preceq_{\rm coeff}c(c+n)$；本引理把亏量的下界固定为 $0$，于是目标成为「两个非负量之比：$D$ 被单乘积 $c(c+n)$ 支配」。$D\succeq0$ 与 $D\preceq c(c+n)$ 合起来即 $T_{\rm c}\succeq0$，故前者是必要的一半，且是独立可攻的组合命题。
**R2323-A(iii)（边界与未构造部分）**：门是有限的（$520$ 图），不构成证明；双射 $(A,B)\mapsto(N,E)$（$(a,b),(a,c),(b,c)$ 三类对到 $(n,e)$ 对）尚未构造。自然候选 $E=A\cup B$ 去一圈边（保持三终端连通）与 $N$ 待定（$A\cap B$ 类不保证为 $n$），单射性未证。不得把本条读作 $\mathcal K$ 的进展已证。
(Δ行 +5, ΔB PLACEHOLDER)
'''
anchor = '(Δ行 +6, ΔB +2889)\n'
assert s.count(anchor) == 1
s = s.replace(anchor, anchor + block)

i0 = s.index('### 0.0'); i1 = s.index('### 0.1', i0); seg = s[i0:i1]
start = seg.index('最新 R = R2322-A'); end = seg.index('文档统计：'); end2 = seg.index('\n', end)
new_status = (
 '最新 R = R2323-A：**亏量非负引理 $D=ne-(ab+ac+bc)\\succeq0$**（九具名图 + $520$ 随机图逐度零违例；树族取等）。由 $T_{\\rm c}=c^2+cn-D$，$\\mathcal K$ 现等价于单条支配 $D\\preceq c(c+n)$，本引理给出其下界。'
 '双射 $(A,B)\\mapsto(N,E)$ 尚未构造，故仍为 `COMPUTATIONALLY_VERIFIED`。P1a 未达成；$(U)$ 未动。\n\n'
 '结论：$\\mathcal K$ 的残余被压成「亏量被 $c(c+n)$ 支配」，且亏量本身非负；$D$ 的组合双射是当前唯一承重缺口。$\\mathcal K$ 无一般证明。\n\n'
 '下一步（唯一）：① 构造 $(a,b)/(a,c)/(b,c)\\to(n,e)$ 的注入并证单射（两轮内）；② 若①两轮无纸面推进，回 R2312-A(iv) 的 $\\partial\'$ 与紧化边界成对；③ 低优先：$(U)$ 的 F24 余项定号、Cao 条件化 $\\theta$、$\\bar\\pi$ 与 $\\mathcal D$。\n\n'
 '文档统计：唯一权威 `随机图去环数.md`；每轮按 §0.5 追加。禁止整篇重写、禁清单与字节差分写入 R 块末；`doc_guard.py` 与指纹四查。'
)
seg2 = seg[:start] + new_status + seg[end2:]
s = s[:i0] + seg2 + s[i1:]

_m = re.search(r'当前队首（2026-11-06，R[0-9]{4}-A 后）[^\n]*', s)
assert _m is not None
q_new = ('当前队首（2026-11-06，R2323-A 后）：① 构造 $(a,b)/(a,c)/(b,c)\\to(n,e)$ 的注入并证单射（两轮内）；'
 '② 若①两轮无纸面推进，回 R2312-A(iv) 的 $\\partial\'$ 与紧化边界成对；③ 低优先：$(U)$ 的 F24 余项定号、Cao 条件化 $\\theta$、$\\bar\\pi$ 与 $\\mathcal D$。'
 '两项两轮无实质推进则回到 $(L)$ 的层熵律。历史分层路线保留如下，不再作为主攻。')
s = s[: _m.start()] + q_new + s[_m.end():]

i3 = s.index('R2322 弧审稿结论'); i4 = s.index('\n', i3)
review = ('\nR2323 弧审稿结论（顶刊审稿人对抗审查，增量）。档次：$520$ 图零违例的亏量非负引理候选，与 $T_{\\rm c}=c^2+cn-D$ 的接口把 $\\mathcal K$ 压成单条支配；属瓶颈刻画级增量。'
 '硬伤：① 只有有限门，无证明；② 双射未构造，$E=A\\cup B$ 去圈边与 $N$ 的候选都未过单射检验；③ 等号只在树族，不说明一般取等结构；'
 '④ 不得把 $D\\succeq0$ 读作 $\\mathcal K$ 已证；⑤ 需在更大 $n$（$n\\ge11$、稀疏档）补门或给出证明。升档路径：① 显式注入；② 若注入失败，给出反例或转 $\\partial\'$/紧化；③ 独立复核顶层链。')
s = s[:i4] + review + s[i4:]

tmp = P + '.tmp'
io.open(tmp, 'w', encoding='utf-8', newline='\n').write(s)
os.replace(tmp, P)
dl = s.count('\n') - old_lines; db = len(s.encode('utf-8')) - old_len
s = s.replace('(Δ行 +5, ΔB PLACEHOLDER)', '(Δ行 +%d, ΔB +%d)' % (dl, db))
io.open(P, 'w', encoding='utf-8', newline='\n').write(s)
print('OLD', old_lines, old_len, 'NEW', s.count('\n'), len(s.encode('utf-8')), 'delta', s.count('\n')-old_lines, len(s.encode('utf-8'))-old_len)
print('pipes', s.count('|'), 'dollars_even', s.count('$') % 2 == 0, 'ctrl_new', [(i,ord(c)) for i,c in enumerate(s) if ord(c)<32 and c!='\n'][:6])
