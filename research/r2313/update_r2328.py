# -*- coding: utf-8 -*-
"""Append R2328-A (base theorem PROVED + induction corollary), update 0.0, queue, 11.6."""
import io, os, shutil, re

ROOT = r'D:/Users/15272/Desktop/AI4MATH'
DOC = os.path.join(ROOT, '随机图去环数.md')
s = io.open(DOC, encoding='utf-8', newline='').read()
orig_lines = s.count('\n'); orig_bytes = len(s.encode('utf-8'))

BLOCK = r'''**R2328-A（基类定理：每条边触终端时 $T_{\rm c}\succeq0$，无条件；PROVED）**：探针头：$\mathcal G=T_{\rm c}\succeq_{\rm coeff}0$（取自 §0.0 的 $\mathcal K$），对象 = 基类图（每条边触终端，标号互异，多重图），量词 = 每图每系数，定义域 = 有限多重图（环不计，平行边保留），状态 `PROVED`；$\mathcal P_1$ = 连接子分解，$\mathcal P_2$ = 归纳推论。
**R2328-A(i)（连接子分解与括号恒等式；PROVED）**：把基类图拆成因子：终端束 $\{u,v\}$ 取中性 $1$、对连接子 $mt$（$\{v,w\},\{u,w\}$ 同型）；非终端星 $x$ 取 $g_x=1+(\mu_u+\mu_v+\mu_w)t$、$\alpha_x=\mu_u\mu_vt^2$、$\beta_x=\mu_v\mu_wt^2$、$\gamma_x=\mu_u\mu_wt^2$、$\varepsilon_x=\mu_u\mu_v\mu_wt^3$。森林允许的连接子组恰为三终端上的森林：无连接子、恰一个连接子（对或三）、或两个不同类型对连接子。故 $n=G=\prod_fg_f$、$a=\sum_f\alpha_fG/g_f$（$b,c$ 同型）、$e=\sum_f\varepsilon_fG/g_f+\sum_{f<f'}(\alpha_f\beta_{f'}+\alpha_f\gamma_{f'}+\beta_f\alpha_{f'}+\beta_f\gamma_{f'}+\gamma_f\alpha_{f'}+\gamma_f\beta_{f'})G/(g_fg_{f'})$，且
$$T_{\rm c}=G^2\Big[C^2+C+\sum_f\frac{W_f}{g_f^2}-\sum_f\frac{\varepsilon_f}{g_f}\Big],\qquad C=\sum_f\frac{\gamma_f}{g_f},\quad W_f=\alpha_f\beta_f+\alpha_f\gamma_f+\beta_f\gamma_f.$$
**R2328-A(ii)（基类正性；PROVED）**：若 $\varepsilon_f>0$，则该因子三对俱全，记其重数为 $\mu_u,\mu_v,\mu_w$。用 $C^2\ge(\gamma_f/g_f)^2$、$C\ge\gamma_f/g_f$，该因子对括号的贡献下界为
$$\frac{\gamma_f^2+W_f}{g_f^2}+\frac{\gamma_f}{g_f}-\frac{\varepsilon_f}{g_f}=\frac{\mu_u\mu_wt^2(1+\mu_ut)(1+\mu_wt)}{g_f^2}\ge0.$$
其余项非负，故 $T_{\rm c}\succeq_{\rm coeff}0$。门：$120$ 个随机基类多重图（$n_v\le9$、重数 $\le3$）括号恒等式 `sp.simplify` 零失配、$T_{\rm c}$ 逐系数非负；另 $39+60$ 例；脚本 `research/r2313/base_proof2.py`。
**R2328-A(iii)（归纳推论；PROVED-归约）**：对边数强归纳：若 $H$ 有非终端--非终端边 $h$，用 R2324-A(i) 的 $T_{\rm c}(H)=T_0+t^2T_1+tC_h$，两端图边数更少；若无此边，$H$ 为基类，由 (ii)。故
$$\mathcal K\ \Longleftarrow\ \big(C_h\succeq_{\rm coeff}0\ \text{对一切两个端点均非终端的边 }h\big).$$
这不需要标号重合、叶子剥离或系列归约；R2324-A 的广义门（边触标号）不再进入 P1a 证明链。
**R2328-A(iv)（残余与等价）**：$\mathcal K$ 的唯一承重缺口现为原设 $C_h\succeq0$（端点均非终端、标号互异），即乘积不等式 $ne\preceq ab+ac+bc+c^2+cn$ 的对偶形。基类一侧已无条件闭合，$\mathcal K$ 由 `CONDITIONAL` 收窄为「单条非终端交叉项」。
(Δ行 +AAA, ΔB +BBB)
'''
assert '|' not in BLOCK
for ch in ('\x0b', '\x0c', '\r', '\t'):
    assert ch not in BLOCK, repr(ch)
for ln in BLOCK.split('\n'):
    assert ln.count('$') % 2 == 0, ('odd dollars', ln[:80])

ANCHOR = '### 2.2 $(L)$ 的七个等价投影（同一标量）'
assert s.count(ANCHOR) == 1
s = s.replace(ANCHOR, BLOCK + '\n' + ANCHOR, 1)

lines = s.split('\n')
i0 = next(i for i, l in enumerate(lines) if l.startswith('最新 R = R2327-A'))
assert lines[i0 + 2].startswith('结论：') and lines[i0 + 4].startswith('下一步（唯一）：①')
NEW00 = [
    '最新 R = R2328-A：**基类定理（每条边触终端时 $T_{\\rm c}\\succeq0$）无条件 PROVED**（连接子分解 + 括号恒等式 + 逐爪下界；$120$ 个多重图门零失配）；归纳推论把 $\\mathcal K$ 收窄为单条非终端交叉项 $C_h\\succeq0$，不再需要标号重合与叶子／系列归约。$\\mathcal K$ 仍为 `CONDITIONAL`；P1a 未达成；$(U)$ 未动。',
    '',
    '结论：$\\mathcal K$ 的基类一侧已闭合，残余恰为原设 $C_h$（两端均非终端）——即 $ne\\preceq ab+ac+bc+c^2+cn$ 的乘积支配；$\\mathcal K$ 无一般证明。',
    '',
    '下一步（唯一）：① 证非终端交叉项 $C_h\\succeq0$（两轮内；两格支配或显式注入）；② 若①两轮无纸面推进，回 $\\partial\'$ 与紧化边界；③ 低优先：$(U)$ 的 F24 余项定号、Cao 条件化 $\\theta$、$\\bar\\pi$ 与 $\\mathcal D$。',
]
for l in NEW00: assert l.count('$') % 2 == 0, l[:60]
lines[i0:i0 + 5] = NEW00
s = '\n'.join(lines)

lines = s.split('\n')
j = next(i for i, l in enumerate(lines) if l.startswith('当前队首（2026-11-06，R2327-A 后）'))
NEWQ = ('当前队首（2026-11-06，R2328-A 后）：① 证非终端交叉项 $C_h\\succeq_{\\rm coeff}0$（端点均非终端、标号互异；'
        '两轮内，两格支配或显式注入）；② 若①两轮无纸面推进，回 $\\partial\'$ 与紧化边界；③ 低优先：$(U)$ 的 F24 余项定号、'
        'Cao 条件化 $\\theta$、$\\bar\\pi$ 与 $\\mathcal D$。两项两轮无实质推进则回到 $(L)$ 的层熵律。历史分层路线保留如下，不再作为主攻。')
assert NEWQ.count('$') % 2 == 0
lines[j] = NEWQ
s = '\n'.join(lines)

lines = s.split('\n')
k = next(i for i, l in enumerate(lines) if l.startswith('R2327 弧审稿结论'))
REV = ('R2328 弧审稿结论（顶刊审稿人对抗审查，增量）。档次：基类 $T_{\\rm c}\\succeq0$ 的无条件证明（连接子分解、括号恒等式、逐爪下界）'
       '把 $\\mathcal K$ 的归纳基例闭合，残余收窄为单条非终端交叉项；属证明完成级增量，仍不含 P1a 定理。硬伤：① 括号恒等式只在 $120$ 例多重图上机器验证，'
       '证明依赖连接子分类的完备性，投稿前须逐条写出分类的互斥与穷尽；② 逐爪下界用 $C^2\\ge(\\gamma/g)^2$ 与 $C\\ge\\gamma/g$，只对含三对的因子成立，'
       '须声明非爪因子的 $W/g^2$ 非负；③ 归纳推论仍以 $C_h$ 为条件，不是 $\\mathcal K$ 的无条件证明；④ 下一步须直接攻 $C_h$，不得把基类闭合读作收口。')
assert REV.count('$') % 2 == 0
lines.insert(k + 1, REV)
s = '\n'.join(lines)

for _ in range(8):
    nl, nb = s.count('\n'), len(s.encode('utf-8'))
    pair = '(Δ行 %+d, ΔB %+d)' % (nl - orig_lines, nb - orig_bytes)
    if '(Δ行 +AAA, ΔB +BBB)' in s:
        s = s.replace('(Δ行 +AAA, ΔB +BBB)', pair, 1)
    else:
        s2 = re.sub(r'\(Δ行 [+-]\d+, ΔB [+-]\d+\)', pair, s, count=1)
        if s2 == s: break
        s = s2
    nl2, nb2 = s.count('\n'), len(s.encode('utf-8'))
    if '(Δ行 +AAA' not in s and (nl2 - orig_lines, nb2 - orig_bytes) == (nl - orig_lines, nb - orig_bytes):
        break
assert '(Δ行 +AAA' not in s

bak = os.path.join(ROOT, 'logs', 'backups', '随机图去环数.md.r2328.bak')
os.makedirs(os.path.dirname(bak), exist_ok=True)
shutil.copy2(DOC, bak)
tmp = DOC + '.tmp'
with io.open(tmp, 'w', encoding='utf-8', newline='\n') as f:
    f.write(s)
os.replace(tmp, DOC)
print('backup', bak)
print('orig', (orig_lines, orig_bytes), 'new', (s.count('\n'), len(s.encode('utf-8'))),
      'delta', (s.count('\n') - orig_lines, len(s.encode('utf-8')) - orig_bytes))
