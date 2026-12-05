# -*- coding: utf-8 -*-
"""Append R2330-A (base factor class formula + single-edge base reduction), update 0.0, queue, 11.6."""
import io, os, shutil, re

ROOT = r'D:/Users/15272/Desktop/AI4MATH'
DOC = os.path.join(ROOT, '随机图去环数.md')
s = io.open(DOC, encoding='utf-8', newline='').read()
orig_lines = s.count('\n'); orig_bytes = len(s.encode('utf-8'))

BLOCK = r'''**R2330-A（基类因子模型的类级精确公式与单非终端边基例的显式多项式化；PROVED-恒等式加门）**：探针头：$\mathcal G=C_h\succeq_{\rm coeff}0$（取自 §0.0 的唯一缺口，$h$ 两端均非终端），对象 = 基类图的五类多项式与 $C_h$，量词 = 每基类多重图、每对星重数向量 $(\mu,\nu)$，定义域 = 三终端互异、每条边触终端（环不计、平行边保留），状态 `COMPUTATIONALLY_VERIFIED`；$\mathcal P_1$ = 基类类多项式的重数级闭式，$\mathcal P_2$ = 单非终端边基例的有限代数化。
**R2330-A(i)（类级因子公式；PROVED-恒等式）**：基类图分解为终端束与非终端星。终端束（连接终端 $0$ 与 $1$、$1$ 与 $2$、$0$ 与 $2$，重数 $m$）取 $g=1$、$(\alpha,\beta,\gamma)=(mt,0,0)$ 或 $(0,mt,0)$ 或 $(0,0,mt)$、$\varepsilon=0$；非终端星（到三终端重数 $m_0,m_1,m_2$）取
$$g=1+(m_0+m_1+m_2)t,\qquad \alpha=m_0m_1t^2,\quad \beta=m_1m_2t^2,\quad \gamma=m_0m_2t^2,\quad \varepsilon=m_0m_1m_2t^3.$$
写 $G=\prod_f g_f$、$A=\sum_f\alpha_f/g_f$、$B=\sum_f\beta_f/g_f$、$C=\sum_f\gamma_f/g_f$、$W=\sum_f\varepsilon_f/g_f$、$Q=\sum_f(\alpha_f\beta_f+\alpha_f\gamma_f+\beta_f\gamma_f)/g_f^2$，则
$$n=G,\qquad a=GA,\qquad b=GB,\qquad c=GC,\qquad e=G\,(W+AB+AC+BC-Q),$$
$$Z=G\,(1+A+B+C+W+AB+AC+BC-Q),\qquad T_{\rm c}=G^2\,(C^2+C+Q-W).$$
末式即 R2328-A 的括号恒等式。本轮的增量是 $e$ 的混合对精确形式：两个连接子必须来自不同因子且类型互异（同类型成圈）；同一因子内的连接子对 $\alpha_f\beta_f$、$\alpha_f\gamma_f$、$\beta_f\gamma_f$ 强迫某终端--中心边重复，是二重圈，必须由 $Q$ 减掉。门：$200$ 组随机基类多重图（重数 $\le3$、$1$--$3$ 个星、三个束）五类多项式与显式森林枚举逐项 `sp.simplify` 零失配；脚本 `research/r2330/base_edge.py`。
**R2330-A(ii)（两星模型过计 $6t^4$ 的诊断与修复）**：对 $\mu=(0,1,2)$、$\nu=(1,2,1)$、无公共因子，旧的两星连接子模型给出的 $e$ 分量比真实 $H-h$ 多 $6t^4$（其余四类一致）；缺口正是 (i) 的同因子对减去项 $Q$。修复后五类与真实图逐项一致，且
$$T_0=T_{\rm c}(H-h)=t^2(t+1)^2(3t+1)^2,\qquad T_1=T_{\rm c}(H/h)=3t^2(t+1)(3t+1),$$
$$C_h=2t^2(t+1)(9t^2+8t+2),\qquad T_{\rm c}(H)=t^2(t+1)(36t^3+34t^2+11t+1),$$
与早前在真实图上用 `general_dc.py` 的直接计算逐字一致；此前「模型 $e$ 分量多 $6t^4$」的告警关闭。
**R2330-A(iii)（单非终端边基例的显式多项式形式）**：设 $H$ 只有一条非终端--非终端边 $h=xy$。则 $B=H-h$ 的因子族为 $F\cup\{\text{星 }\mu,\text{星 }\nu\}$，$B'=H/h$ 的因子族为 $F\cup\{\text{星 }\mu+\nu\}$（分量相加），其中 $F$ 为公共基类因子。于是
$$C_h=X_0Y_1+X_1Y_0-n_0Z_1-n_1Z_0$$
是 $(\mu,\nu)$ 与 $F$ 的显式多项式，各项按 (i) 计算。单边基例等价于：对一切非负整数重数与一切公共基类因子族 $F$，该多项式 $\succeq_{\rm coeff}0$。
**R2330-A(iv)（门与已证子例）**：随机 $295$ 组（$F$ 含 $0$--$3$ 个星与随机束，$\mu,\nu$ 各分量 $0$--$4$）$C_h\succeq_{\rm coeff}0$ 零负例；脚本 `research/r2330/base_edge.py`。已无条件成立的子例：
(a) $\nu=0$（或 $\mu=0$）：$B'$ 与 $B$ 的类多项式相同（$y$ 为孤立点，$\mu$ 不变），故 $C_h=2T_{\rm c}(B)\succeq0$，且 $T_{\rm c}(H)=(1+t)^2T_{\rm c}(B)$，与叶子剥离（重数 $1$）一致；
(b) $F=\varnothing$、$x$ 只接终端 $0$（重数 $m_0$）、$y$ 只接终端 $2$（重数 $n_2$）：$C_h=(1+m_0t)(1+n_2t)m_0n_2t^2\succeq0$；若 $h$ 改为接终端 $0$ 与 $1$，或接 $1$ 与 $2$，则 $C_h=0$。显式森林枚举与公式逐项一致；
(c) 四参数族：$F=\varnothing$、$\mu=(m_0,m_1,0)$、$\nu=(0,n_1,n_2)$ 时 $C_h=m_0n_2t^2(1+m_0t)(1+n_2t)$，与 $m_1,n_1$ 无关；
(d) 五参数族：$F=\varnothing$、$\mu=(m_0,0,m_2)$、$\nu=(0,n_1,n_2)$ 时 $C_h=m_0t^2(1+m_0t)$ 乘一个展开后全部单项式系数非负的多项式（$20$ 个非零单项式）。
**R2330-A(v)（状态与边界）**：单边基例仍为 `OPEN`；本轮把它从「有限因子模型待写证书」压成显式多项式的系数非负问题，并关掉两星模型的过计告警。$C_h$ 总体仍为 `CONDITIONAL`，混合项 $D_{h,g}$ 未动；不得把门读作证明。下一轮直接对 (iii) 的多项式做纸面分解（按 $F$ 的星与束类型、以及 $\mu,\nu$ 的支撑集分层）。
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
i0 = next(i for i, l in enumerate(lines) if l.startswith('最新 R = R2329-A'))
assert lines[i0 + 2].startswith('结论：') and lines[i0 + 4].startswith('下一步（唯一）：①')
NEW00 = [
    '最新 R = R2330-A：**基类因子模型的类级精确公式（含重数）与单非终端边基例的显式多项式化**：$e=G(W+AB+AC+BC-Q)$、$T_{\\rm c}=G^2(C^2+C+Q-W)$，修复两星模型对 $e$ 的 $6t^4$ 过计；单边基例归约为显式多项式 $C_h(\\mu,\\nu;F)\\succeq_{\\rm coeff}0$，门 $295$ 组零负例并给出三个子例。$\\mathcal K$ 仍为 `CONDITIONAL`；P1a 未达成；$(U)$ 未动。',
    '',
    '结论：单非终端边基例已代数化（每个 $(\\mu,\\nu;F)$ 一条显式多项式），两星过计告警已关闭；$\\mathcal K$ 无一般证明，P1a 未达成。',
    '',
    '下一步（唯一）：① 对 (iii) 的显式多项式做纸面系数分解（按 $F$ 与 $\\mu,\\nu$ 支撑分层；两轮内）；② 若①两轮无纸面推进，回 $\\partial\'$ 与紧化边界；③ 低优先：$(U)$ 的 F24 余项定号、Cao 条件化 $\\theta$、$\\bar\\pi$ 与 $\\mathcal D$。',
]
for l in NEW00: assert l.count('$') % 2 == 0, l[:60]
assert len(NEW00) <= 12
lines[i0:i0 + 5] = NEW00
s = '\n'.join(lines)

lines = s.split('\n')
j = next(i for i, l in enumerate(lines) if l.startswith('当前队首（2026-11-06，R2329-A 后）'))
NEWQ = ('当前队首（2026-11-06，R2330-A 后）：① 证单边基例的显式多项式 $C_h(\\mu,\\nu;F)\\succeq_{\\rm coeff}0$（按支撑集与公共因子类型分层；'
        '两轮内）；② 证混合项 $D_{h,g}\\succeq_{\\rm coeff}0$，再按 R2329-A(i) 的边数归纳闭合 $C_h\\succeq0$；③ 若①②两轮无纸面推进，回 $\\partial\'$ 与紧化边界；'
        '④ 低优先：$(U)$ 的 F24 余项定号、Cao 条件化 $\\theta$、$\\bar\\pi$ 与 $\\mathcal D$。'
        '两项两轮无实质推进则回到 $(L)$ 的层熵律。历史分层路线保留如下，不再作为主攻。')
assert NEWQ.count('$') % 2 == 0
lines[j] = NEWQ
s = '\n'.join(lines)

lines = s.split('\n')
k = next(i for i, l in enumerate(lines) if l.startswith('R2329 弧审稿结论'))
REV = ('R2330 弧审稿结论（顶刊审稿人对抗审查，增量）。档次：类级因子公式把单非终端边基例化成显式多项式族，并修复两星模型 $6t^4$ 过计；'
       '属瓶颈刻画级增量，仍不含 P1a 定理。硬伤：① 基例只给 $295$ 组门与三个子例，无一般纸面分解；'
       '② $Q$ 的减法由组合理由与门支撑，尚未写成与 R2328-A 同域审计的一般引理；③ 混合项 $D$ 未动；'
       '④ 不得把「显式多项式化」读作已证；⑤ 下一轮须给出按支撑集分层的系数分解，否则按队列回 $\\partial\'$。')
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

bak = os.path.join(ROOT, 'logs', 'backups', '随机图去环数.md.r2330.bak')
os.makedirs(os.path.dirname(bak), exist_ok=True)
shutil.copy2(DOC, bak)
tmp = DOC + '.tmp'
with io.open(tmp, 'w', encoding='utf-8', newline='\n') as f:
    f.write(s)
os.replace(tmp, DOC)
print('backup', bak)
print('orig', (orig_lines, orig_bytes), 'new', (s.count('\n'), len(s.encode('utf-8'))),
      'delta', (s.count('\n') - orig_lines, len(s.encode('utf-8')) - orig_bytes))
