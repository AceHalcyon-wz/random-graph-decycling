# -*- coding: utf-8 -*-
"""Append R2325-A, update 0.0, 10.5 queue, 11.6 review."""
import io, os, shutil, re

ROOT = r'D:/Users/15272/Desktop/AI4MATH'
DOC = os.path.join(ROOT, '随机图去环数.md')

s = io.open(DOC, encoding='utf-8', newline='').read()
orig_lines = s.count('\n')
orig_bytes = len(s.encode('utf-8'))

BLOCK = r'''**R2325-A（叶子剥离、基类连接子闭式、交叉项的两个新否证；PROVED 加 `COMPUTATIONALLY_VERIFIED`）**：探针头：$\mathcal G=C_h\succeq_{\rm coeff}0$（取自 §0.0 的唯一条件），对象 = 交叉项 $C_h=X_0Y_1+X_1Y_0-N_0Z_1-N_1Z_0$，量词 = 每多重图、每标号（可重合）、每边，定义域 = 与 §0.0 同款，状态 `COMPUTATIONALLY_VERIFIED`；$\mathcal P_1$ = 基类正性，$\mathcal P_2$ = 两格支配的显式注入。
**R2325-A(i)（叶子剥离；PROVED）**：若 $x$ 为叶子（唯一邻边 $xy$，重数 $m$），则每个类 $X\in\{n,a,b,c,e\}$ 满足 $X_H=(1+mt)X_{H-x}$（挂边至多取一且不改终端连通类），故 $T_{\rm c}(H)=(1+mt)^2T_{\rm c}(H-x)$。门：$22$ 个随机带叶图（$m=1$）逐系数精确成立。推论：$\mathcal K$ 只须在无叶图上处理；树族由此全消。
**R2325-A(ii)（基类连接子闭式；PROVED-组合，门 $60/60$）**：设每条边触终端。把图拆成因子：终端束（中性 $1$，对连接子 $mt$）与非终端星 $x$（$S_x\subseteq\{u,v,w\}$，中性 $1+\vert S_x\vert t$，对连接子 $t^2$，三连接子 $t^3$）。森林允许的连接子组恰为三终端上的森林：每对至多一个连接子、三连接子独占。于是
$$n=\prod_f g_f,\quad a=\sum_f\alpha_f\prod_{h\ne f}g_h,\quad b,c\ \text{同型},\quad e=\sum_f\varepsilon_f\prod_{h\ne f}g_h+\sum_{f<f'}(\alpha_f\beta_{f'}+\alpha_f\gamma_{f'}+\beta_f\alpha_{f'}+\beta_f\gamma_{f'}+\gamma_f\alpha_{f'}+\gamma_f\beta_{f'})\prod_{h\ne f,f'}g_h.$$
门：$60$ 个随机基类图（$n_v\le7$）逐系数零失配，脚本 `research/r2313/base_formula2.py`。这把基类正性压成连接子参数上的有限不等式；抽象参数不成立（$200\,000$ 组随机参数中 $16\,712$ 组取负），故星的特定关系必须进入证明。
**R2325-A(iii)（逐森林分解与转移表；PROVED-恒等式）**：令 $R=\{G\in{\rm Forest}(H-h):i\nsim j\}$，则
$$C_h=\sum_{G\in R}t^{\vert G\vert}K(\operatorname{cl}(G+h)),\quad K(e)=-n_0,\ K(n)=c_0-e_0,\ K(c)=n_0+a_0+b_0+2c_0,\ K(a)=b_0+c_0,\ K(b)=a_0+c_0,$$
等价于 $C=n_0(c_1-e_1)+a_0(b_1+c_1)+b_0(a_1+c_1)+c_0(n_1+a_1+b_1+2c_1)-e_0n_1$。转移表（$F\mapsto F+h$，$i\nsim_F j$）：$n\to\{n,a,b,c\}$，$a\to\{a,e\}$，$b\to\{b,e\}$，$c\to\{c,e\}$，$e\to\{e\}$；故 $n_1\preceq n_0$、$e_1\preceq a_0+b_0+c_0+e_0$。
**R2325-A(iv)（四个否证）**：(a) 对合 $\tau(F,Q)=(Q-h,F+h)$ 在 $i\nsim_F j$ 上无不动点，却把 $(n,e)$ 打到 $(e,n)$（两格均 $-1$）：$K_5$ 的 $h=(0,3)$ 有 $1\,122$ 条负轨道对与 $473$ 个无定义负对，$C_6$ 的 $h=(2,3)$ 为 $140$ 与 $7$，$W_4$ 的 $h=(0,3)$ 为 $350$ 与 $134$；(b) 沿 $Q$ 的 $v$-臂作边交换在 $K_4$ 的 $h=(0,1)$ 上 $40/40$ 失败，$K_5$ 的 $h=(3,4)$ 为 $276$ 与 $246$，$C_6$ 的 $h=(3,4)$ 为 $56$ 与 $56$；(c) 八个乘积支配式（如 $c_0n_1\succeq n_0e_1$、$c_0n_1+n_0c_1\succeq n_0e_1+e_0n_1$）各自在具名图 $39$ 条边上至少 $14$ 条取负（多者 $39/39$），随机 $833$ 条边上亦大面积取负；(d) 仅用转移表的抽象数据不能推出 $C\succeq0$（$t=0.2,0.5,1$ 各 $50\,000$ 组随机数据中约 $1.7\%$ 取负）。故交叉项引理必须用图几何，不能由计数代数单独推出。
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
i0 = next(i for i, l in enumerate(lines) if l.startswith('最新 R = R2324-A'))
assert lines[i0 + 2].startswith('结论：') and lines[i0 + 4].startswith('下一步（唯一）：①')
NEW00 = [
    '最新 R = R2325-A：**叶子剥离 $T_{\\rm c}(H)=(1+mt)^2T_{\\rm c}(H-x)$（PROVED）** 加基类连接子闭式（PROVED，$60/60$ 门），把基类正性压成有限连接子不等式；交叉项引理 $C_h\\succeq0$ 仍是 $\\mathcal K$ 的唯一条件，本轮给出四个否证（$\\tau$ 对合把 $(n,e)$ 打到 $(e,n)$；八个乘积支配式全败；抽象转移数据不足；抽象连接子参数不足）。$\\mathcal K$ 仍为 `CONDITIONAL`；P1a 未达成；$(U)$ 未动。',
    '',
    '结论：$\\mathcal K$ 只须在无叶图上处理，基类已闭式化，残余仍是 $C_h$ 的两格支配；$\\mathcal K$ 无一般证明。',
    '',
    '下一步（唯一）：① 交叉项引理第二轮（用基类闭式与 $v$-臂几何；若仍无纸面推进即降级）；② 回 R2312-A(iv) 的 $\\partial\'$ 与紧化边界成对；③ 低优先：$(U)$ 的 F24 余项定号、Cao 条件化 $\\theta$、$\\bar\\pi$ 与 $\\mathcal D$。',
]
for l in NEW00:
    assert l.count('$') % 2 == 0, l[:60]
lines[i0:i0 + 5] = NEW00
s = '\n'.join(lines)

lines = s.split('\n')
j = next(i for i, l in enumerate(lines) if l.startswith('当前队首（2026-11-06，R2324-A 后）'))
NEWQ = ('当前队首（2026-11-06，R2325-A 后）：① 证交叉项引理 $C_h\\succeq_{\\rm coeff}0$ 的两格支配'
        '（已用一轮：$\\tau$ 对合与乘积支配式被否；剩一轮，用基类闭式与 $v$-臂几何）；'
        '② 若①两轮无纸面推进，回 R2312-A(iv) 的 $\\partial\'$ 与紧化边界成对；③ 低优先：$(U)$ 的 F24 余项定号、'
        'Cao 条件化 $\\theta$、$\\bar\\pi$ 与 $\\mathcal D$。两项两轮无实质推进则回到 $(L)$ 的层熵律。'
        '历史分层路线保留如下，不再作为主攻。')
assert NEWQ.count('$') % 2 == 0
lines[j] = NEWQ
s = '\n'.join(lines)

lines = s.split('\n')
k = next(i for i, l in enumerate(lines) if l.startswith('R2324 弧审稿结论'))
REV = ('R2325 弧审稿结论（顶刊审稿人对抗审查，增量）。档次：叶子剥离与基类连接子闭式是 $T_{\\rm c}$ 侧两条新的无条件结构引理，'
       '把树族与基类分别消去、闭式化；逐森林 $K$-表与转移表把交叉项压到 $(n,e)/(e,n)$ 两格；属结构定理与瓶颈刻画级增量，'
       '仍不含 P1a 定理。硬伤：① 基类闭式只在简单图 $60$ 例验证，多重图推广须补 $m_i m_j$ 系数；'
       '② 四个否证都是有限门或有限数据，不能写成「$\\tau$ 与乘积支配不可能」的一般命题；'
       '③ 抽象数据反例说明还需图几何，但不排除存在别的纯代数改写；'
       '④ 若交叉项第二轮仍不能给出两格注入或符号反转对合，按队列回 $\\partial\'$。')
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
        if s2 == s:
            break
        s = s2
    nl2, nb2 = s.count('\n'), len(s.encode('utf-8'))
    if '(Δ行 +AAA' not in s and (nl2 - orig_lines, nb2 - orig_bytes) == (nl - orig_lines, nb - orig_bytes):
        break
assert '(Δ行 +AAA' not in s

bak = os.path.join(ROOT, 'logs', 'backups', '随机图去环数.md.r2325.bak')
os.makedirs(os.path.dirname(bak), exist_ok=True)
shutil.copy2(DOC, bak)
tmp = DOC + '.tmp'
with io.open(tmp, 'w', encoding='utf-8', newline='\n') as f:
    f.write(s)
os.replace(tmp, DOC)
print('backup', bak)
print('orig', (orig_lines, orig_bytes), 'new', (s.count('\n'), len(s.encode('utf-8'))),
      'delta', (s.count('\n') - orig_lines, len(s.encode('utf-8')) - orig_bytes))
