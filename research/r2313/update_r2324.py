# -*- coding: utf-8 -*-
"""Append R2324-A, update 0.0 block, 10.5 queue, 11.6 review."""
import io, os, shutil, sys

ROOT = r'D:/Users/15272/Desktop/AI4MATH'
DOC = os.path.join(ROOT, '随机图去环数.md')

s = io.open(DOC, encoding='utf-8', newline='').read()
orig = s
orig_lines = s.count('\n')
orig_bytes = len(s.encode('utf-8'))

BLOCK = r'''**R2324-A（$T_{\rm c}$ 的全边删除--收缩递归与交叉项引理；PROVED--归约 加 CONDITIONAL）**：探针头：$\mathcal G=T_{\rm c}\succeq_{\rm coeff}0$（取自 §0.0 的 $\mathcal K$），对象 = 带三元标号的无向多重图上的 $T_{\rm c}=Z_AZ_B-nZ$，量词 = 每多重图、每三点标号（允许重合）、每边、每系数，定义域 = 无向多重图（平行边保留，环删去），状态 `CONDITIONAL`（唯一条件为 (ii) 的交叉项引理）；$\mathcal P_1$ = 交叉项的两格支配，$\mathcal P_2$ = 递归基例与终止性。
**R2324-A(i)（递归恒等式；PROVED）**：设标号 $\mu:\{u,v,w\}\to V(H)$ 可重合，$h$ 为任一边，$H_0=H-h$，$H_1=H/h$，$\mu'$ 为 $\mu$ 在收缩下的像。五类计数满足 $X_H=X_0+tX_1$（$X\in\{n,a,b,c,e\}$），故
$$T_{\rm c}(H;\mu)=T_{\rm c}(H_0;\mu)+t^2T_{\rm c}(H_1;\mu')+t\,C_h,\qquad C_h=X_0Y_1+X_1Y_0-N_0Z_1-N_1Z_0,$$
其中 $X=Z_A=n+b+c$，$Y=Z_B=n+a+c$，$N=n$，$Z=Z_H$；$m=0$ 时 $T_{\rm c}=0$。于是 $\mathcal K$ 归约为单条交叉项引理，归纳只依赖边数递减。
**R2324-A(ii)（交叉项引理；唯一缺口，`COMPUTATIONALLY_VERIFIED`）**：$C_h\succeq_{\rm coeff}0$ 对一切 $(H,\mu,h)$。逐森林展开：$C_h\,t=\sum_{F,Q}\kappa(\operatorname{cl}F,\operatorname{cl}Q)\,t^{\vert F\vert+\vert Q\vert}$，$F$ 遍取 $H_0$ 的森林，$Q$ 遍取 $H$ 的含 $h$ 的森林；$\kappa(x,y)=1[x\in A]1[y\in B]+1[y\in A]1[x\in B]-1[x=n]-1[y=n]$，$A=\{n,b,c\}$，$B=\{n,a,c\}$。$\kappa$ 仅在 $(n,e)$ 与 $(e,n)$ 取 $-1$，在 $(n,c),(a,b),(a,c),(b,a),(b,c),(c,n),(c,a),(c,b)$ 取 $1$，在 $(c,c)$ 取 $2$，其余为 $0$。故交叉项引理等价于两格支配：$(n,e)$ 与 $(e,n)$ 两类对不超过其余九格。
**R2324-A(iii)（门）**：广义门（标号可重合、边可触终端）$1\,049$ 条边零负例（随机 $n=3..6$）；原设门（三标号互异、$h$ 不触终端）$398$ 条边零负例；七具名图 $K_4,K_5,K_6,Q_3,K_{3,3},C_6$ 与 $3\times3$ 网格的完整证书树 $18\,813$ 节点（交叉项 $9\,403$ 条）逐节点恒等式精确成立且 $C_h\ge0$，另有 $40$ 个随机标号随机图零负例；脚本 `research/r2313/general_dc.py`、`gen_proof.py`、`cstress.py`、`fastclass.py`。有限门不构成证明。
**R2324-A(iv)（闭式与一致性）**：精确得 $T_{\rm c}(C_n)=t^{n-2}(1+t)^{n-2}$（$n=3..6$），$T_{\rm c}(K_5)=t(1+17t+119t^2+419t^3+775t^4+625t^5)$ 与 R1765-B 的 $K_5$ 闭式逐位一致，$T_{\rm c}(K_{3,3})=3t^2(3t+1)^4(3t^2+2t+1)$；顶层壳 $[t^{2n-4}]T_{\rm c}$ 等于类 $c$ 多项式首项系数的平方，十二具名图全成立，与 R2318-A 相容。
**R2324-A(v)（两条旧路线否证）**：更强两事件负相关 $Z_AZ_B\succeq_{\rm coeff}(n+c)Z$ 在九个非平凡具名图上全部失败（$K_4$ 的差为 $-2t^2(32t^3+30t^2+10t+1)$，$C_5$ 的差为 $-t^4(5t^3+9t^2+7t+2)$）；朴素注入 $(A,B)\mapsto(A\cap B,A\cup B)$ 非单射且像多为环（$K_5$ 源 $3\,675$、合法 $1\,197$、像 $783$；$C_5$ 为 $63,51,33$；$Q_3$ 为 $444\,000,107\,268,29\,788$）。二者均被 (i)--(ii) 取代。
(Δ行 +AAA, ΔB +BBB)
'''

# sanity checks on block
assert '|' not in BLOCK, 'pipe found'
for ch in ('\x0b', '\x0c', '\r', '\t'):
    assert ch not in BLOCK, repr(ch)
for ln in BLOCK.split('\n'):
    assert ln.count('$') % 2 == 0, ('odd dollars', ln[:80])

ANCHOR = '### 2.2 $(L)$ 的七个等价投影（同一标量）'
assert s.count(ANCHOR) == 1
s = s.replace(ANCHOR, BLOCK + '\n' + ANCHOR, 1)

lines = s.split('\n')
# ---- 0.0 block: indices of lines starting with the R2323 marker
i0 = next(i for i, l in enumerate(lines) if l.startswith('最新 R = R2323-A'))
assert lines[i0 + 1] == ''
assert lines[i0 + 2].startswith('结论：')
assert lines[i0 + 4].startswith('下一步（唯一）：① 构造')
assert lines[i0 + 5] == ''
NEW00 = [
    '最新 R = R2324-A：**全边删除--收缩递归 $T_{\\rm c}(H;\\mu)=T_0+t^2T_1+tC_h$**（PROVED），$\\mathcal K$ 归约为单条交叉项引理 $C_h\\succeq0$；逐森林展开把 $C_h$ 压成两格支配（负格恰为 $(n,e)$ 与 $(e,n)$）。广义门 $1\\,049$ 边与七具名图证书树 $18\\,813$ 节点零负例；$T_{\\rm c}(C_n)=t^{n-2}(1+t)^{n-2}$ 等闭式与顶层平方恒等式相容。$\\mathcal K$ 现为 `CONDITIONAL`（唯一条件 = 交叉项引理）；P1a 未达成；$(U)$ 未动。',
    '',
    '结论：$\\mathcal K$ 的残余从五类计数不等式压成单条双线性交叉项的两格支配，且删除--收缩归纳只依赖边数递减；$\\mathcal K$ 无一般证明。',
    '',
    '下一步（唯一）：① 证交叉项引理的两格支配（$(n,e)/(e,n)$ 到其余九格的注入或符号反转对合，两轮内）；② 若①两轮无纸面推进，回 R2312-A(iv) 的 $\\partial\'$ 与紧化边界成对；③ 低优先：$(U)$ 的 F24 余项定号、Cao 条件化 $\\theta$、$\\bar\\pi$ 与 $\\mathcal D$。',
]
for l in NEW00:
    assert l.count('$') % 2 == 0, l[:60]
lines[i0:i0 + 5] = NEW00
s = '\n'.join(lines)

# ---- 10.5 queue line
lines = s.split('\n')
j = next(i for i, l in enumerate(lines) if l.startswith('当前队首（2026-11-06，R2323-A 后）'))
NEWQ = ('当前队首（2026-11-06，R2324-A 后）：① 证交叉项引理 $C_h\\succeq_{\\rm coeff}0$ 的两格支配'
        '（$(n,e)/(e,n)$ 到其余九格的注入或符号反转对合；两轮内）；② 若①两轮无纸面推进，'
        '回 R2312-A(iv) 的 $\\partial\'$ 与紧化边界成对；③ 低优先：$(U)$ 的 F24 余项定号、'
        'Cao 条件化 $\\theta$、$\\bar\\pi$ 与 $\\mathcal D$。两项两轮无实质推进则回到 $(L)$ 的层熵律。'
        '历史分层路线保留如下，不再作为主攻。')
assert NEWQ.count('$') % 2 == 0
lines[j] = NEWQ
s = '\n'.join(lines)

# ---- 11.6 review line after R2323 review
lines = s.split('\n')
k = next(i for i, l in enumerate(lines) if l.startswith('R2323 弧审稿结论'))
REV = ('R2324 弧审稿结论（顶刊审稿人对抗审查，增量）。档次：$T_{\\rm c}$ 的全边删除--收缩递归加交叉项的逐森林两格刻画，'
       '把 $\\mathcal K$ 从五类计数不等式压成单条双线性不等式；若交叉项引理获证则 $\\mathcal K$ 无条件闭合，属结构定理级突破候选，'
       '当前唯一承重件仍是有限门证据，期刊档次不变（二区）。硬伤：① 交叉项引理只在 $1\\,049$ 条广义边与 $18\\,813$ 节点证书树上验证，'
       '不得写成已证 $\\mathcal K$；② 递归用到标号重合与多重图，引用时必须声明环删去、平行边保留的口径；'
       '③ 两格非负性是对固定分解而言，换分解可能移动负格位置，不得据此断言负格唯一；'
       '④ 若两轮内不能把两格支配化为显式注入或对合，按队列回 $\\partial\'$。')
assert REV.count('$') % 2 == 0
lines.insert(k + 1, REV)
s = '\n'.join(lines)

# ---- delta lines (iterate to fixed point)
def stats(t):
    return t.count('\n'), len(t.encode('utf-8'))

for _ in range(6):
    nl, nb = stats(s)
    dl, db = nl - orig_lines, nb - orig_bytes
    newpair = '(Δ行 %+d, ΔB %+d)' % (dl, db)
    if '(Δ行 +AAA, ΔB +BBB)' in s:
        s = s.replace('(Δ行 +AAA, ΔB +BBB)', newpair, 1)
    else:
        import re
        s2, cnt = re.subn(r'\(Δ行 [+-]\d+, ΔB [+-]\d+\)', newpair, s, count=1)
        if s2 == s:
            break
        s = s2
    if '(Δ行 +AAA' not in s:
        nl2, nb2 = stats(s)
        if (nl2 - orig_lines, nb2 - orig_bytes) == (dl, db):
            break

assert '(Δ行 +AAA' not in s
assert '|' not in s.split('\n')[0]  # trivial; full pipe check below
assert '\x0b' not in s and '\x0c' not in s and '\r' not in s

# backup + atomic write
bak = os.path.join(ROOT, 'logs', 'backups', '随机图去环数.md.r2324.bak')
os.makedirs(os.path.dirname(bak), exist_ok=True)
shutil.copy2(DOC, bak)
tmp = DOC + '.tmp'
with io.open(tmp, 'w', encoding='utf-8', newline='\n') as f:
    f.write(s)
os.replace(tmp, DOC)

print('backup', bak)
print('orig', stats(orig), 'new', stats(s), 'delta', (stats(s)[0]-orig_lines, stats(s)[1]-orig_bytes))
