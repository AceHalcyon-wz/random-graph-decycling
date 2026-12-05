# -*- coding: utf-8 -*-
"""R1521 入档：修残留 'τ-不变' 权威表述；补 R1521-A（分层引理 PROVED）+ R1521-B（中点块猜想否证 + Δ 恒等式复核）。"""
import os, shutil, time, io, json

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DOC = os.path.join(ROOT, '随机图去环数.md')
AG = os.path.join(ROOT, 'AGENT.md')
RM = os.path.join(ROOT, 'research', 'README.md')
BK = os.path.join(ROOT, 'logs', 'backups')
ts = time.strftime('%Y%m%d_%H%M%S')
os.makedirs(BK, exist_ok=True)
for p in (DOC, AG, RM):
    shutil.copyfile(p, os.path.join(BK, os.path.basename(p).replace('.md', '_' + ts + '.md')))


def load(p):
    with io.open(p, encoding='utf-8') as f:
        return f.read()


def save(p, s):
    tmp = p + '.tmp'
    with io.open(tmp, 'w', encoding='utf-8', newline='\n') as f:
        f.write(s)
    os.replace(tmp, p)


def rep(s, old, new, what):
    k = s.count(old)
    assert k == 1, '%s count %d' % (what, k)
    return s.replace(old, new)


doc = load(DOC)
n0, b0 = doc.count('\n') + 1, len(doc.encode('utf-8'))

# ---- 1. 修三处残留权威表述 ----
doc = rep(doc, '**R1518-C** 分量 $\\tau$-不变 $3447/3447$ 且 $m=2n-4$ 时',
          '**R1518-C** 分量类型多重集 $\\tau$-对称 $3447/3447$（真 $\\tau$-不变性已撤销，'
          'R1520-A）且 $m=2n-4$ 时', 'GAP60-row')
doc = rep(doc, '分量结构只满足 $\\tau$-不变与层平衡 (ii)',
          '分量结构只满足类型多重集 $\\tau$-对称与层平衡 (ii)', 'R1518C-iv')
doc = rep(doc, 'GAP-60 已局部化为分量级 $\\tau$-不变 $+$ $\\Delta_{\\rm comp}=0$'
               '（R1518-C，无纸面骨架）',
          'GAP-60 已局部化为分量级类型多重集 $\\tau$-对称 $+$ $\\Delta_{\\rm comp}=0$'
          '（R1518-C；真 $\\tau$-不变性已撤销，R1520-A；无纸面骨架）', 'S124')

# ---- 2. §9.4 新增 R1521-A / R1521-B ----
R1521 = (
    '**R1521-A（翻转图分层引理；PROVED）**：翻转 $(A,B)\\to(A+e,B-e)$ 合法时，$A$ 恰减少'
    '一个分量（$e$ 两端在 $A$ 的不同分量），故 $c_A\\mapsto c_A-1$、$c_B\\mapsto c_B+1$；'
    '反向翻转对称。$\\Longrightarrow$ (i) 每个连通分量内 $c_A$ 沿路径严格按 $\\pm1$ 走，'
    '分量落在**连续层** $c_A=a,a+1,\\dots,b$；(ii) 分量按 $c_A$ 奇偶**二分**；(iii) '
    '$c_A+c_B=2n-m$（R1516-C）在每个顶点成立，故沿分量恒定（与 (i) 相容）。'
    '注：$m=2n-4$ 时层窗是 $c_A\\in\\{1,2,3\\}$（$c_A=4$ 需 $c_B=0$ 不可能），'
    '与 R1518f 的 $L_1/L_2/L_3$ 分层一致，且 $\\#L_3=\\#L_1$ 意味着分量在同一奇偶类内'
    ' $L_3\\leftrightarrow L_1$ 计数相等（机制未证）。｜PROVED（初等）｜`research/r1521a_middle.py`\n'
    '**R1521-B（"中点块"猜想否证；`COMPUTATIONALLY_VERIFIED`）**：猜想（由 $B$ 为生成树、'
    '$A$ 为三块收缩得三点商图，误推跨界 $B$ 边数恒 $=2$ 故 $(S,I)$ 前向度恒 $2$）：'
    '**假**。$n=8,9,10$、$m=2n-4$、$42$ 实例 / $2992$ 个 $(S,I)$ 染色：前向度分布 $='
    '\\{2{:}192,3{:}292,4{:}332,5{:}556,6{:}676,7{:}584,8{:}300,9{:}60\\}$'
    '（仅 $192/2992=6.4\\%$ 等于 $2$）；错因 $=$ 收缩论证要求 $B$ 在每个 $A$ 块内恰为生成树，'
    '实则只是森林（内部边数可少于 $\\vert c\\vert-1$），故商图可有环（$3$ 点商图可有 $3\\sim9$ 条'
    '跨界边）。随之的「中点块含 $g$ $\\Longrightarrow$ 无负类邻居」判据亦无法定义'
    '（$1588/2992$ 个染色无度为 $2$ 的商图块）。**正面副产品**：同批 $42$ 实例上恒等式 '
    '$\\Delta:=c_{SI}-c_{T1T2}-c_{PT1}-c_{PT2}=0$ 全部成立（$42/42$；复核 $c_{SI}-(c_{\\rm neg}'
    '-c_{PP})=2992-(4090-1098)=0$，由 $c_{PS}=0$ 于 $m=2n-4$），且负类染色的 $(S,I)$ 前驱个数'
    '分布 $=\\{0{:}648,1{:}2488,2{:}366,3{:}468,4{:}83,5{:}32,6{:}1,7{:}4\\}$（$4090$ 个负类'
    '染色；总前驱 $5150$）$\\Longrightarrow$ 单边匹配无望的定量刻画：'
    '$648$ 个负类染色一个 $(S,I)$ 前驱都没有。｜`COMPUTATIONALLY_VERIFIED`｜'
    '`research/r1521a_middle.py`、`r1521d_fwddeg.py`、`r1521a_middle.json`\n'
    '**审稿结论（R1521 里程碑，增量）**：增量 $=$ 分层引理（PROVED，初等，但把 R1516-C 的'
    '全局层和常数升级为分量级层窗/二分）+ 一条自造猜想的否证（含错因与正确替代）。'
    '**学术档次**：二区不变；**硬伤**：① 分层引理无独立价值（初等）；② 否证只清理论，'
    '不推进 GAP-60；③ 前驱分布仅 $n\\le10$。**升档路径**：用分层引理 $+$ R1517-A 像结构'
    '做**层内**双计数（$L_3\\to L_2$ 的边的类型分解），或证 $\\#L_3=\\#L_1$ 的层反射。\n')
doc = rep(doc, '**审稿结论（R1520 里程碑，增量）**', R1521 + '**审稿结论（R1520 里程碑，增量）**',
          'S94-R1521')

# ---- 3. GAP-60 追加 ----
doc = rep(doc, '注入/匹配的失败不来自孤立点',
          '注入/匹配的失败不来自孤立点；**R1521-B** 给出前驱分布量化：$648/4090$ 个负类染色'
          '$0$ 个 $(S,I)$ 前驱（$n\\le10$）；分层引理 R1521-A 把分量限制在连续层', 'GAP60-tail')

# ---- 4. GAP-63 追加 ----
doc = rep(doc, '保留的是类型多重集对称 $+$ 层平衡 |',
          '保留的是类型多重集对称 $+$ 层平衡；**R1521-A**（PROVED）：分量落在连续 $c_A$ 层且'
          '按 $c_A$ 奇偶二分 |', 'GAP63-tail')

# ---- 5. H-ac 之后追加 H-ae ----
HAE = ('| **H-ae** | $\\Delta$ 侧新增两条：分层引理（R1521-A，PROVED，分量按 $c_A$ 分层/二分）'
       '与"中点块"猜想的否证（R1521-B）；同时确认 $m=2n-4$ 上 $\\Delta=0$ 于新批次 $42/42$，'
       '并给出负类染色的 $(S,I)$ 前驱分布（$648/4090$ 无前驱） | 手稿可用分层引理组织 GAP-60 的'
       '层内双计数；不得把"跨界 $B$ 边恒 $2$"或"中点块含 $g$ 判定"写成引理（已否证）；'
       '前驱分布仅计算级 |\n')
doc = rep(doc, '下一攻击面只能是多步链/多分量耦合或全新恒等式 |\n',
          '下一攻击面只能是多步链/多分量耦合或全新恒等式 |\n' + HAE, 'H-ae')

# ---- 6. 附录 A.4 追加 R1521 行 ----
A4 = ('| R1521 | (a) 分层引理（PROVED）：每次翻转 $c_A\\mapsto c_A\\pm1$ $\\Longrightarrow$ '
      '分量落在连续层、按 $c_A$ 奇偶二分；(b) "中点块"猜想否证（跨界 $B$ 边恒 $2$ 假，'
      '$2800/2992$ 反例）；(c) $m=2n-4$ 上 $\\Delta=0$ 新批 $42/42$，负类染色 $(S,I)$ 前驱分布'
      ' $\\{0:648,1:2488,\\dots\\}$ | (a) PROVED ｜ (b)(c) `COMPUTATIONALLY_VERIFIED` |\n')
lines = doc.split('\n')
idx = [i for i, L in enumerate(lines) if L.startswith('| R1520 |')]
assert len(idx) == 1, 'A4 R1520 anchor %d' % len(idx)
lines.insert(idx[0] + 1, A4.rstrip('\n'))
doc = '\n'.join(lines)

n1, b1 = doc.count('\n') + 1, len(doc.encode('utf-8'))
save(DOC, doc)
print('DOC', (n0, b0), '->', (n1, b1))

# ---- 7. AGENT.md ----
ag = load(AG)
n0, b0 = ag.count('\n') + 1, len(ag.encode('utf-8'))
ag = rep(ag, '孤立染色结构定理（R1520-B：无合法翻转 $\\iff$ 分块双生成树 '
             '$\\Longrightarrow$ $t_A=t_B$、$(S,I)$ 永不孤立）；$(S,I)\\to$ 负类翻转距离 $\\le3$（R1520-C）',
         '孤立染色结构定理（R1520-B：无合法翻转 $\\iff$ 分块双生成树 $\\Longrightarrow$ '
         '$t_A=t_B$、$(S,I)$ 永不孤立）；$(S,I)\\to$ 负类翻转距离 $\\le3$（R1520-C）；'
         '分层引理（R1521-A，PROVED：翻转改 $c_A$ 恰 $\\pm1$）；"中点块"猜想否证（R1521-B）',
         'AG-98')
n1, b1 = ag.count('\n') + 1, len(ag.encode('utf-8'))
save(AG, ag)
print('AGENT', (n0, b0), '->', (n1, b1))

# ---- 8. research/README ----
rm = load(RM)
n0, b0 = rm.count('\n') + 1, len(rm.encode('utf-8'))
rm = rm + ('\n**R1521（翻转图分层）**：`r1521a_middle.py`（分层引理 PROVED：翻转改 $c_A$ 恰 '
           '$\\pm1$；"中点块/跨界边恒 2"猜想否证 $2800/2992$；$m=2n-4$ 上 $\\Delta=0$ $42/42$；'
           '负类染色 $(S,I)$ 前驱分布）、`r1521b_doc_update.py`（入档脚本）。\n')
n1, b1 = rm.count('\n') + 1, len(rm.encode('utf-8'))
save(RM, rm)
print('README', (n0, b0), '->', (n1, b1))

d2 = load(DOC)
for t in ('R1521-A（翻转图分层引理', 'R1521-B（"中点块"猜想否证',
          '**审稿结论（R1521 里程碑，增量）**', '| R1521 |', '**H-ae**'):
    assert d2.count(t) >= 1, 'grep fail ' + t
assert d2.count('R1521-B** 给出前驱分布量化') == 1
print('GREP OK; doc lines', d2.count('\n') + 1)