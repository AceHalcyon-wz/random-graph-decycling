# -*- coding: utf-8 -*-
"""R1519-A / R1519-B 入档 + GAP-60 追加 + H-ac + 附录 A.4/B + README + AGENT。
协议：备份 -> 锚点断言唯一 -> 插入 -> 原子写 -> 打印差分。
"""
import os, shutil, time, io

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


def ins_before(s, anchor, block, what):
    k = s.count(anchor)
    assert k == 1, '%s anchor count %d' % (what, k)
    return s.replace(anchor, block + anchor)


def append_row(s, anchor, add, what):
    k = s.count(anchor)
    assert k == 1, '%s anchor count %d (%r)' % (what, k, anchor)
    return s.replace(anchor, anchor + add)


# ---------------- 主文档 ----------------
doc = load(DOC)
n0, b0 = doc.count('\n') + 1, len(doc.encode('utf-8'))

S94 = (
    '**R1519-A（单边翻转注入/Hall 整族判死；`COMPUTATIONALLY_VERIFIED`）**：在 $m=2n-4$ 域'
    '（三批共 $36+60+72$ 个非平凡实例，全部含 $(S,I)$ 染色）上系统检验"用单边翻转构造'
    '$(S,I)\\leftrightarrow$ 四负类双射/注入"的全部自然方案：(i) 负类 $\\to(S,I)$ 的三条'
    '规范选边规则（按角色键取首/末/中位）**目标型全错**（$0/36$，碰撞 $4048$）——单边'
    '反向移动几乎从不把负类送回极值层；(ii) $(S,I)\\to$ 负类的三条规则目标型全对'
    '（$36/36$）且近乎单射（$29$–$33/36$），但**覆盖负类 $0/36$** $\\Longrightarrow$ '
    '既非满射也非对合；(iii) 十二条"好边按角色取首/末"规则在 $60$ 实例上失效 $9$–$24$ 条'
    '（碰撞 $560$–$1992$）；(iv) 更一般形态（$72$ 实例、$8310$ 条翻转边）上所有"好边"规则'
    '失效 $13$–$26/72$（`bad`$=0$：规则选出的边确是好边，但像不闭合），单边翻转二部图的'
    '完美匹配 $32/72$ 失败；(v) **好边存在率仅 $15.2\\%$**（$1118/7336$ 个 $(S,I)$ 染色'
    '无任何好边，$\\mathrm{fwd}$ 邻居全为 $\\eta=0$ 类）$\\Longrightarrow$ 单边注入/匹配'
    '在 (CS-R) 域**原理上**不可能，GAP-60 的证明须 $\\ge2$ 步或非局部。附：$(S,I)$ 的 '
    '$B$ 限制在每个 $A$ 分量内部可以断开，故 $\\mathrm{fwd}$ 度 $=2..7$ 可变（"跨 $A$ 分量'
    '边数恒 $=2$"是错推理，与 D-179 一致）。｜`COMPUTATIONALLY_VERIFIED`｜'
    '`research/r1519c_injection.py`、`r1519d_injection.py`、`r1519e_good.py`、'
    '`r1519b_rules.py`\n'
    '**R1519-B（$\\eta$ 的散度表示 no-go；`COMPUTATIONALLY_VERIFIED`）**：检验是否存在'
    ' $f:V(\\Gamma)\\to\\mathbb{Q}$ 使沿每条单边翻转边 $\\eta(v)-\\eta(w)=f(v)-f(w)$'
    '（即 $\\eta$ 是翻转图上的"守恒/散度"量；若存在，分量平衡就有局部机制）：精确有理数'
    '高斯消元显示多数小分量可行，但**不可行分量恰由 $(P,P)$ 顶点造成**（$\\eta\\equiv-1$ '
    '且两侧无对边）；把 $PP$ 贡献整体吸收后系统恒可行 $\\Longrightarrow$ 该路线无信息量，'
    '分量平衡是**真正的全局现象**，不存在守恒律/梯度机制。｜`COMPUTATIONALLY_VERIFIED`｜'
    '`research/r1519f_divergence.py`、`r1519h_divergence2.py`\n'
)
doc = ins_before(doc, '**审稿结论（R1518 里程碑，增量）**', S94, 'S94')

# GAP-60 行末追加（锚点=该行结尾的独有子串）
G60 = ('；**R1519-A** 进一步判死整族：$15.2\\%$ 的 $(S,I)$ 染色无好边'
       '（$1118/7336$）、单边完美匹配 $32/72$ 失败、所有规范选边规则失效 $13$–$26/72$ '
       '$\\Longrightarrow$ 任何"单边注入/匹配/守恒律"论证原理上失败')
doc = append_row(doc, '**R1518-C** 分量 $\\tau$-不变 $3447/3447$ 且 $m=2n-4$ 时 $2832/2832$ 分量满足 $\\#L_3=\\#L_1$、$e_{32}=e_{21}$',
                 G60, 'GAP60')

# §12.3 H-ac
HAC = ('| **H-ac** | $\\Delta$ 侧主攻方案（单边翻转注入/Hall/规范选边/散度守恒）已被整族判死：'
       '$15.2\\%$ 的 $(S,I)$ 染色无好边（$1118/7336$）、完美匹配 $32/72$ 失败、'
       '$12$ 条规范选边规则失效 $9$–$26/72$、$\\eta$ 无散度表示（R1519-A/B）$\\Longrightarrow$ '
       '(CS)/(GAP-60) 的证明必须 $\\ge2$ 步或非局部；$\\Delta$ 侧纸面骨架仍为零 | '
       '不得把"找双射"写成主攻路线；手稿须把 R1519 的 no-go 作为机制边界陈述，'
       '下一攻击面只能是多步链/多分量耦合或全新恒等式 |\n')
doc = append_row(doc, '分量律标 `COMPUTATIONALLY_VERIFIED`（$n\\le10$） |\n', HAC, 'Hac')

# 附录 A.4
A4 = ('| R1519 | (a) 单边翻转注入/Hall 整族判死：负类$\\to$SI 目标型全错（$0/36$）、'
      'SI$\\to$负类覆盖 $0/36$、$12$ 条规范选边失效 $9$–$26/72$、完美匹配 $32/72$ 失败、'
      '无好边 SI 占 $15.2\\%$（$1118/7336$）；(b) $\\eta$ 无散度表示（$PP$ 吸收后恒可行，无信息量） '
      '| `COMPUTATIONALLY_VERIFIED` |\n')
anchor_a4 = ('| R1518 | (a) 度 $2$ 消去 $S(U)=2S(U-z)+S((U-z)+xy)$（$GPL$ $h=2$）$+$ trim $+$ '
             '终端边消没 $\\Longrightarrow$ $(\\mathrm{CS})\\iff(\\mathrm{CS}\\text{-}\\mathrm R)$ '
             '自足归约，$290/290$；(b) 核类普查 $6$ 实例/$364$ 分量，$S>0,\\Delta<0,S_{\\rm comp}>0,'
             '\\Delta_{\\rm comp}<0$ 全 $0$；(c) 分量 $\\tau$-不变 $3447/3447$、$m=2n-4$ 分量内 '
             '$\\#L_3=\\#L_1$、$e_{32}=e_{21}$、$\\Delta_{\\rm comp}=0$（$3443/3447$）；'
             '$L_2=2L_3$ 假（$1984/3447$） | (a) PROVED ｜ (b)(c) COMPUTATIONALLY_VERIFIED |\n')
doc = append_row(doc, anchor_a4, A4, 'A4')

# 附录 B: D-181/182/183
DB = ('| D-181 | **$\\eta$ 不是翻转图上的散度**：$(P,P)$ 顶点（$\\eta\\equiv-1$、两侧无对边）'
      '破坏精确性；吸收 $PP$ 后系统恒可行 $\\Longrightarrow$ 分量平衡无"守恒律"机制 | '
      '禁"梯度/散度/势函数"解释分量平衡（R1519-B） |\n'
      '| D-182 | **"按角色规范选好边"整族失效**：`bad`$=0$（所选边确是好边）但像不闭合、'
      '匹配失败（$13$–$26/72$）；且 $15.2\\%$ 的 $(S,I)$ 无好边 | 选边必须依赖染色本身；'
      '不得假设"存在规范选边规则" |\n'
      '| D-183 | **$B$ 在 $A$ 分量内部可断开**：商图有环 $\\not\\Rightarrow$ $B$ 有环'
      '（$B$ 只在终端连通性上是"树"）；$(S,I)$ 的 $\\mathrm{fwd}$ 度 $=2..7$ 可变，'
      '"跨 $A$ 分量边数恒 $=2$"是错推理 | 度分布须实测，禁由"$B$ 是树"直接推 $2$ |\n')
doc = append_row(doc, '| D-180 | **「$L_2=2L_3$」伪律**：早期 $3$ 个实例巧合成立，$3447$ 分量普查否证（$1984/3447$）；反例 $n=8,m=12$：$L_3=30,L_2=52,L_1=30$ | 分量结构只信 $\\tau$-不变与 $m=2n-4$ 的 $\\#L_3=\\#L_1$/$e_{32}=e_{21}$；先普查再称「律」 |\n',
                 DB, 'DB')

n1, b1 = doc.count('\n') + 1, len(doc.encode('utf-8'))
save(DOC, doc)
print('DOC', (n0, b0), '->', (n1, b1))

# ---------------- AGENT.md ----------------
ag = load(AG)
n0, b0 = ag.count('\n') + 1, len(ag.encode('utf-8'))
AGADD = ('；单边翻转注入/Hall/规范选边/散度**整族判死**（R1519：无好边 SI 占 $15.2\\%$、'
         '匹配 $32/72$ 失败）')
ag = append_row(ag, '分支边分类 $+$ 单边匹配 no-go（R1517-A/B）；分量 $\\tau$-不变 $/$ '
                    '$\\Delta_{\\rm comp}\\ge0$（R1518-C）', AGADD, 'AGENT F28')
n1, b1 = ag.count('\n') + 1, len(ag.encode('utf-8'))
save(AG, ag)
print('AGENT', (n0, b0), '->', (n1, b1))

# ---------------- research/README.md ----------------
rm = load(RM)
n0, b0 = rm.count('\n') + 1, len(rm.encode('utf-8'))
RMTXT = ('\n**R1519（$\\Delta$ 侧整族判死）**：`r1519b_rules.py`（有序目标规则：'
         '负类$\\to$SI 目标型全错、SI$\\to$负类覆盖 $0/36$）、`r1519c_injection.py`'
         '（$60$ 实例 $12$ 条规范选边失效 $9$–$24$）、`r1519d_injection.py`'
         '（$72$ 实例：完美匹配 $32/72$ 失败、规则失效 $13$–$26$，`bad`$=0$）、'
         '`r1519e_good.py`（无好边 SI 占 $15.2\\%$；规则碰撞 $572$–$688$）、'
         '`r1519f_divergence.py` / `r1519h_divergence2.py`（$\\eta$ 散度表示：'
         '$PP$ 吸收后恒可行，无信息量）、`r1519a_si_bijection.py`（截面映射普查）。'
         '结论：单边注入/匹配/守恒律族**原理上不可能**（R1519-A/B）。\n')
rm = rm + RMTXT
n1, b1 = rm.count('\n') + 1, len(rm.encode('utf-8'))
save(RM, rm)
print('README', (n0, b0), '->', (n1, b1))

# ---------------- grep 校验 ----------------
doc2 = load(DOC)
for t in ('R1519-A（单边翻转注入', 'R1519-B（$\\eta$ 的散度表示', '**R1519-A** 进一步判死整族',
          '**H-ac**', '| R1519 |', '| D-181 |', '| D-182 |', '| D-183 |'):
    assert doc2.count(t) == 1, 'grep fail ' + t
print('GREP OK')