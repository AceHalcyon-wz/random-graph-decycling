# -*- coding: utf-8 -*-
"""R1517/R1518 入档：主文档 + AGENT.md + research/README.md（单写者 D-22）。
备份 -> 锚点断言唯一 -> 插入/追加 -> 原子替换 -> 行/字节差分。"""
import os
import shutil
import datetime

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DOC = os.path.join(ROOT, '随机图去环数.md')
AGENT = os.path.join(ROOT, 'AGENT.md')
README = os.path.join(ROOT, 'research', 'README.md')
BK = os.path.join(ROOT, 'logs', 'backups')
ts = datetime.datetime.now().strftime('%Y%m%d_%H%M%S')
os.makedirs(BK, exist_ok=True)


def backup(path):
    dst = os.path.join(BK, os.path.splitext(os.path.basename(path))[0] + '_' + ts + '.md')
    shutil.copyfile(path, dst)
    return dst


def readlines(path):
    with open(path, encoding='utf-8') as f:
        return f.read().split('\n')


def writelines(path, lines):
    tmp = path + '.tmp'
    with open(tmp, 'w', encoding='utf-8', newline='\n') as f:
        f.write('\n'.join(lines))
    os.replace(tmp, path)


def find_unique(lines, needle):
    idx = [i for i, ln in enumerate(lines) if needle in ln]
    assert len(idx) == 1, 'anchor %r count=%d' % (needle, len(idx))
    return idx[0]


def append_row(lines, needle, text):
    i = find_unique(lines, needle)
    ln = lines[i].rstrip()
    assert ln.endswith('|'), repr(ln[-40:])
    lines[i] = ln[:-1].rstrip() + text + ' |'


# ---------------- 主文档 ----------------
doc = readlines(DOC)
n0, b0 = len(doc), os.path.getsize(DOC)
bk_doc = backup(DOC)

E = []
E.append(r'**R1517-A（分支边分类引理；PROVED，$334004$ 次翻转 $0$ 失配）**：设 $U$ 连通、$m=2n-4$，$(A,B)$ 为 $(S,I)$ 染色（由 R1516-C：$c(A)=3$、$c(B)=1$，$B$ 为生成树，$A$ 三块各含一终端）。取 $t=$ 三终端在 $B$ 中的**中位点**（Steiner 点），$B$ 分成三分支 $a-t,b-t,g-t$ 与其余 off 边。对 $e\in B$：$(A+e,B-e)$ 合法 $\iff$ $e$ 两端在 $A$ 中不同分量；此时 $c(A\')=c(B\')=2$，且 $A\'$ 型 $=T_1/T_2/P$ $\iff$ $e$ 跨 $A$ 分量对 $(g,a)/(g,b)/(a,b)$，$B\'$ 型 $=T_2/T_1/P/I$ $\iff$ $e$ 在分支 $a-t/b-t/g-t/$off 上。**负类目标恰四种**：$(T_1,T_2)=$分支 $a\times$跨 $(ga)$；$(P,T_2)=$分支 $a\times$跨 $(ab)$；$(P,T_1)=$分支 $b\times$跨 $(ab)$；$(P,P)=$分支 $g\times$跨 $(ab)$；跨 $(g,b)$ 从不产生负类目标。证明要义 $=$ 树删边后终端落哪一侧 $+$ $A$ 合并哪对分量。｜PROVED（含 $334004$ 门）｜`research/r1517e_branches.py`')
E.append(r'**R1517-B（单边翻转匹配 no-go；`COMPUTATIONALLY_VERIFIED`）**：简单图 $n=8..11$、$m=2n-4$，$240$ 个非平凡实例：GAP-60 恒等式 $c_{SI}=c_{T1T2}+c_{PT1}+c_{PT2}$ **$240/240$ 零失配**；但 $(S,I)\leftrightarrow$ 三类负类的单边翻转二部图**完美匹配失败 $102/240$**（$c_{PP}=0$ 时亦 $70/183$ 失败，如 $SI=560$ 仅匹配 $388$），且度数序列可含奇数（fwd 直方图 $\{1:504,3:240,5:24\}$）。$\Longrightarrow$ GAP-60 的双射**必为多步/非单调**，单边翻转 $+$ Hall 匹配路线原理上不存在（把 R1509-C/R1502-B 的 no-go 推到极值层）。｜`COMPUTATIONALLY_VERIFIED`｜`research/r1517d_simple.py`、`r1517b_matching.py`')
E.append(r'**R1517-C（分量级 $\Delta/S$ 经验律；`COMPUTATIONALLY_VERIFIED`）**：把单边翻转图按连通分量分解后逐分量计数：$n=7..10$、$m=n..2n-2$ 共 $2272$ 个非平凡分量上 $\Delta_{\rm comp}<0$ **零例**、$S_{\rm comp}>0$ **零例**（$\max\Delta_{\rm comp}=72$、$\max S_{\rm comp}=0$；$S_{\rm comp}<0$ 的 $24$ 个分量皆有 $c_{PP}>0$）；$m=2n-4$ 时每个分量 $\Delta_{\rm comp}\equiv0$（$40/40$ 实例）$\Longrightarrow$ GAP-60 可**局部化到单分量**。$m=n$ 稀疏端出现 $\Delta_{\rm comp}>0$（全局 $\Delta$ 仍 $\ge0$）。｜`COMPUTATIONALLY_VERIFIED`｜`research/r1517g_comp_all.py`、`r1517h_comp_S.py`')
E.append(r'**R1518-A（度 $2$ 消去与 (CS) 的自足归约；PROVED）**：非终端 $z$（$\deg=2$，邻居 $x\ne y$）：$S(U)=2S(U-z)+S((U-z)+xy)$（$=$ $GPL$ 的 $h=2$ 特例，R1513-B；本机 $290/290$）；非终端叶 $w$：$S(U)=2S(U-w)$（颜色放置双射，叶不改变终端连通）；终端边：$S=0$（$ga/gb$）或 $=-\!c_{SS}-2c_{SP}\le0$（$ab$，R1511-C）。对 $|V|$ 强归纳 $\Longrightarrow$ **(CS) $\iff$ (CS) 在「每个非终端顶点度 $\ge3$」的多重图上成立**；与终端边消没合并得 $(\mathrm{CS})\iff(\mathrm{CS}\text{-}\mathrm R)$ 的**自足证明**（补全 R1513-D 的推理链）。｜PROVED（$290/290$ 门）｜`research/r1518a_deg2.py`')
E.append(r'**R1518-B（核类普查；`COMPUTATIONALLY_VERIFIED`）**：随机核类多重图（全部非终端度 $\ge3$）$n=8..11$、$6$ 实例：$S>0$、$\Delta<0$、$S_{\rm comp}>0$、$\Delta_{\rm comp}<0$ **均为 $0$**；$13/24$ 判决为紧例（$S=0$）；翻转分量数直方图 $\{1:1,2:1,4:2,16:1,64:1\}$ $\Longrightarrow$ 核类翻转图**亦会分裂**。｜`COMPUTATIONALLY_VERIFIED`｜`research/r1518b_core_census.py`、`r1518b_core.json`')
E.append(r'**R1518-C（翻转图色交换不变性与分量结构律；`COMPUTATIONALLY_VERIFIED`）**：$n=8..10$、$m\in\{2n-4,2n-5\}$、$40$ 实例共 $3447$ 个单边翻转分量：(i) **每个分量在色交换 $\tau:(A,B)\mapsto(B,A)$ 下不变**（$3447/3447$；$\tau$ 是翻转图自同构，此律称分量 $\tau$-不变）；(ii) $m=2n-4$ 时分量内 $\#L_3=\#L_1$ 且 $\#E(L_3,L_2)=\#E(L_2,L_1)$（$2832/2832$ 个 $m=2n-4$ 分量；由 (i) 立即推出）；(iii) 分量级 $\Delta_{\rm comp}=0$ 在 $3443/3447$、$S_{\rm comp}=-\#PP$ 在 $3419/3447$（失败全在 $m=2n-5$ 或 $c_{PP}>0$）；(iv) **否证**「$L_2=2L_3$」双层平衡律（仅 $1984/3447$；反例 $n=8,m=12$：$L_3=30,L_2=52,L_1=30$，$e_{32}=e_{21}=136$）$\Longrightarrow$ 分量结构只满足 $\tau$-不变与层平衡 (ii)，不是双层平衡。｜`COMPUTATIONALLY_VERIFIED`｜`research/r1518f_census.py`、`r1518c_degcheck.py`、`r1518e_types.py`')
E.append(r'**审稿结论（R1518 里程碑，增量）**：增量 $=$ (a) 分支边分类引理（R1517-A）给出 $m=2n-4$ 极值层 $(S,I)\to$ 负类单边翻转的**精确像结构**（负类目标 $=$ 跨 $(ab)$ 对 $\times$ Steiner 分支，四种）；(b) 单边翻转完美匹配 $102/240$ 失败（R1517-B）$\Longrightarrow$ GAP-60 双射必多步/非单调；(c) 度 $2$ 消去把 (CS) 自足归约到 (CS-R)（R1518-A）；(d) 翻转分量 $\tau$-不变（$3447/3447$）与分量级 $\Delta_{\rm comp}=0$（R1518-C），但「双层平衡」$L_2=2L_3$ 已假。**学术档次**：仍二区；形态价值 $=$ 把 GAP-60 从「找双射」改写为「分量级 $\tau$-不变 $+$ 层平衡」，并暴露「单边匹配必败」的机制。**硬伤**：① 分量律全部计算级（$n\le10$），(CS-R) 只测到 $n\le14$；② 分支引理只覆盖 $m=2n-4$ 的 $(S,I)$ 层，不是一般 $U$；③ 分量律无纸面骨架，且更强的双层平衡已假 $\Longrightarrow$ 不得把「双层平衡」写成结构定理；④ 核类普查仅 $6$ 实例。**升档路径**：① 证 $\tau$-不变（候选：显式翻转序列把 $(A,B)$ 送到 $(B,A)$，沿 $B$ 的 Steiner 树/交换路径归纳）；② 由 $\tau$-不变 $+$ 分支分类推出分量级 $\Delta=0$；③ 若「逐分量贡献非正」可加则得 (CS) 的单分量归约。')

i_anchor = find_unique(doc, '**审稿结论（R1515 里程碑，增量）**')
doc[i_anchor:i_anchor] = E
doc[i_anchor + len(E):i_anchor + len(E)] = ['']  # 保持条目后空行

append_row(doc, '| **GAP-59′**', r'；**R1518-A** 给出 $(\mathrm{CS})\iff(\mathrm{CS}\text{-}\mathrm R)$ 的**自足归约证明**（度 $2$ 消去 $+$ trim $+$ 终端边消没，$290/290$），故残余精确等于 $(\mathrm{CS}\text{-}\mathrm R)$')
append_row(doc, '| **GAP-60**', r'；**R1517-A** 给出 $m=2n-4$ 上 $(S,I)$ 单边翻转的精确像（唯一负类目标 $=$ 跨 $(ab)\times$Steiner 分支）；**R1517-B** 完美匹配 $102/240$ 失败 $\Longrightarrow$ 双射必多步/非单调；**R1518-C** 分量 $\tau$-不变 $3447/3447$ 且 $m=2n-4$ 时 $2832/2832$ 分量满足 $\#L_3=\#L_1$、$e_{32}=e_{21}$')
append_row(doc, '| **GAP-62**', r'；**R1517-C** 分量级 $\Delta_{\rm comp}\ge0$（$2272$ 分量零违例）与 $S_{\rm comp}\le0$，$m=2n-4$ 时 $\Delta_{\rm comp}\equiv0$')

gap63 = r'| **GAP-63**（翻转图分量结构） | 证单边翻转分量在色交换 $\tau$ 下不变（$3447/3447$）；$m=2n-4$ 时分量内 $\#L_3=\#L_1$、$\#E(L_3,L_2)=\#E(L_2,L_1)$、$\Delta_{\rm comp}=0$（$3443/3447$） | `COMPUTATIONALLY_VERIFIED`（$n\le10$）；无纸面骨架；「$L_2=2L_3$」双层平衡已假（$1984/3447$，反例 $L_3=30,L_2=52,L_1=30$） |'
i62 = find_unique(doc, '| **GAP-62**')
doc.insert(i62 + 1, gap63)

i_inc = find_unique(doc, '**（R1515-C 增量）**')
doc.insert(i_inc + 1, r'**（R1518-C 增量）** 单边翻转分量在色交换下不变（$3447/3447$），且 $m=2n-4$ 时分量级 $\Delta_{\rm comp}\equiv0$（$3443/3447$）$\Longrightarrow$ GAP-60 可局部化到单分量；「$L_2=2L_3$」双层平衡被否证（$1984/3447$），不得作结构假设。')

hab = r'| **H-ab** | 分支边分类引理（R1517-A）只覆盖 $m=2n-4$ 的 $(S,I)$ 极值层且只给像结构而非双射；单边翻转完美匹配 $102/240$ 失败（R1517-B）$\Longrightarrow$ GAP-60 双射必须多步/非单调；分量律（R1518-C）纯计算级（$n\le10$），且「$L_2=2L_3$」已假 $\Longrightarrow$ 不得把「分量双层平衡」写成结构定理 | 手稿写 $\Delta$ 侧须注明引理仅极值层 $+$ 匹配 no-go；分量律标 `COMPUTATIONALLY_VERIFIED`（$n\le10$） |'
ih = find_unique(doc, '| **H-aa** |')
doc.insert(ih + 1, hab)

i10 = [i for i, ln in enumerate(doc) if ln.startswith('10. **$\\Delta$ 侧收尾**')]
assert len(i10) == 1, i10
doc[i10[0]] = doc[i10[0]].rstrip() + r' **（R1518 后）** GAP-60 已局部化为分量级 $\tau$-不变 $+$ $\Delta_{\rm comp}=0$（R1518-C，无纸面骨架）；(CS)$\iff$(CS-R) 有自足归约（R1518-A）；单边匹配路线判死（R1517-B）。'

rows = [
    r'| R1517 | (a) 分支边分类引理：$m=2n-4$、$(S,I)$ 的 $B$-Steiner 三分支 $\Longrightarrow$ 单边 fwd 翻转目标型 $=$「跨 $A$ 分量对 $\times$ Steiner 分支」，负类目标恰四种（PROVED，$334004$ 门）；(b) 单边翻转二部图完美匹配 $102/240$ 失败 $\Longrightarrow$ GAP-60 双射必多步/非单调（COMPUTATIONALLY_VERIFIED）；(c) 分量级 $\Delta_{\rm comp}\ge0$（$2272$ 分量）、$S_{\rm comp}\le0$，$m=2n-4$ 时 $\Delta_{\rm comp}\equiv0$（$40/40$） | (a) PROVED ｜ (b)(c) COMPUTATIONALLY_VERIFIED |',
    r'| R1518 | (a) 度 $2$ 消去 $S(U)=2S(U-z)+S((U-z)+xy)$（$GPL$ $h=2$）$+$ trim $+$ 终端边消没 $\Longrightarrow$ $(\mathrm{CS})\iff(\mathrm{CS}\text{-}\mathrm R)$ 自足归约，$290/290$；(b) 核类普查 $6$ 实例/$364$ 分量，$S>0,\Delta<0,S_{\rm comp}>0,\Delta_{\rm comp}<0$ 全 $0$；(c) 分量 $\tau$-不变 $3447/3447$、$m=2n-4$ 分量内 $\#L_3=\#L_1$、$e_{32}=e_{21}$、$\Delta_{\rm comp}=0$（$3443/3447$）；$L_2=2L_3$ 假（$1984/3447$） | (a) PROVED ｜ (b)(c) COMPUTATIONALLY_VERIFIED |',
]
ir = find_unique(doc, '| R1516 |')
doc[ir + 1:ir + 1] = rows

drows = [
    r'| D-178 | **类型标签 $\ne$ 分量数**：$t_B=I$ 只表示三终端在 $B$ 的同一块，**不表示** $c(B)=1$；$m=2n-4$ 上 $(T_2,I)$ 可同时出现在 $(c_A,c_B)=(3,1)$ 与 $(2,2)$ 两层（实测两层各 $16$ 例）。R1516-C 的类-层归属仍成立（$(S,I)$ 必 $(3,1)$；四负类必 $(2,2)$） | 以 $(c_A,c_B)$ 直接分类，勿由类型标签反推分量数 |',
    r'| D-179 | **翻转图非 $2$-正则/非度平衡**：$(S,I)$ 的 bwd 度恒 $0$、fwd 度 $2..7$ 可变；负类 bwd 度 $1..6$ | 一切「$2$-正则双计数 / Hall 匹配」路线（含 GAP-60）无依据（$102/240$ 完美匹配失败） |',
    r'| D-180 | **「$L_2=2L_3$」伪律**：早期 $3$ 个实例巧合成立，$3447$ 分量普查否证（$1984/3447$）；反例 $n=8,m=12$：$L_3=30,L_2=52,L_1=30$ | 分量结构只信 $\tau$-不变与 $m=2n-4$ 的 $\#L_3=\#L_1$/$e_{32}=e_{21}$；先普查再称「律」 |',
]
id177 = find_unique(doc, '| D-177 |')
doc[id177 + 1:id177 + 1] = drows

writelines(DOC, doc)
doc2 = readlines(DOC)
n1, b1 = len(doc2), os.path.getsize(DOC)
print('DOC', (n0, b0), '->', (n1, b1), 'backup', os.path.basename(bk_doc))

# ---------------- AGENT.md ----------------
ag = readlines(AGENT)
a0, ab0 = len(ag), os.path.getsize(AGENT)
bk_ag = backup(AGENT)
i55 = find_unique(ag, '**（R1516 增量）** 单边翻转注入族')
ag[i55] = ag[i55].rstrip() + r' **（R1518 增量）** 度 $2$ 消去 $+$ trim $+$ 终端边消没给出 $(\mathrm{CS})\iff(\mathrm{CS}\text{-}\mathrm R)$ 自足归约（R1518-A）；$m=2n-4$ 极值层分支边分类引理（R1517-A）与单边翻转匹配 no-go（R1517-B）$\Longrightarrow$ GAP-60 双射必多步/非单调；翻转分量 $\tau$-不变 $3447/3447$ 且分量级 $\Delta_{\rm comp}=0$（R1518-C；$L_2=2L_3$ 已假）。'
i98 = find_unique(ag, '单边注入/线性证书判死（R1516）')
row = ag[i98].rstrip()
assert row.endswith('|'), repr(row[-30:])
ag[i98] = row[:-1].rstrip() + r'；度 $2$ 消去归约（R1518-A）；分支边分类 $+$ 单边匹配 no-go（R1517-A/B）；分量 $\tau$-不变 $/$ $\Delta_{\rm comp}\ge0$（R1518-C） |'
writelines(AGENT, ag)
print('AGENT', (a0, ab0), '->', (len(readlines(AGENT)), os.path.getsize(AGENT)), 'backup', os.path.basename(bk_ag))

# ---------------- research/README.md ----------------
rd = readlines(README)
r0, rb0 = len(rd), os.path.getsize(README)
bk_rd = backup(README)
i_rd = find_unique(rd, '- `r1516d_rank.py`')
newr = [
    r'- `r1517a_median.py` / `r1517b_matching.py` / `r1517c_structured.py` / `r1517d_simple.py` / `r1517e_branches.py`（R1517-A/B，**分支边分类引理 $+$ 单边翻转匹配 no-go**）：$m=2n-4$ 极值层单边翻转像分类（$334004$ 门）与 $(S,I)\leftrightarrow$ 负类完美匹配判决（$240$ 实例，$102$ 失败）。',
    r'- `r1517f_components.py` / `r1517g_comp_all.py` / `r1517h_comp_S.py` / `r1517i_component_anatomy.py` / `r1517j_split_anatomy.py` / `r1517k_fixed_flex.py`（R1517-C，**分量级 $\Delta/S$ 律**）：翻转图连通分量分解与逐分量 $25$ 桶计数（$2272$ 分量零违例）。',
    r'- `r1518a_deg2.py`（R1518-A，**度 $2$ 消去门**，$290/290$）、`r1518b_core_census.py`（核类普查）、`r1518c_degcheck.py`（翻转度数）、`r1518e_types.py`（类型转移矩阵）、`r1518f_census.py`（分量结构律普查：$\tau$-不变 / $\#L_3=\#L_1$ / $L_2=2L_3$ 否证）。',
]
rd[i_rd + 1:i_rd + 1] = newr
writelines(README, rd)
print('README', (r0, rb0), '->', (len(readlines(README)), os.path.getsize(README)), 'backup', os.path.basename(bk_rd))

# ---------------- grep 双断言 ----------------
doc = readlines(DOC)
need = ['R1517-A', 'R1517-B', 'R1517-C', 'R1518-A', 'R1518-B', 'R1518-C', '审稿结论（R1518', 'GAP-63', 'H-ab', 'R1517 |', 'R1518 |', 'D-178', 'D-179', 'D-180', '（R1518-C 增量）']
for s in need:
    c = sum(1 for ln in doc if s in ln)
    assert c >= 1, 'missing %r' % s
ag = readlines(AGENT)
for s in ['R1518 增量', 'R1518-A', 'R1518-C']:
    assert any(s in ln for ln in ag), 'AGENT missing %r' % s
rd = readlines(README)
for s in ['r1517e_branches.py', 'r1518a_deg2.py', 'r1518f_census.py']:
    assert any(s in ln for ln in rd), 'README missing %r' % s
print('GREP OK')