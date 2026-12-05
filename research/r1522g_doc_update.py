# -*- coding: utf-8 -*-
"""R1522 入档：自同构分量二分 + 三条 no-go + 递归 no-go。

插入点：
1) 随机图去环数.md §9.4：在 "**审稿结论（R1521 里程碑，增量）**" 前插 R1522-A..E 与审稿结论（R1522）。
2) GAP-60 行末追加 R1522-B/C/D。
3) GAP-62 行末追加 R1522-D/E。
4) GAP-63 行末追加 R1522-A。
5) §12.3 在 H-ae 行后插 H-af。
6) 附录 A.4 在 R1521 行后插 R1522 行。
7) 附录 B 在 D-185 行后插 D-186/D-187。
8) AGENT.md 行 55/98 追加增量。
9) research/README.md 末尾追加 R1522 索引。
"""
import os, shutil, time, sys

ROOT = r'D:/Users/15272/Desktop/AI4MATH'
DOC = os.path.join(ROOT, '随机图去环数.md')
AGENT = os.path.join(ROOT, 'AGENT.md')
README = os.path.join(ROOT, 'research/README.md')
TS = time.strftime('%Y%m%d_%H%M%S')
BAK = os.path.join(ROOT, 'logs/backups')

E9 = [
 '**R1522-A（$\\tau$ 自同构与分量二分；PROVED）**：色交换 $\\tau:(A,B)\\mapsto(B,A)$ 是单边翻转图的**自同构**（两染色差一条边的类 $\\iff$ $\\tau$ 后仍差该边），故 $\\tau$ 置换分量：每个分量 $C$ 满足 $\\tau(C)=C$（$\\tau$-闭）或 $\\tau(C)\\cap C=\\varnothing$（$\\tau$-自由），**不存在混合情形**。$\\Longrightarrow$ R1520-A 的「真 $\\tau$-不变率」须按分量二分口径报告；$\\tau$ 把 $L_3$ 顶点双射到 $L_1$ 顶点、把类型 $(t,s)$ 送到 $(s,t)$。独立复核（`research/r1522a_symmetry.py`，不 import r1520a）：$36$ 实例 / $318$ 分量，类型多重集 $\\tau$-对称 $318/318$、$0$ 反例；$\\tau$-闭 $30/318$，其余 $288$ 个分量的 $\\tau$ 像全在别分量（分量内被 $\\tau$ 固定的顶点 $=0$）。｜PROVED（初等自同构论证）｜`r1522a_symmetry.py`',
 '**R1522-B（二步配对 no-go；`COMPUTATIONALLY_VERIFIED`）**：检验「类型多重集对称能否由**二步配对**实现」：对每对 $(t,s)/(s,t)$（$t\\ne s$）建二部图（两侧染色同分量、共享一个单边翻转邻点，即距离 $2$）并求最大匹配。$n=7..9$、$m\\in\\{2n-4,2n-5\\}$、$30$ 实例 / $292$ 分量：完美匹配失败 $218/292$ 分量（$(I,T_1)$ 类 $46$ 分量仅 $12$ 完美、$(P,T_2)$ 类 $11$ 分量仅 $1$、$(I,P)$ 类 $62$ 分量仅 $2$，大分量亦失败）$\\Longrightarrow$ 类型对称的机制**不是二步配对/二步注入**；与 R1519-A 的单步判死合并得「$1$ 步、$2$ 步均死」。｜`COMPUTATIONALLY_VERIFIED`｜`research/r1522b_twostep.py`、`r1522b_twostep.json`',
 '**R1522-C（桶计数的「三对称」否证；`COMPUTATIONALLY_VERIFIED`）**：检验 $\\Delta$ 中的三类负桶能否合并（终端重标 $S_3$ 型对称）：$72$ 实例（$n=6..9$，$m\\in\\{2n-5,2n-4,2n-3\\}$）上违反次数：$c_{T1T2}=c_{T1P}=c_{PT2}$ 违反 $30/72$；$c_{T1T1}=c_{T2T2}=c_{PP}$ 违反 $14/72$；$c_{T1I}=c_{T2I}=c_{PI}$ 违反 $52/72$；$c_{ST1}=c_{ST2}=c_{SP}$ 违反 $7/72$ $\\Longrightarrow$ 桶计数无 $S_3$ 型对称（终端标签 $g/a/b$ 不对称），$\\Delta$ 的三项负桶不可合并、也不能由「对称化」归约。｜`COMPUTATIONALLY_VERIFIED`｜`research/r1522c_threefold.py`、`r1522c_threefold.json`',
 '**R1522-D（分层局部化否证；`COMPUTATIONALLY_VERIFIED`）**：按 $(c_A,c_B)$ 层分解 $\\Delta$（层和 $c_A+c_B=2n-m$ 恒定）：$n=6..9$、$m=n..2n-2$、每格 $4$ 实例、共 $354$ 个 $(c_A,c_B)$ 单元：$D_{\\rm cell}=c_{SI}-c_{\\rm neg}$ 取负 $87$ 次、$E_{\\rm cell}=c_{SI}-c_{\\rm neg}-c_{PS}$ 取正 $82$ 次 $\\Longrightarrow$ $\\Delta\\ge0$ 与 $\\Delta\\le c_{PS}$ **都不是层内不等式**，须跨层精确相消（排除「逐层注入 / 逐层双计数」整族）。｜`COMPUTATIONALLY_VERIFIED`｜`research/r1522d_layers.py`、`r1522d_layers.json`',
 '**R1522-E（非终端边的删除-收缩无朴素递归；`COMPUTATIONALLY_VERIFIED`）**：对 $40$ 个 $S\\ne0$ 实例（$n=6..8$、$e$ 为两端非终端的边）：$S(U)=S(U-e)+S(U/e)$ 仅 $30/40$ 成立；失败例含非边界情形（$n=8,m=10$：$S=-20$，$S(U-e)=-4$，$S(U/e)=-8$），其中收缩后 $m\\ge2n-3$ 的边界情形可解释部分失败（此时 $S(U/e)=0$ 只是 R1516-C 的空洞值）$\\Longrightarrow$ $S$ 对非终端边**无朴素删除-收缩递归**，(CS) 归纳须用更细状态（端点所在终端块；参见 D-176 的顺序相关性）。｜`COMPUTATIONALLY_VERIFIED`｜`research/r1522e2_delcon.py`、`r1522e2_delcon.json`',
 '**审稿结论（R1522 里程碑，增量）**：增量 $=$ 一条自同构引理（R1522-A，PROVED：$\\tau$ 是翻转图自同构 $\\Longrightarrow$ 分量 $\\tau$-二分，取消一切「混合 $\\tau$」表述）+ 三条 no-go（二步配对 R1522-B、桶三对称 R1522-C、层局部化 R1522-D）+ 一条递归 no-go（R1522-E）。**学术档次**：仍二区；形态价值 $=$ 把 GAP-63 的对称律机制压到「$1$ 步、$2$ 步均死 $+$ 必须跨层/非局部」，并证明 $\\Delta$ 不可能由同层不等式得到。**硬伤**：① R1522-A 初等、只澄清口径；② 三条 no-go 是排除法，不推进 GAP-60 本身；③ 数据 $n\\le9$、随机图族偏窄；④ R1522-E 只检验一条候选递归，不能排除其他递归形态。**升档路径**：① 由 R1522-A 把层平衡重写为「$\\tau$-配对分量层剖面相等」，寻找分量对之间的显式（非二步）匹配；② 用 R1521-A 的连续层 $+$ R1517-A 的像结构做**层间**算子（$L_3\\to L_2\\to L_1$ 三步链）；③ 把 $\\Delta$ 的相消改写为 $c_{SI}+c_{PS}+c_{PP}$ 与负桶的跨层核对恒等式。',
]

H_AF = '| **H-af** | $\\Delta$ 侧本轮：$\\tau$ 自同构与分量二分（R1522-A，PROVED）；二步配对/桶三对称/层局部化/朴素删除-收缩递归四条 no-go（R1522-B..E） | 手稿不得把「层内双计数」「两步配对」写成 GAP-60 的证明路线；R1522-A 仅改口径，不推进 $\\Delta=0$ |'

A4_ROW = '| R1522 | (a) $\\tau$ 是翻转图自同构 $\\Longrightarrow$ 分量 $\\tau$-二分（PROVED），类型多重集对称 $318/318$ 独立复核；(b) 二步配对 no-go（完美匹配失败 $218/292$）；(c) 桶三对称否证（$30/72$ 等）；(d) 分层局部化否证（$D_{\\rm cell}<0$ 共 $87$ 次、$E_{\\rm cell}>0$ 共 $82$ 次）；(e) 非终端边删除-收缩无朴素递归（$30/40$） | (a) PROVED ｜ (b)–(e) `COMPUTATIONALLY_VERIFIED` |'

D_ROWS = [
 '| D-186 | **$\\tau$ 的自同构二分**：$\\tau$ 是单边翻转图的自同构，故每个分量必为 $\\tau$-闭或 $\\tau$-自由（$\\tau(C)\\cap C=\\varnothing$），无混合；「真 $\\tau$-不变率」须按分量口径报告（R1520-A 的 $79/7915$ 即 $\\tau$-闭分量占比） | 不得把 $\\tau$ 当作分量内的自同构或把「分量类型多重集对称」说成 $\\tau$-不变；$\\tau$-自由分量成对出现 |',
 '| D-187 | **桶计数无 $S_3$ 对称**：$c_{T1T2},c_{T1P},c_{PT2}$（及对角、$I$-列、$S$-行）在终端重标下不相等（违反率 $7$–$52/72$），因 $g/a/b$ 角色不对称（$\\eta$ 的 $P$ 行与 $S$/$T_1$ 行不同） | 不得把 $\\Delta=c_{SI}-c_{T1T2}-c_{PT1}-c_{PT2}$ 的三项负桶合并或对称化 |',
]

README_ADD = '''
**R1522（自同构二分与 no-go 族）**：`r1522a_symmetry.py`（独立复核：类型多重集 $\\tau$-对称 $318/318$；$\\tau$-闭 $30/318$ 与 $\\tau$-自由 $288$，验证 $\\tau$ 为翻转图自同构导出的分量二分）、`r1522b_twostep.py`（二步配对二部图最大匹配：失败 $218/292$ 分量，二步注入判死）、`r1522c_threefold.py`（桶计数 $S_3$ 对称否证：$c_{T1T2}=c_{T1P}=c_{PT2}$ 违反 $30/72$ 等）、`r1522d_layers.py`（$(c_A,c_B)$ 分层局部化否证：$D_{\\rm cell}<0$ $87$ 次、$E_{\\rm cell}>0$ $82$ 次）、`r1522e_delcon.py`/`r1522e2_delcon.py`（非终端边删除-收缩：$S=S(U-e)+S(U/e)$ 仅 $30/40$）、`r1522g_doc_update.py`（本批入档脚本）。结论：R1522-A PROVED；其余为 `COMPUTATIONALLY_VERIFIED` 的 no-go，用于封死层内/两步证明路线。
'''


def patch(path, anchor, insert, before=True, count=1):
    with open(path, encoding='utf-8') as f:
        txt = f.read()
    n = txt.count(anchor)
    assert n == count, '%s anchor count %d != %d (%r)' % (path, n, count, anchor[:60])
    if before:
        txt = txt.replace(anchor, insert + anchor, 1)
    else:
        txt = txt.replace(anchor, anchor + insert, 1)
    with open(path + '.tmp', 'w', encoding='utf-8', newline='\n') as f:
        f.write(txt)
    os.replace(path + '.tmp', path)
    return len(txt)


def stat(path):
    with open(path, encoding='utf-8') as f:
        t = f.read()
    return t.count('\n'), len(t.encode('utf-8'))


def main():
    os.makedirs(BAK, exist_ok=True)
    for src in (DOC, AGENT, README):
        shutil.copyfile(src, os.path.join(BAK, os.path.basename(src) + '_' + TS + '.md'))
    print('leftovers-before: doc', stat(DOC), 'agent', stat(AGENT), 'readme', stat(README))
    # 1) §9.4
    patch(DOC, '**审稿结论（R1521 里程碑，增量）**', '\n'.join(E9) + '\n', before=True)
    # 2) GAP-60 行末
    patch(DOC, '分层引理 R1521-A 把分量限制在连续层',
          '；**R1522-B/C/D** 判死二步配对、桶三对称与层内局部化（$\\Delta$ 必须跨层精确相消）', before=False)
    # 3) GAP-62 行末
    patch(DOC, '**R1517-C** 分量级 $\\Delta_{\\rm comp}\\ge0$（$2272$ 分量零违例）与 $S_{\\rm comp}\\le0$，$m=2n-4$ 时 $\\Delta_{\\rm comp}\\equiv0$',
          '；**R1522-D/E** 层内局部化与朴素删除-收缩递归均判死', before=False)
    # 4) GAP-63 行末
    patch(DOC, '分量落在连续 $c_A$ 层且按 $c_A$ 奇偶二分',
          '；**R1522-A**（PROVED）：$\\tau$ 是翻转图自同构 $\\Longrightarrow$ 分量 $\\tau$-二分（$\\tau$-闭或 $\\tau$-自由），类型多重集对称独立复核 $318/318$', before=False)
    # 5) §12.3 H 行
    patch(DOC, '前驱分布仅计算级 |', '\n' + H_AF, before=False)
    # 6) 附录 A.4
    patch(DOC, '| (a) PROVED ｜ (b)(c) `COMPUTATIONALLY_VERIFIED` |',
          '\n' + A4_ROW, before=False)
    # 7) 附录 B
    with open(DOC, encoding='utf-8') as f:
        txt = f.read()
    # D-185 行末插 D-186/D-187
    import re
    m = re.search(r'\n(\| D-185 \|[^\n]*)', txt)
    assert m, 'D-185 row not found'
    row = m.group(1)
    txt = txt.replace(row, row + '\n' + D_ROWS[0] + '\n' + D_ROWS[1], 1)
    with open(DOC + '.tmp', 'w', encoding='utf-8', newline='\n') as f:
        f.write(txt)
    os.replace(DOC + '.tmp', DOC)
    # 8) AGENT.md
    patch(AGENT, '**（R1520 增量）** 孤立染色结构定理（PROVED）与 $(S,I)\\to$ 负类距离 $\\le3$（R1520-B/C）。',
          '**（R1522 增量）** $\\tau$ 是翻转图自同构 $\\Longrightarrow$ 分量 $\\tau$-二分（R1522-A，PROVED）；二步配对/桶三对称/层局部化/朴素删除-收缩递归均判死（R1522-B..E）。', before=False)
    patch(AGENT, '；"中点块"猜想否证（R1521-B） |',
          '；$\\tau$-自同构与分量二分（R1522-A，PROVED）；二步配对/桶三对称/层局部化判死（R1522-B/C/D） |'[:-2], before=False)
    # 9) README
    with open(README, encoding='utf-8') as f:
        rt = f.read()
    rt = rt.rstrip('\n') + '\n' + README_ADD
    with open(README + '.tmp', 'w', encoding='utf-8', newline='\n') as f:
        f.write(rt)
    os.replace(README + '.tmp', README)
    print('after: doc', stat(DOC), 'agent', stat(AGENT), 'readme', stat(README))
    # grep 验证
    with open(DOC, encoding='utf-8') as f:
        d = f.read()
    for key in ['R1522-A（$\\tau$ 自同构与分量二分', 'R1522-B（二步配对 no-go',
                'R1522-C（桶计数的「三对称」否证', 'R1522-D（分层局部化否证',
                'R1522-E（非终端边的删除-收缩无朴素递归', '审稿结论（R1522 里程碑',
                '判死二步配对、桶三对称与层内局部化', 'H-af', '| R1522 |', '| D-186 |', '| D-187 |']:
        print('GREP', key, d.count(key))
    with open(AGENT, encoding='utf-8') as f:
        a = f.read()
    print('AGENT R1522', a.count('R1522'))
    with open(README, encoding='utf-8') as f:
        r = f.read()
    print('README R1522', r.count('R1522'))
    print('OK backups at', BAK, TS)


if __name__ == '__main__':
    main()