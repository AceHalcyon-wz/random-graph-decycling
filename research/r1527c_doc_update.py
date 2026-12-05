# -*- coding: utf-8 -*-
"""R1527 入档：(CL) 有限族分类在 n=6 被否证（显式证书），修正 R1526 的乐观措辞。"""
import os, shutil, time

ROOT = r'D:/Users/15272/Desktop/AI4MATH'
DOC = os.path.join(ROOT, '随机图去环数.md')
README = os.path.join(ROOT, 'research/README.md')
BAK = os.path.join(ROOT, 'logs/backups')
TS = time.strftime('%Y%m%d_%H%M%S')

O1 = ('本批 $t=100$ 的全部 $3$ 例非 $K_4$ 异常对**均满足**该有限族结构（$\\{u,v,a,b\\}$ 是顶点覆盖、核 $=K_4$（$6$ 边）、恰两个外部点各为度 $2$ 且只连核点、外部点之间无边）$\\Longrightarrow$ 族命题在 $t$ 大时获得正面证据，缺的仅是证明。')
N1 = ('但扩大采样（简单图 $n\\le8$、$m\\le13$、$7908$ 对、$t\\in\\{10,100,1000\\}$）后：$t=10$ 的异常对 $10$ 例中仅 $3$ 例在族内、$7$ 例在族外（首个反例 $n=6$、$t\\ge6$）$\\Longrightarrow$ 该族命题在 $n\\ge6$ 已被反例**否证**，并非仅缺证明（R1527-A）。')

R1527 = ('**R1527-A（$(CL)$ 的有限族分类在 $n=6$ 被否证；`COMPUTATIONALLY_VERIFIED`，显式证书）**：取 $G$ 为 $6$ 顶点 $8$ 边简单图 '
         '$E=\\{(0,1),(0,3),(0,4),(1,4),(1,5),(2,3),(2,4),(2,5)\\}$、$e=(0,1)$、$f=(2,4)$：$Q_G=2t^3+14t^4+38t^5+48t^6+24t^7$（系数全非负，$Q\\ge0$），'
         '而全部 $6$ 条 $g$ 的 $\\mathrm{CROSS}$ 在 $t\\ge6$ 时均 $<0$（例：$g=(0,3)$ 给 $t^2+8t^3+21t^4+22t^5+6t^6-2t^7$；$g=(0,4)$ 给 $t^2+6t^3+13t^4+10t^5-4t^6-8t^7$；$t=5$ 时仍有正项、$t=6$ 起全负）。'
         '$G$ 非 $K_4$，且四端点 $\\{0,1,2,4\\}$ 的导出子图只有 $4$ 条边（三角形 $+$ 一条）$\\Longrightarrow$ $(CL)$ 的字面结论与「异常 $\\subseteq$ $K_4+$独立点族」的有限族归约**均被否证**（首个反例 $n=6$、$t\\ge6$）；$Q\\ge0$ 本身不受影响。'
         '独立核验：删除-收缩恒等式在 $t=2,6,10,100$ 上 gap $=0$（两套独立实现：$2^m$ 直接枚举引擎与收缩图引擎；$K_4$ 锚点 $t+t^2-2t^3$ 复现）。｜`COMPUTATIONALLY_VERIFIED`｜`research/r1527a_cl_family.py`、`r1527b_cl_family_fast.py`、`r1526d_cl_verify.py`、`r1527b_cl_family.json`')

O_NET = ('（**R1526 修正**：该「有限类型」归约的**证明**依赖 CL-a，而 CL-a 在 $t$ 大时假（见 §4.5 勘误）；族命题在 $t$ 大时待证，且 $t=100$ 已有族内非 $K_4$ 例外）')
N_NET = ('（**R1526/R1527 修正**：该「有限类型」归约依赖 CL-a，而 CL-a 在 $t$ 大时假；且 $n=6$、$t\\ge6$ 已有有限族**外**的异常对（R1527-A）$\\Longrightarrow$ 该归约在 $n\\ge6$ 被否证，异常分类须重做）')

O_K19 = ('| 19 | 「结论 $=K_4$」型 $(CL)$ 与无 $t$ 量词的 CL-a | $(CL)$ 字面结论在 $t=100$ 有非 $K_4$ 反例（$n=6,m=10$；$t=10$ 仍成立，反例在有限族内）；CL-a 的 $t\\gtrsim20$ 反例（$t=1$ 正） | R1526 |')
N_K19 = ('| 19 | $(CL)$ 有限族分类（补偿侧异常对） | **否证**（R1527-A）：$n=6$、$t\\ge6$ 的异常对在有限族**外**（四端点核仅 $4$ 边）；CL-a 亦无 $t$ 量词（$t\\gtrsim20$ 反例） | R1526/R1527 |')

O_HAG = ('| **H-ag** | 补偿侧 $(CL)$/CL-a 的 $t$-量词缺失：$t=100$ 的族内非 $K_4$ 异常对与 CL-a 大 $t$ 反例（R1526） | 手稿须写 $t$ 量词；不得把 $(CL)$ 结论写成「$G=K_4$」（应为「$\\in$ 有限族」，且族命题在 $t$ 大时待证）；$Q\\ge0$ 本身不受影响（反例图 $Q$ 系数全非负） |')
N_HAG = ('| **H-ag** | 补偿侧 $(CL)$ 分类被否证：$n=6$、$t\\ge6$ 的有限族外异常对（R1527-A）与 CL-a 大 $t$ 反例（R1526） | 手稿不得把「异常 $\\subseteq$ $K_4+$独立点族」或「$(CL)$ 结论 $=K_4$」写成定理；删除-收缩归纳的异常分类须重做；$Q\\ge0$ 本身不受影响（反例图 $Q$ 系数全非负） |')

O_D188 = ('| D-188 | **$(CL)$ 缺 $t$ 量词**：按 R1207-D 的 $\\mathrm{CROSS}$ 定义，「全 $g$ 坏 $\\Rightarrow$ $K_4$ 对边」在 $t=100$ 有非 $K_4$ 反例（$n=6,m=10$；$t=10$ 时仍成立）$\\Longrightarrow$ 异常类有限类型归约仅对 $t\\le t_c$ 成立 | 手稿须写 $t$ 量词；大 $t$ 异常类需重新分类 |')
N_D188 = ('| D-188 | **$(CL)$ 分类被否证（含 $t$-依赖）**：按 R1207-D 的 $\\mathrm{CROSS}$ 定义，「全 $g$ 坏 $\\Rightarrow$ $K_4$ 对边且异常 $\\subseteq$ $K_4+$独立点族」被 $n=6$、$t\\ge6$ 的显式反例否证（R1527-A，四端点核仅 $4$ 边）；$t=100$ 另有多例 | 手稿不得使用该分类；大 $t$ 异常对分类须重做 |')

A4 = ('| R1527 | $(CL)$ 有限族分类在 $n=6$、$t\\ge6$ 被否证：$G$（$6$ 顶点 $8$ 边）、$e=(0,1)$、$f=(2,4)$ 全 $6$ 条 $g$ 的 $\\mathrm{CROSS}<0$，四端点核仅 $4$ 边（非 $K_4$）；$Q_G$ 系数全非负（$Q\\ge0$ 不受影响）；删除-收缩恒等式 gap $=0$ 双实现核验 | `COMPUTATIONALLY_VERIFIED`（显式证书） |')

README_ADD = '''
**R1527（$(CL)$ 有限族分类否证）**：`r1527a_cl_family.py`（初版族检验）、`r1527b_cl_family_fast.py`（快速引擎：同一森林枚举求 $Q_G,Q_{G-g},Q_{G/g}$；$t\\in\\{10,100,1000\\}$、$7908$ 对：异常对 $10$ 例中 $7$ 例在有限族外）、`r1526d_cl_verify.py`（独立收缩图引擎复核：删除-收缩恒等式 gap $=0$；K4 锚点复现）。结论：$(CL)$ 有限族分类在 $n=6$、$t\\ge6$ 被显式反例否证；$Q\\ge0$ 本身不受影响。
'''


def main():
    os.makedirs(BAK, exist_ok=True)
    shutil.copyfile(DOC, os.path.join(BAK, '随机图去环数.md_' + TS + '.md'))
    shutil.copyfile(README, os.path.join(BAK, 'README.md_' + TS + '.md'))
    with open(DOC, encoding='utf-8') as f:
        txt = f.read()
    for old, new in ((O1, N1), (O_NET, N_NET), (O_K19, N_K19), (O_HAG, N_HAG), (O_D188, N_D188)):
        assert txt.count(old) == 1, 'anchor %r count %d' % (old[:50], txt.count(old))
        txt = txt.replace(old, new, 1)
    # 在 N1 之后插入 R1527-A 条目
    anchor = N1
    assert txt.count(anchor) == 1
    txt = txt.replace(anchor, anchor + '\n' + R1527, 1)
    # 附录 A.4：在 R1526 行后插 R1527 行
    a4anchor = '| (a) CL-a 大 $t$ 反例（$g$ 不交：$\\mathrm{CROSS}=5t^3+25t^4+41t^5+19t^6-2t^7$，$t\\ge20$ 负；$t=1$ 正）；(b) $(CL)$ 大 $t$ 非 $K_4$ 异常对（$n=6,m=10$，$t=100$ 全 $8$ 条 $g$ 均 $\\mathrm{CROSS}<0$，$t=10$ 不成立）；(c) 反例图 $Q$ 系数全非负（$Q\\ge0$ 不受影响）；(d) K4 锚点复现 $t+t^2-2t^3$ | 反例 `COMPUTATIONALLY_VERIFIED`（精确多项式 $+$ 独立实现交叉核验） |'
    assert txt.count(a4anchor) == 1, txt.count(a4anchor)
    txt = txt.replace(a4anchor, a4anchor + '\n' + A4, 1)
    with open(DOC + '.tmp', 'w', encoding='utf-8', newline='\n') as f:
        f.write(txt)
    os.replace(DOC + '.tmp', DOC)
    with open(DOC, encoding='utf-8') as f:
        t2 = f.read()
    print('lines', t2.count('\n'), 'bytes', len(t2.encode('utf-8')))
    for key in ['R1527-A（$(CL)$ 的有限族分类在 $n=6$ 被否证', '| R1527 |', '**否证**（R1527-A）',
                '该归约在 $n\\ge6$ 被否证', '| D-188 | **$(CL)$ 分类被否证']:
        print('GREP', key[:34], t2.count(key))
    with open(README, encoding='utf-8') as f:
        rt = f.read().rstrip('\n') + '\n' + README_ADD
    with open(README + '.tmp', 'w', encoding='utf-8', newline='\n') as f:
        f.write(rt)
    os.replace(README + '.tmp', README)
    print('readme', len(rt.encode('utf-8')), 'R1527', rt.count('R1527'))
    print('OK', TS)


if __name__ == '__main__':
    main()