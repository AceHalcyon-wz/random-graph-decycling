# -*- coding: utf-8 -*-
"""R1528/R1529 入档：3-连通「存在好边」经验律 + t 大例外的边界（修正 (CL″)）。"""
import os, shutil, time

ROOT = r'D:/Users/15272/Desktop/AI4MATH'
DOC = os.path.join(ROOT, '随机图去环数.md')
README = os.path.join(ROOT, 'research/README.md')
BAK = os.path.join(ROOT, 'logs/backups')
TS = time.strftime('%Y%m%d_%H%M%S')

R1528 = ('**R1528-A（$\\kappa\\ge3$ 图的「存在好边」经验律与 $(CL″)$ 修正版；`COMPUTATIONALLY_VERIFIED`）**：在 $\\kappa(G)\\ge3$ 的图族（$K_5,K_{33},K_{34},K_{44},K_6$、Petersen、立方体、棱柱 $\\mathrm{Prism}_3,\\mathrm{Prism}_4,\\mathrm{Prism}_5$、随机 3-连通稀疏图 $n=8..10$）上共 $897+720$ 对边对，$t\\in\\{2,7,10,100\\}$ 时**每个边对都有好边**（零例外）；$2$-连通随机图（$144$ 对）亦零例外。'
         '结合 R1527-A（$n=6,t\\ge6$ 的 $2$-连通反例）得修正版分类猜想 **(CL″)**：异常对（全 $g$ 的 $\\mathrm{CROSS}<0$）$\\Longrightarrow$ $(G,e,f)$ 是 $K_4$ 对边型，**或** $\\kappa(G)\\le2$（$t$ 的阈值边界见 R1529-A）。｜`COMPUTATIONALLY_VERIFIED`｜`research/r1528a_3conn.py`、`r1528b_conn.py`、`r1528c_clpp.py`、`r1528b_conn.json`、`r1528c_clpp.json`')

R1529 = ('**R1529-A（$t$ 大时 3-连通例外出现，$(CL″)$ 的 $t$ 边界；`COMPUTATIONALLY_VERIFIED`）**：$47$ 个随机 3-连通图（$n=7..10$，$m\\in[1.5n,2n]$）定向搜索：$t\\le100$ 无例外；$t\\ge1000$ 出现 3-连通例外对。'
         '显式证书（第一例）：$n=8$、$m=16$、$E=\\{(0,6),(2,6),(1,4),(5,7),(0,1),(4,7),(6,7),(5,6),(4,6),(3,6),(0,4),(2,3),(1,2),(0,3),(3,5),(1,5)\\}$、$e=(4,6)$、$f=(2,3)$：全部 $14$ 条 $g$ 的 $\\mathrm{CROSS}$ 在 $t\\ge1000$ 均 $<0$（$t\\le300$ 仍有正项）；第二例 $n=9,m=17$ 在 $t\\ge3000$ 全负。两例 $Q_G$ 的系数全非负（$Q\\ge0$ 不受影响），且经第二实现（收缩图引擎）复核、连通度 $\\kappa=3$ 复核。'
         '$\\Longrightarrow$ $(CL″)$ 只在 $t\\le t_c$ 成立；大 $t$（物理区方向）需另立分类；§4.5 的删除-收缩归纳在物理 $t\\gg1$ 须重做。｜`COMPUTATIONALLY_VERIFIED`｜`research/r1529a_3conn_t.py`、`r1529a_3conn_t.json`')

O_K19 = ('| 19 | $(CL)$ 有限族分类（补偿侧异常对） | **否证**（R1527-A）：$n=6$、$t\\ge6$ 的异常对在有限族**外**（四端点核仅 $4$ 边）；CL-a 亦无 $t$ 量词（$t\\gtrsim20$ 反例） | R1526/R1527 |')
N_K19 = ('| 19 | $(CL)$/$(CL″)$ 异常分类（补偿侧删-缩归纳） | **否证**：$n=6$、$t\\ge6$ 的异常对在有限族**外**（R1527-A）；$\\kappa\\ge3$ 域在 $t\\ge1000$ 亦现例外（R1529-A）$\\Longrightarrow$ 逐 $t$ 无 $t$ 量词的分类架构失效；CL-a 亦无 $t$ 量词 | R1526/R1527/R1529 |')

O_HAG = ('| **H-ag** | 补偿侧 $(CL)$ 分类被否证：$n=6$、$t\\ge6$ 的有限族外异常对（R1527-A）与 CL-a 大 $t$ 反例（R1526） | 手稿不得把「异常 $\\subseteq$ $K_4+$独立点族」或「$(CL)$ 结论 $=K_4$」写成定理；删除-收缩归纳的异常分类须重做；$Q\\ge0$ 本身不受影响（反例图 $Q$ 系数全非负） |')
N_HAG = ('| **H-ag** | 补偿侧 $(CL)$/$(CL″)$ 异常分类被否证：$n=6$、$t\\ge6$ 的有限族外异常对（R1527-A）、$\\kappa\\ge3$ 域 $t\\ge1000$ 例外（R1529-A）、CL-a 大 $t$ 反例（R1526） | 手稿不得把任何无 $t$ 量词的异常分类写成定理；删-缩归纳须按 $t$ 分区或改换不变量；$Q\\ge0$ 本身不受影响（所有反例 $Q$ 系数全非负） |')

O_D188 = ('| D-188 | **$(CL)$ 分类被否证（含 $t$-依赖）**：按 R1207-D 的 $\\mathrm{CROSS}$ 定义，「全 $g$ 坏 $\\Rightarrow$ $K_4$ 对边且异常 $\\subseteq$ $K_4+$独立点族」被 $n=6$、$t\\ge6$ 的显式反例否证（R1527-A，四端点核仅 $4$ 边）；$t=100$ 另有多例 | 手稿不得使用该分类；大 $t$ 异常对分类须重做 |')
N_D188 = ('| D-188 | **$(CL)$/$(CL″)$ 分类被否证（含 $t$-依赖）**：按 R1207-D 的 $\\mathrm{CROSS}$ 定义，「全 $g$ 坏 $\\Rightarrow$ $K_4$ 对边且异常 $\\subseteq$ $K_4+$独立点族」被 $n=6$、$t\\ge6$ 显式反例否证（R1527-A）；$\\kappa\\ge3$ 域 $t\\ge1000$ 亦现例外（$n=8,m=16$；$n=9,m=17$，R1529-A）$\\Longrightarrow$ 任何无 $t$ 量词的异常分类都不可能正确 | 手稿不得使用该分类；删-缩归纳须重做（按 $t$ 分区） |')

O_NET = ('（**R1526/R1527 修正**：该「有限类型」归约依赖 CL-a，而 CL-a 在 $t$ 大时假；且 $n=6$、$t\\ge6$ 已有有限族**外**的异常对（R1527-A）$\\Longrightarrow$ 该归约在 $n\\ge6$ 被否证，异常分类须重做）')
N_NET = ('（**R1526/R1527/R1529 修正**：该「有限类型」归约依赖 CL-a，而 CL-a 在 $t$ 大时假；$n=6$、$t\\ge6$ 已有有限族**外**异常对（R1527-A）；$\\kappa\\ge3$ 域 $t\\ge1000$ 亦现例外（R1529-A）$\\Longrightarrow$ §4.5 的删-缩归纳架构对一般 $t$（含物理区）失效，须按 $t$ 分区或改换不变量）')

O_GAP44 = ('| GAP-44 | 删除-收缩逐边归纳 | **uniform 系数级判死**；一般权重值级转 GAP-47；**R1526**：$(CL)$ 分类缺 $t$ 量词（$t=100$ 有非 $K_4$ 异常对） |')
N_GAP44 = ('| GAP-44 | 删除-收缩逐边归纳 | **uniform 系数级判死**；一般权重值级转 GAP-47；**R1526/R1527/R1529**：$(CL)$/$(CL″)$ 异常分类被否证（$n=6,t\\ge6$ 与 $\\kappa\\ge3,t\\ge1000$ 反例）$\\Longrightarrow$ 该路线对一般 $t$ 判死 |')

A4 = ('| R1528/R1529 | $\\kappa\\ge3$ 图「存在好边」：$t\\le100$ 零例外（$897+720$ 对：$K_5,K_{33},K_{34},K_{44},K_6$、Petersen、立方体、棱柱、随机 3-连通）；$t\\ge1000$ 出现 3-连通例外（$n=8,m=16$；$n=9,m=17$；$Q$ 系数全非负） | `COMPUTATIONALLY_VERIFIED` |')

README_ADD = '''
**R1528/R1529（3-连通「存在好边」与 $t$ 边界）**：`r1528a_3conn.py`（3-连通族初测：$K_4$ 对边 3 例外、其余零）、`r1528b_conn.py`（numpy 向量化引擎，DFS 回滚 DSU 枚举森林）、`r1528c_clpp.py`（$(CL″)$：$\\kappa\\ge3$ 零例外 $720$ 对、$\\kappa=2$ 对照零例外）、`r1529a_3conn_t.py`（$t$ 大边界：$n=8,m=16$ 在 $t\\ge1000$、$n=9,m=17$ 在 $t\\ge3000$ 出现 3-连通例外，$Q$ 系数全非负）。结论：$(CL″)$ 仅在 $t\\le t_c$ 成立；§4.5 删-缩归纳对一般 $t$ 失效。
'''


def main():
    os.makedirs(BAK, exist_ok=True)
    shutil.copyfile(DOC, os.path.join(BAK, '随机图去环数.md_' + TS + '.md'))
    shutil.copyfile(README, os.path.join(BAK, 'README.md_' + TS + '.md'))
    with open(DOC, encoding='utf-8') as f:
        txt = f.read()
    for old, new in ((O_K19, N_K19), (O_HAG, N_HAG), (O_D188, N_D188),
                     (O_NET, N_NET), (O_GAP44, N_GAP44)):
        assert txt.count(old) == 1, 'anchor %r count %d' % (old[:40], txt.count(old))
        txt = txt.replace(old, new, 1)
    a = '｜`COMPUTATIONALLY_VERIFIED`｜`research/r1527a_cl_family.py`、`r1527b_cl_family_fast.py`、`r1526d_cl_verify.py`、`r1527b_cl_family.json`'
    assert txt.count(a) == 1, txt.count(a)
    txt = txt.replace(a, a + '\n' + R1528 + '\n' + R1529, 1)
    a4 = '| R1527 | $(CL)$ 有限族分类在 $n=6$、$t\\ge6$ 被否证'
    assert txt.count(a4) == 1
    # 在 R1527 行之后插入（行尾）
    import re
    m = re.search(r'\n(\| R1527 \|[^\n]*)', txt)
    assert m
    txt = txt.replace(m.group(1), m.group(1) + '\n' + A4, 1)
    with open(DOC + '.tmp', 'w', encoding='utf-8', newline='\n') as f:
        f.write(txt)
    os.replace(DOC + '.tmp', DOC)
    with open(DOC, encoding='utf-8') as f:
        t2 = f.read()
    print('lines', t2.count('\n'), 'bytes', len(t2.encode('utf-8')))
    for key in ['R1528-A（$\\kappa\\ge3$ 图的「存在好边」', 'R1529-A（$t$ 大时 3-连通例外出现',
                '| R1528/R1529 |', '**R1526/R1527/R1529 修正**', '$\\kappa\\ge3$ 域 $t\\ge1000$ 亦现例外']:
        print('GREP', key[:30], t2.count(key))
    with open(README, encoding='utf-8') as f:
        rt = f.read().rstrip('\n') + '\n' + README_ADD
    with open(README + '.tmp', 'w', encoding='utf-8', newline='\n') as f:
        f.write(rt)
    os.replace(README + '.tmp', README)
    print('readme R1528/29', rt.count('R1528'), rt.count('R1529'))
    print('OK', TS)


if __name__ == '__main__':
    main()