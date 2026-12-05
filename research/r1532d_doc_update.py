# -*- coding: utf-8 -*-
"""R1531/R1532 入档：R-残差的删-缩归纳蓝图（(L) 核心新路线）。"""
import os, shutil, time, re

ROOT = r'D:/Users/15272/Desktop/AI4MATH'
DOC = os.path.join(ROOT, '随机图去环数.md')
README = os.path.join(ROOT, 'research/README.md')
AGENT = os.path.join(ROOT, 'AGENT.md')
BAK = os.path.join(ROOT, 'logs/backups')
TS = time.strftime('%Y%m%d_%H%M%S')

R1531 = ('**R1531-A（$R$-残差路线：$M_R$ 结构与文档公式复核；`COMPUTATIONALLY_VERIFIED`）**：四终端图 $H$ 记 $N=Z_{\\neg X}Z_{\\neg Y}-ZZ_{\\mathrm{BAD}}$、$X=Z_{D_1}-Z_{D_2}$、$R=N-X^2$（$D_1,D_2$ 为两种交叉配对）。本机精确整数多项式实现（按终端划分 $\\Pi_4$ 枚举森林，$Z_\\pi=\\sum_F t^{|F|}$）：'
         '(i) 锚点复现：$H=C_4$（终端为四顶点）给 $N=2t^2+4t^3=2t^2(2t+1)$，与 R1207-E 的 $K_4$ 对边 $Q$ 闭式一致；'
         '(ii) 文档 R1193-A 的 $M_R=M_N-2X(H-e)X(H/e)$ **逐系数复现 $150/150$**（$M_N=(N(H)-N(H-e)-t^2N(H/e))/t$，$M_R$ 同式由 $R$ 定义；uniform 权 $t$）；'
         '(iii) $R\\ge_{\\rm coeff}0$：$72/72$ 随机 4-终端图（$n=5..8$）与全部基例 $619/619$ 成立；'
         '(iv) 非终端边的 $M_R$ 符号：$94$ 条边中 $92$ 条系数全非负、坏边仅 $2$ 条（负系数集中最高次，与文档 $32/915$ 同趋势）$\\Longrightarrow$ 「好边」远非稀有。｜`COMPUTATIONALLY_VERIFIED`｜`research/r1531a_Rrec.py`、`r1531b_Rdeep.py`、`r1531b_Rdeep.json`')

R1532A = ('**R1532-A（$R$-归纳方案的机械闭环；`COMPUTATIONALLY_VERIFIED`）**：方案：若 $H$ 有非终端边 $e$ 使 $M_R(H,e)\\ge_{\\rm coeff}0$ 且 $R(H-e),R(H/e)\\ge_{\\rm coeff}0$（归纳假设），则由 $R(H)=R(H-e)+tM_R+t^2R(H/e)$ 得 $R(H)\\ge_{\\rm coeff}0$；基例 $=$ 无非终端边的图（直接计算）。'
          '递归验证器（精确整数、memo）：$260$ 个随机 4-终端图（$n=5..9$、$m\\le13$）中 $258$ 个闭环成功（两批 $120/120$、$138/140$）；**基例 $619/619$ 全部系数非负**。失败全部来自「所有非终端边的 $M_R$ 均含负系数」的**停滞图**（最小 $n=7,m=8$，唯一非终端边 $(4,5)$ 为坏边；停滞图本身 $R\\ge_{\\rm coeff}0$，直接计算可验）。'
          '$\\Longrightarrow$ $(L)$ 核心 $N\\ge0$ 的**新归纳蓝图**：$R\\ge_{\\rm coeff}0\\Rightarrow N=X^2+R\\ge0$（$t>0$ 时 $X(t)^2\\ge0$）。缺两件纸面工作：坏边/停滞族分类（选择规则）与停滞族基例证明。｜`COMPUTATIONALLY_VERIFIED`｜`research/r1532a_verifier.py`、`r1532c_stalldiag.py`、`r1532a_verifier.json`、`r1532b_badedges.json`')

REV = ('**审稿结论（R1532 里程碑，增量）**：增量 $=$ 一条被机械验证的删-缩归纳蓝图（$R$-残差路线；绕开 §4.5 的 $\\mathrm{CROSS}$/$(CL)$ 障碍）$+$ 文档 $M_R$ 公式复核 $+$ 坏边/停滞图刻画。**学术档次**：若两件缺件补上，$(L)$ 核心（uniform 权 $N\\ge0$）即闭合，属可上抬一区的骨架；当前仍为蓝图（二区）。'
       '**硬伤**：① 停滞族与坏边刻画仅有计算证据（$n\\le9$）；② 仅 uniform 权 $t$（一般权重未处理）；③ 基例（无非终端边）的系数非负未纸面化（仅 $619/619$ 计算）；④ 递归用「任一好边」而非规范选边。**升档路径**：① 证坏边的结构刻画（何时 $M_R$ 含负系数——候选：核族最高次项/终端距离）；② 扩大基例族使停滞图被覆盖；③ 把 $M_N=M_R+2X_0X_1$ 的符号与 $X$ 的终端划分解释结合，尝试「最深层/最靠近终端」的规范选边。')

O_NET = ('（**R1526/R1527/R1529 修正**：该「有限类型」归约依赖 CL-a，而 CL-a 在 $t$ 大时假；$n=6$、$t\\ge6$ 已有有限族**外**异常对（R1527-A）；$\\kappa\\ge3$ 域 $t\\ge1000$ 亦现例外（R1529-A）$\\Longrightarrow$ §4.5 的删-缩归纳架构对一般 $t$（含物理区）失效，须按 $t$ 分区或改换不变量）')
N_NET = (O_NET[:-1] + '；**R1532 新蓝图**：$R=N-X^2$ 的删-缩归纳（$M_R$ 路线）绕开 $\\mathrm{CROSS}$ 障碍，机械验证 $258/260$ 闭环、基例 $619/619$，缺坏边/停滞族纸面刻画）')

GAP58 = ('| GAP-58 | 相邻对 Kahn 的证明：$\\vert M\\vert\\le1$ 已闭、$\\vert M\\vert\\ge2$ 只剩下 $C_{11}$ | 见 §9.5 |')
GAP64 = ('| GAP-64 | $R_{\\rm coeff}\\ge0$ 的删-缩归纳（$(L)$ 核心新蓝图）：好边 $=$ $M_R\\ge_{\\rm coeff}0$ 的非终端边；停滞图 $=$ 全非终端边皆坏 | 蓝图 $+$ `COMPUTATIONALLY_VERIFIED`（$258/260$ 闭环、基例 $619/619$、坏边 $2/94$）；**下一动作**：坏边结构刻画 $\\to$ 停滞族基例 $\\to$ 一般权重推广 |')

H_AH = ('| **H-ah** | $R$-残差归纳蓝图（R1531/R1532）：$M_R$ 公式复核 $150/150$、坏边 $2/94$、停滞图（最小 $n=7,m=8$）、基例 $619/619$ | 手稿可用作 $(L)$ 核心新骨架；但须把坏边刻画/停滞基例写成引理，且目前仅 uniform 权；不得与已判死的 $\\mathrm{CROSS}$/$(CL)$ 路线混写 |')

A4 = ('| R1531/R1532 | $R=N-X^2$ 删-缩归纳蓝图：$M_R=M_N-2X(H-e)X(H/e)$ 复现 $150/150$；基例 $619/619$；$260$ 图中 $258$ 闭环、$2$ 停滞（全非终端边坏）；坏边 $2/94$；$R\\ge_{\\rm coeff}0$ | `COMPUTATIONALLY_VERIFIED`｜PROVED-identity |')

README_ADD = '''
**R1531/R1532（$R$-残差的删-缩归纳蓝图）**：`r1531a_Rrec.py`（四终端图 $N,X,R$ 的精确多项式引擎；锚点 $N(C_4)=2t^2+4t^3$）、`r1531b_Rdeep.py`（$M_R=M_N-2X(H-e)X(H/e)$ 复现 $150/150$；$M_R$ 符号统计 $92/94$ 非负）、`r1532a_verifier.py`（递归归纳验证器：$258/260$ 闭环、基例 $619/619$）、`r1532b_badedges.py`（坏边特征）、`r1532c_stalldiag.py`（停滞诊断：最小停滞图 $n=7,m=8$）、`r1532d_doc_update.py`（入档脚本）。结论：$(L)$ 核心的 $R$-残差归纳蓝图（缺坏边/停滞族纸面刻画）。
'''

AGENT_ADD = '\n8. **$(L)$ 核心新蓝图（R1531/R1532）**：$R=N-X^2$ 的删-缩归纳（$M_R$ 路线）绕开 $\\mathrm{CROSS}$/$(CL)$ 障碍；机械验证 $258/260$ 闭环、基例 $619/619$、坏边 $2/94$；待做：坏边结构刻画 + 停滞族基例 + 一般权重推广（详见 `随机图去环数.md` §4.5）。'


def main():
    os.makedirs(BAK, exist_ok=True)
    for p in (DOC, README, AGENT):
        shutil.copyfile(p, os.path.join(BAK, os.path.basename(p) + '_' + TS + '.md'))
    with open(DOC, encoding='utf-8') as f:
        txt = f.read()
    # 1) §4.5 末尾插入（4.6 标题前）
    anchor = '### 4.6 拟阵口径、平衡性与文献身份'
    assert txt.count(anchor) == 1
    txt = txt.replace(anchor, R1531 + '\n' + R1532A + '\n' + REV + '\n\n' + anchor, 1)
    # 2) NET
    assert txt.count(O_NET) == 1, txt.count(O_NET)
    txt = txt.replace(O_NET, N_NET, 1)
    # 3) GAP-64
    assert txt.count(GAP58) == 1
    txt = txt.replace(GAP58, GAP58 + '\n' + GAP64, 1)
    # 4) H-ah
    m = re.search(r'\n(\| \*\*H-ag\*\*[^\n]*)', txt)
    assert m
    txt = txt.replace(m.group(1), m.group(1) + '\n' + H_AH, 1)
    # 5) A.4
    m = re.search(r'\n(\| R1528/R1529 \|[^\n]*)', txt)
    assert m
    txt = txt.replace(m.group(1), m.group(1) + '\n' + A4, 1)
    with open(DOC + '.tmp', 'w', encoding='utf-8', newline='\n') as f:
        f.write(txt)
    os.replace(DOC + '.tmp', DOC)
    with open(DOC, encoding='utf-8') as f:
        t2 = f.read()
    print('doc lines', t2.count('\n'), 'bytes', len(t2.encode('utf-8')))
    for key in ['R1531-A（$R$-残差路线', 'R1532-A（$R$-归纳方案的机械闭环', '审稿结论（R1532 里程碑',
                '| GAP-64 |', '| **H-ah** |', '| R1531/R1532 |', 'R1532 新蓝图']:
        print('GREP', key[:28], t2.count(key))
    with open(README, encoding='utf-8') as f:
        rt = f.read().rstrip('\n') + '\n' + README_ADD
    with open(README + '.tmp', 'w', encoding='utf-8', newline='\n') as f:
        f.write(rt)
    os.replace(README + '.tmp', README)
    with open(AGENT, encoding='utf-8') as f:
        at = f.read()
    anchor2 = '7. 手稿收尾（干净定理入稿 + 待入稿增量清单见 `随机图去环数.md` §12.4）。'
    assert at.count(anchor2) == 1, at.count(anchor2)
    at = at.replace(anchor2, anchor2 + AGENT_ADD, 1)
    with open(AGENT + '.tmp', 'w', encoding='utf-8', newline='\n') as f:
        f.write(at)
    os.replace(AGENT + '.tmp', AGENT)
    print('readme', len(rt.encode('utf-8')), 'agent R1531/R1532',
          at.count('R1531/R1532'), 'agent bytes', len(at.encode('utf-8')))
    print('OK', TS)


if __name__ == '__main__':
    main()