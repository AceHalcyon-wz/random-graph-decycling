# -*- coding: utf-8 -*-
"""Atomic in-place update for R2352-A (second layer of the identity protocol)."""
import io
import os
import shutil

BASE = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
DOC = os.path.join(BASE, '随机图去环数.md')
BAK = os.path.join(BASE, 'logs', 'backups', 'backup_R2352_随机图去环数.md')

R_BLOCK = r"""
**R2352-A（恒等式化协议：$\mathcal K$ 的 $2\times2$ 行列式坐标、六分量—五计数精确映射与 $\vert U\vert=1$ 无限族显式证书；恒等式与无限族 `PROVED`，一般 $U$ `GAP`）**：
探针头：$\mathcal G=\mathrm{Cross}(U,e)=B(V_{U-e},V_{U/e})\succeq0$（§0.0 队首④）；对象为 $Q(v)=uv'-gw$ 在 $U$-森林生成函数上的极化；量词为每个简单 $U$、每条非环边 $e$、每独立重数；定义域为纯星图与森林限制 $\mathcal F(U)$（D-371）；状态 `GAP`。$\mathcal P_1$ 为 $\mathrm{Cross}$ 的显式有理证书，$\mathcal P_2$ 为 $(U)$ 侧 $\mathrm{LS}$ 的有限闭式与相消指数，二者由同一行列式对象实例化（L3 普适性闸）。
第一层三问：一、等价关系生成元为分量交换 $\kappa$、终端置换 $S_3$、删除—收缩对合 $\delta_e$；保持 $z^F$ 分次、终端标记与 $\mathcal F(U)$ 定义域；$\mathcal G$ 的符号在 $\kappa,\delta_e$ 下不可见，因 $Q$ 是 $\Lambda^2$ Gram 行列式（R2310-A(iii)）。二、商空间不变量为 $\det M(z)=\mathcal U\mathcal V-\mathcal G\mathcal W$；$\mathcal G$ 是它的极化即初形式，谱隙为 $M$ 的最小奇异值。三、双射为 R2333-A(v) 的纤维恒等式 $v(H)=\sum_{S\in\mathcal F(U)}z^Sv_S$；$\mathcal G$ 两边是同一 $\alpha$-桶的 $(F,F')$ 与 $(S\cup\{e\},S')$ 两种分拆，映射 $S\mapsto S\cup\{e\}$、逆为删 $e$，不动点集为 $e$ 成环的森林，被 D-371 排除。
第二层逐字替换（六源、跨六族、两轮内不复用）：Vasc 2026 导数—边界分裂加整数同余对角占优 Gram（逻辑与计算族，不像）→ 导数换 $z_e$ 极化、边界面换 $U-e$、整数同余换 Schur 因子；Schur 补与算子单调性（分析）→ 主元 $\mathcal U$ 与 Schur 余 $\mathcal V-\mathcal G\mathcal W/\mathcal U$；离散 Morse 与组合 Laplace–Hodge（组合）→ $U$-森林格复形、$\mathrm{Cross}$ 为 Laplace 非对角元；自由卷积 R-变换（概率统计物理）→ $\det M$ 为四生成函数的自由卷积、相消指数为 R-变换半径；SONC/SAGE 电路证书（离散优化）→ 负单项在 Newton 中点（R2332-A）；Witt 群与 Grothendieck–Witt 环（数论，不像）→ $Q$ 的二次型类、判别式即 $\det M$。六源全部合法：L1 为有限整系数良定义对象；L2 不关闭主队列、无未核验机时数值或空腔预测入链；L3 六者均在 $\mathcal P_1$ 与 $\mathcal P_2$ 上实例化。
(i) 单星闭式与高阶相消（`PROVED`）：置 $P=(p,q,r)$、$g=1+(p+q+r)t$、$\alpha=pqt^2$、$\beta=qrt^2$、$\gamma=prt^2$、$\varepsilon=pqrt^3$、$D=0$、$w=\varepsilon-\gamma$、$u=\alpha+\gamma$、$v'=\beta+\gamma$，则 $Q(\mathrm{star})=uv'-gw=prt^2(1+pt)(1+rt)\succeq_{\rm coeff}0$；证明为 $q^2,pq,qr$ 三项在括号内精确相消，与 R2341-A(i) 逐字一致。sympy 符号残差 $0$。
(ii) 六分量—五计数的精确坐标映射（`PROVED`）：对基类因子族（R2330-A）令 $G=\prod_fg_f$、$A=\sum_f\alpha_f/g_f$、$B,C,W$ 同型、$Q_f=\sum_f(\alpha_f\beta_f+\alpha_f\gamma_f+\beta_f\gamma_f)/g_f^2$、$e=G(W+AB+AC+BC-Q_f)$。取 $g=G$、$\alpha=GA$、$\beta=GB$、$\gamma=GC$、$D=e-\varepsilon$、$w=e-\gamma$，则 $Q(v)=(\alpha+\gamma)(\beta+\gamma)-gw=G^2(C^2+C+Q_f-W)=T_{\rm c}$。故 R2341-A 的六分量与 R2330-A 的五计数环由**可逆的一维坐标修正** $D=e-\varepsilon$ 联系，编码税恰是单因子三连接子 $\varepsilon$ 方向，与 R2312-A(ii) 的 $z_e$ 一维障碍精确同址。门：四组基类符号残差 $0$，全 $2^m$ 森林枚举按 $t^{\vert F\vert}$ 加权的独立引擎 $4/4$ 零失配。
(iii) 行列式恒等式（`PROVED`）：记 $\mathcal U,\mathcal V,\mathcal G,\mathcal W$ 为 $u,v',g,w$ 的 $U$-森林生成函数，则 $\frac12\mathcal B_{\rm gen}=\mathcal U\mathcal V-\mathcal G\mathcal W=\det M$，$M=\begin{pmatrix}\mathcal U&\mathcal G\\\mathcal W&\mathcal V\end{pmatrix}$，且 $\mathrm{Cross}(U,e)=[z_e]\det M$、$\det M=\det\mathrm{sym}M+\frac{(\mathcal G-\mathcal W)^2}{4}$（任意 $2\times2$ 矩阵的 Gram 分解，第二项显号平方）。另一恒等式为极化 $\det(M_{U-e}+z_eM_{U/e})=\det M_{U-e}+z_e\mathrm{tr}(\mathrm{adj}M_{U-e}\cdot M_{U/e})+z_e^2\det M_{U/e}$。门：四个固定族（$\vert U\vert=1,2,3$ 含三角形）上恒等式残差 $0$。
(iv) $\vert U\vert=1$ 的无限族显式证书（`PROVED`）：两星重数 $P=(p,q,r)$、$Q'=(p_2,q_2,r_2)$，唯一 $U$-边 $h$ 给 $\mathcal F(U)=\{\varnothing,\{h\}\}$，$\det M=\underbrace{T_{\rm c}(\text{两独立星})}_{\text{R2328-A}\ \succeq0}+z_h\,\mathrm{Cross}+z_h^2\underbrace{Q(\mathrm{star}(P+Q'))}_{\text{(i)}\ \succeq0}$。$\mathrm{Cross}=u_0v_1+u_1v_0-g_0w_1-g_1w_0$ 展开为 $t^2$ 乘一个 $63$ 项多项式，在 $\mathbb N[t,p,q,r,p_2,q_2,r_2]$ 上**系数全非负**（最小系数 $2$、零负项），故 $\det M\succeq_{\rm coeff}0$ 对一切符号重数成立，$\mathrm{MTP}_{\rm star}$ 在 $\vert U\vert=1$ 的**全部重数**上由有限有理证书证成；此前 R2337-A 只给 $\alpha\equiv1$ 的有限门。$40$ 组整数重数扰动（含零重数退化）全过，零负系数。
(v) 三条代数层 no-go（`PROVED`）：标准 Schur 整除失败，两族余式为 $-t^3(3t+1)$ 与 $-4t^2(t+2)(4t+1)(3t^2+26t+1)/75$，均与 $z$ 无关且严格负；对称 Gram 门失效，$\det\mathrm{sym}M$ 在四固定族分别有 $14/14/48/114$ 个负单项，全部由 $\frac{(\mathcal G-\mathcal W)^2}{4}$ 精确补偿，而 $\det M$ 本身四族系数全非负；自然两分 $u_0v_1-g_1w_0$ 与 $u_1v_0-g_0w_1$ 各含 $-2pqq_2rr_2t^3$ 型负项。故 Vasc 型导数—边界分裂与整数同余 Gram **不能直搬**到本坐标环，正确载体是非对称 Gram 分解，这把 R2343-A/R2344-A 的四条局部门关闭升级为第五条代数门关闭。
(vi) $\mathcal P_2$ 的同一对象（`HEURISTIC` 定标）：$(U)$ 侧单环 $\mathrm{LS}_n=1+\sum_{j\ge2}r_j^n=\det(I-R^n)/\det(I-R)$，相消指数 $\gamma=-\log\rho_2$；$\det M=\det\mathrm{sym}M+\frac{(\mathcal G-\mathcal W)^2}{4}$ 与 $\mathrm{LS}_n$ 同为行列式商，(iii) 的极化恒等式给出 $(U)$ 侧的有限闭式归纳接口。基例 $\mathrm{sym}M_\varnothing$ 非 PSD，其负部由 $(g-w)^2/4$ 承担；一般 $U$ 的归纳障碍精确定位为「该平方项在 $z_e$ 下是否保持支配」，为可判定的值级条件，未证 ER。
适用条件与残余：(i)–(v) 只在纯星边级多元环与 $\mathcal F(U)$ 森林限制；(iv) 只对 $\vert U\vert=1$；$R_n$ 与 $\mathrm{Cross}$ 的 $\vert U\vert\ge2$ 符号重数证书、$\mathrm{sym}M_U$ 的支配条件、$(U)$ 侧 $\mathrm{LS}$ 的率级 $\le0$ 均未闭合。P1a 未达成，$\mathcal K$ 仍 `CONDITIONAL`。
门：`research/r2352/det_schur_cert.py`、`research/r2352/symbolic_cross_cert.py` 与 `decycling_results/finiten/r2352_det_schur_cert.json`、`r2352_symbolic_cross_cert.json`；sympy 1.14 精确符号零残差、全 $2^m$ 森林枚举独立对撞 $4/4$、Fraction 精确有理系数、四固定族 Gram 恒等式 $4/4$、$40$ 组扰动门。
@@DIFF@@
"""

S00 = r"""### 0.0 当前前线（唯一状态块；每轮原位更新，不另设文件）

最新 R = R2352-A。P1a 未达成；$(U)$、$(L)$ 均未证；$\mathcal K$ 仍 `CONDITIONAL`。

R2352-A 把 $\mathcal K$ 从注入/移动族坐标换成 $2\times2$ 行列式坐标：给出六分量 $Q$-形式与五计数环的精确可逆坐标映射 $D=e-\varepsilon$、$\frac12\mathcal B_{\rm gen}=\det M$、$\det M=\det\mathrm{sym}M+\frac{(\mathcal G-\mathcal W)^2}{4}$，并在 $\vert U\vert=1$ 的**全部符号重数**上给出 $\mathrm{Cross}$ 的 $63$ 项全正显式证书（无限族 `PROVED`）；同时证三条代数层 no-go（Schur 整除余式负、对称 Gram 门有 $14/14/48/114$ 个负单项、自然两分各含负项），把 Vasc 型证书直搬判死。R2347–R2351 的 $(U)$ 侧五轮把靶心定为「带号环修正和的次指数性，相消指数 $\ge\log c$」；R2352-A 的 $(iii)$ 极化恒等式给出两侧共用的有限闭式归纳接口。

结论：$(L)$ 侧的不可约核首次有了一个**非注入型**的代数坐标（$\det M$），且 $\vert U\vert=1$ 无限族已由有限有理证书闭合；$(U)$ 侧与 $(L)$ 侧现在共用同一个 $2\times2$ 行列式对象。P1a 未完成；$(L)$ 侧剩余为 $\vert U\vert\ge2$ 的符号重数证书与 $\mathrm{sym}M_U$ 的支配条件；$(U)$ 侧剩余为 $\frac1n\log\mathrm{LS}\le0$ 的显号证书。

下一步（§10.5 队首，R2352-A 后）：① 把 (iii) 的极化归纳接口与 (iv) 的 $63$ 项证书推到 $\vert U\vert=2$ 的符号重数无限族；② 判定 $\mathrm{sym}M_U$ 的支配条件是否可由 (iii) 的平方项归纳承担；③ 在 theta 图上写 $\mathrm{LS}$ 的有限闭式并检验相消指数 $\ge\log c$；④ 固定族判根化税相消 $\tilde F_B-F_B\equiv\sigma_B(\beta)$；⑤ 边集森林到顶点集伪森林的口径转换恒等式。

文档统计：唯一权威 `随机图去环数.md`；行数与字节数以文件系统实时统计为准，不在正文自指。维护纪律见 §12.10。
"""

QUEUE_NEW = ("当前队首（2026-11-07 轮末，R2352-A 后）：① 把 R2352-A(iii) 的极化归纳接口与 (iv) "
             "的 $63$ 项证书推到 $\\vert U\\vert=2$ 的符号重数无限族；② 判定 $\\mathrm{sym}M_U$ "
             "的支配条件是否由 (iii) 的平方项归纳承担；③ 在 theta 图上写 $\\mathrm{LS}$ 的有限闭式"
             "并检验相消指数 $\\ge\\log c$；④ 固定族判根化税相消 "
             "$\\tilde F_B-F_B\\equiv\\sigma_B(\\beta)$；⑤ 边集森林到顶点集伪森林的口径转换恒等式。")

KILL_NEW = ("补充判死（R2352-A）：禁止把 Vasc 型导数—边界分裂或对称 Gram 证书直搬"
            "（$\\det\\mathrm{sym}M$ 在四固定族有 $14/14/48/114$ 个负单项）；"
            "禁止用 Schur 整除作证书（余式 $-t^3(3t+1)$ 与 $-4t^2(t+2)(4t+1)(3t^2+26t+1)/75$ 为负）；"
            "禁止把 $\\vert U\\vert=1$ 无限族证书读作 $\\vert U\\vert\\ge2$ 已证；"
            "禁止把 $\\det M\\succeq_{\\rm coeff}0$ 的固定族读数当 $\\mathcal K$ 已闭合。")

REVIEW_NEW = (r"""
R2352 弧审稿结论（顶刊审稿人）：本弧的实质增量是把 $\mathcal K$ 从「桶级注入/移动族」坐标换成 $2\times2$ 行列式坐标，并在 $\vert U\vert=1$ 的全部符号重数上给出 $63$ 项全正显式证书——这是本项目首个「非注入型、无限族、有限有理 witness」的 $\mathrm{Cross}$ 定理，符合 2026 的证书格式；单星闭式中 $q^2,pq,qr$ 项的精确相消、六分量—五计数的可逆坐标修正 $D=e-\varepsilon$、以及 $\det M=\det\mathrm{sym}M+(\mathcal G-\mathcal W)^2/4$ 的 Gram 分解均为可独立复核的精确恒等式。硬伤三条：其一，证书只覆盖 $\vert U\vert=1$，而 $\mathcal K$ 的量词是全部 $U$，R2345-A(ii) 的 $26$ 项跨分量耦合说明 $\vert U\vert\ge2$ 不是形式外推；其二，(vi) 的 $(U)$ 侧 $\mathrm{LS}_n=\det(I-R^n)/\det(I-R)$ 只是同一格式的定标，未给 $\frac1n\log\mathrm{LS}\le0$ 的新不等式，五轮重定标问题仍未消除；其三，$\mathrm{sym}M_\varnothing$ 非 PSD，归纳接口缺少基例支配的纸面证明，故 (iii) 的极化恒等式目前只是坐标改写而非证明杠杆。升档路径：先在 $\vert U\vert=2$ 上算出 $\mathrm{Cross}$ 的符号闭式并检验其是否仍为全正，再把 $(\mathcal G-\mathcal W)^2/4$ 的归纳支配写成一条可证的值级不等式，最后把 $\mathrm{LS}$ 的相消指数纳入同一 Gram 分解。改进以通过本审查为准，不以四族门全绿为准。
""")


def main():
    for name, block in [('R', R_BLOCK), ('S00', S00), ('QUEUE', QUEUE_NEW),
                        ('KILL', KILL_NEW), ('REVIEW', REVIEW_NEW)]:
        assert not [ln for ln in block.split('\n') if ln.count('$') % 2], name
        assert '|' not in block, name
    with io.open(DOC, 'r', encoding='utf-8', newline='') as f:
        src = f.read()
    n0 = src.count('\n')
    b0 = len(src.encode('utf-8'))
    os.makedirs(os.path.dirname(BAK), exist_ok=True)
    shutil.copy2(DOC, BAK)

    a = src.index('### 0.0 当前前线（唯一状态块；每轮原位更新，不另设文件）')
    b = src.index('### 0.1 对象与目标')
    assert src.count('### 0.0 当前前线（唯一状态块；每轮原位更新，不另设文件）') == 1
    src = src[:a] + S00 + '\n' + src[b:]

    anchor = '(Δ行 +10, ΔB +3305)'
    assert src.count(anchor) == 1
    src = src.replace(anchor, anchor + '\n' + R_BLOCK.strip('\n'), 1)

    a4 = '### 10.3 缺口总表（GAP）'
    assert src.count(a4) == 1
    src = src.replace(a4, KILL_NEW + '\n\n' + a4, 1)

    lines = src.split('\n')
    hits = [i for i, ln in enumerate(lines)
            if ln.startswith('当前队首（2026-11-07 轮末，R2351-A 后）')]
    assert len(hits) == 1, hits
    lines[hits[0]] = QUEUE_NEW
    src = '\n'.join(lines)

    a7 = '## 12 当前状态、依赖地图与下一步'
    assert src.count(a7) == 1
    src = src.replace(a7, REVIEW_NEW.strip('\n') + '\n\n' + a7, 1)

    n1 = src.count('\n') + (0 if src.endswith('\n') else 1)
    trial = '(Δ行 %+d, ΔB %+d)' % (n1 - n0, 0)
    b1 = (len(src.encode('utf-8')) - len('@@DIFF@@') +
          len(trial.encode('utf-8')))
    diff = '(Δ行 %+d, ΔB %+d)' % (n1 - n0, b1 - b0)
    assert src.count('@@DIFF@@') == 1
    src = src.replace('@@DIFF@@', diff, 1)
    with io.open(DOC, 'w', encoding='utf-8', newline='') as f:
        f.write(src)

    with io.open(DOC, 'r', encoding='utf-8', newline='') as f:
        chk = f.read()
    assert chk.count('R2352-A') >= 2 and chk.count('@@DIFF@@') == 0
    assert '\r' not in chk and '\t' not in chk and '|' not in chk
    assert all(ln.count('$') % 2 == 0 for ln in chk.split('\n'))
    print('diff', diff, 'lines', n0, '->', chk.count('\n'),
          'bytes', b0, '->', len(chk.encode('utf-8')))
    print('R2352-A occurrences', chk.count('R2352-A'), 'pipes', chk.count('|'))


if __name__ == '__main__':
    main()
