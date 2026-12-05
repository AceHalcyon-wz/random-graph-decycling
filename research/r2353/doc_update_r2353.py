# -*- coding: utf-8 -*-
"""Atomic in-place update for R2353-A."""
import io
import os
import shutil

BASE = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
DOC = os.path.join(BASE, '随机图去环数.md')
BAK = os.path.join(BASE, 'logs', 'backups', 'backup_R2353_随机图去环数.md')

R_BLOCK = r"""
**R2353-A（无分母基类因子恒等式、$\vert U\vert=2$ 无限族 $5710$ 项显式证书与 Minkowski 判别式 no-go；无限族 `PROVED`，一般 $U$ `GAP`）**：
探针头：$\mathcal G=\mathrm{Cross}(U,e)\succeq0$ 于 $\vert U\vert=2$（§0.0 队首①）；对象为 $\det M_U(z_0,z_1)$ 的九个 $z$-系数；量词为三颗星的全部符号重数；定义域为 $\mathcal F(U)$ 森林限制（D-371）与 $U=P_2$；状态 `PROOF_CANDIDATE` 由精确系数搜索判定为 `PROVED`。$\mathcal P_1$ 为 $\vert U\vert=2$ 的显式证书，$\mathcal P_2$ 为极化归纳接口（同一 $\det$ 对象）。
(i) 无分母基类因子恒等式（`PROVED`）：R2330-A(ii) 的全连通类计数 $e$ 实际是多项式而非有理函数，
$$g=\prod_fg_f,\quad \alpha=\sum_f\alpha_f\prod_{h\ne f}g_h,\quad \beta,\gamma\ \text{同型},\quad e=\sum_f\varepsilon_f\prod_{h\ne f}g_h+\sum_{f<f'}\big(\alpha_f\beta_{f'}+\alpha_f\gamma_{f'}+\beta_f\alpha_{f'}+\beta_f\gamma_{f'}+\gamma_f\alpha_{f'}+\gamma_f\beta_{f'}\big)\prod_{h\ne f,f'}g_h.$$
门：与 R2330-A 有理式在四组基类（单、双、三星）上逐分量符号残差 $0$（$4/4$）。这条恒等式把 R2352-A(ii) 的坐标映射升级为**整系数环**上的恒等式，是符号证书可计算的关键。
(ii) $\vert U\vert=2$ 无限族证书（`PROVED`）：$U=P_2$（三颗星、九个独立符号重数 $m^v_i$），$\mathcal F(U)$ 恰四个森林；$\det M=\mathcal U\mathcal V-\mathcal G\mathcal W$ 关于 $(z_0,z_1)$ 的九个系数依次为 $1500/1037/432/1037/681/254/432/254/83$ 项，合计 $5710$ 个单项，在 $\mathbb N[t,m^v_i,z_0,z_1]$ 上**零负系数**；$30$ 组随机整数重数（含零退化）扰动全过。故 $\det M_{P_2}\succeq_{\rm coeff}0$ 对全部符号重数成立，$B_\Sigma(P_2)\succeq0$、$\mathrm{Cross}(P_2,e)\succeq0$ 为无限族定理，把 R2352-A(iv) 的 $\vert U\vert=1$ 证书推进一步；此前 R2341-A(iv) 只有共享重数的有限门。
(iii) 极化归纳恒等式（`PROVED`）：由 $V_U=V_{U-e}+z_eV_{U/e}$ 与 R2352-A(iii) 得 $\det M_U=\det M_{U-e}+z_e\,\mathrm{tr}\big(\mathrm{adj}M_{U-e}\cdot M_{U/e}\big)+z_e^2\det M_{U/e}$，其中 $\mathrm{tr}(\mathrm{adj}A\,B)=\mathcal V_A\mathcal U_B+\mathcal U_A\mathcal V_B-\mathcal G_A\mathcal W_B-\mathcal W_A\mathcal G_B=2B(A,B)$。对 $U=P_2$，$M_{U-e}$ 与 $M_{U/e}$ 都是 $P_1$ 型矩阵，故两端 $\det$ 项已由 R2352-A(iv) 显号，唯一新证书是中间的极化迹；(ii) 的 $z_0^1z_1^0$、$z_0^1z_1^1$、$z_0^1z_1^2$ 三类系数（$1037/681/254$ 项）正是它的逐层展开，全部非负。
(iv) Minkowski 判别式 no-go（`PROVED`）：设 $q(A)=\det A=u_Av_A-g_Aw_A$、$B(A,B)$ 为其极化，sympy 给 $B^2-q(A)q(B)$ 展开含 $g_1u_1v_2w_2$、$g_2u_1v_1w_2$ 等混合符号项，故**纯代数 Minkowski 不等式不成立**，Lagrange–Plücker 候选与该判别式残差非零。后果：归纳到一般 $U$ 不能只用 $\det A,\det B\ge0$，必须附加 $A,B$ 同属 $q$ 的双曲锥 $\bar\Gamma$（$\det\ge0$ 且 $u+v>0$），此时 Gårding 方向导数给 $\mathrm{tr}(\mathrm{adj}A\,B)\ge0$ 值级。基例 $\mathrm{sym}M_\varnothing$ 非 PSD（R2352-A(vi)），其负部由 $(\mathcal G-\mathcal W)^2/4$ 承担，故 $\bar\Gamma$ 成员性本身即 R2341-A(iii) 的交叉引理；这是坐标改写而非闭合，$\mathcal K$ 仍 `CONDITIONAL`。
(v) $\mathcal P_2$ 的同一对象（`HEURISTIC`）：$(U)$ 侧 $\mathrm{LS}_n=\det(I-R^n)/\det(I-R)$ 的归纳步亦为 $\det(A+zB)=\det A+z\,\mathrm{tr}(\mathrm{adj}A\,B)+z^2\det B$，与 (iii) 逐字同一；相消指数 $\gamma=-\log\rho_2<\log c$（R2351-A）说明值级 $\bar\Gamma$ 成员性不足以保证率级次指数性，两侧共享的剩余义务仍是带号和的相消证书。
适用条件：(i)(iii)(iv) 在纯星边级多元环；(ii) 只对 $P_2$ 与三颗星；$\vert U\vert\ge3$、含圈 $U$、一般灌木块未覆盖；(iv)(v) 为机制定标，未给 $\frac1n\log\mathrm{LS}\le0$ 的新不等式。P1a 未达成。
门：`research/r2353/p2_cert_fast.py` 与 `decycling_results/finiten/r2353_p2_cert.json`；sympy 1.14 整系数多项式、无分母公式对撞 $4/4$、九个 $z$-系数共 $5710$ 项零负、$30$ 组扰动零失败；R2352 的两个 JSON 提供 $\vert U\vert=1$ 基例。
@@DIFF@@
"""

S00 = r"""### 0.0 当前前线（唯一状态块；每轮原位更新，不另设文件）

最新 R = R2353-A。P1a 未达成；$(U)$、$(L)$ 均未证；$\mathcal K$ 仍 `CONDITIONAL`。

R2352-A 把 $\mathcal K$ 换成 $2\times2$ 行列式坐标 $\det M=\mathcal U\mathcal V-\mathcal G\mathcal W$，给出六分量—五计数的可逆坐标修正 $D=e-\varepsilon$、Gram 分解 $\det M=\det\mathrm{sym}M+\frac{(\mathcal G-\mathcal W)^2}{4}$，并在 $\vert U\vert=1$ 全部符号重数上给出 $63$ 项全正证书。R2353-A 把证书推进到 $\vert U\vert=2$ 的九个独立符号重数（$5710$ 项零负系数），给出无分母基类因子整系数恒等式与极化归纳恒等式 $\det M_U=\det M_{U-e}+z_e\mathrm{tr}(\mathrm{adj}M_{U-e}M_{U/e})+z_e^2\det M_{U/e}$；Minkowski 判别式被判含混合符号项，故归纳到一般 $U$ 需 Gårding 双曲锥成员性，该条件与交叉引理等价，$\mathcal K$ 未闭合。

结论：$(L)$ 侧在 $\vert U\vert\le2$ 的**全部符号重数**上已有非注入型无限族显式证书（合计 $5773$ 个全正单项）；$(U)$ 侧与 $(L)$ 侧共用同一 $\det$ 归纳接口。P1a 的剩余义务精确为：一般 $U$ 的双曲锥成员性（等价于交叉引理）与率级 $\frac1n\log\mathrm{LS}\le0$ 的带号相消证书。

下一步（§10.5 队首，R2353-A 后）：① 把 $\vert U\vert=2$ 证书推到 $\vert U\vert=3$（含三角形 $K_3$）的符号重数族，检验九个 $z$-系数是否仍全正；② 判定 Gårding 双曲锥成员性是否可由 (iii) 的平方项归纳承担（若否则给形式化 no-go）；③ 在 theta 图上写 $\mathrm{LS}$ 的有限闭式并检验相消指数 $\ge\log c$；④ 固定族判根化税相消 $\tilde F_B-F_B\equiv\sigma_B(\beta)$；⑤ 边集森林到顶点集伪森林的口径转换恒等式。

文档统计：唯一权威 `随机图去环数.md`；行数与字节数以文件系统实时统计为准，不在正文自指。维护纪律见 §12.10。
"""

QUEUE_NEW = ("当前队首（2026-11-07 轮末，R2353-A 后）：① 把 $\\vert U\\vert=2$ 证书推到 "
             "$\\vert U\\vert=3$（含三角形 $K_3$）的符号重数族，检验九个 $z$-系数是否仍全正；"
             "② 判定 Gårding 双曲锥成员性是否可由 R2353-A(iii) 的平方项归纳承担，"
             "若否则给形式化 no-go；③ 在 theta 图上写 $\\mathrm{LS}$ 的有限闭式并检验相消指数 "
             "$\\ge\\log c$；④ 固定族判根化税相消 $\\tilde F_B-F_B\\equiv\\sigma_B(\\beta)$；"
             "⑤ 边集森林到顶点集伪森林的口径转换恒等式。")

KILL_NEW = ("补充判死（R2353-A）：禁止用纯代数 Minkowski 不等式 "
            "$B(A,B)^2\\ge\\det A\\det B$ 作归纳（判别式含混合符号项、残差非零）；"
            "禁止把 $\\vert U\\vert\\le2$ 无限族证书读作一般 $U$ 已证；"
            "禁止把 Gårding 双曲锥成员性当已验证（它与交叉引理等价）；"
            "禁止把 $\\det M\\succeq_{\\rm coeff}0$ 的 $z$-系数门当率级 $(U)$ 的证书。")

REVIEW_NEW = (r"""
R2353 弧审稿结论（顶刊审稿人）：本弧把 R2352 的 $\vert U\vert=1$ 证书推广到 $\vert U\vert=2$ 的九个独立符号重数（$5710$ 个单项零负系数），并给出无分母基类因子整系数恒等式与极化归纳恒等式，是可复核的无限族增量；Minkowski 判别式的显式 no-go 把「为什么不能一键归纳」定位到双曲锥成员性，属于诚实的瓶颈刻画而非回避。硬伤三条：其一，$\vert U\vert\le2$ 只是两个小族，$\vert U\vert\ge3$ 与含圈 $U$ 未触及，而 R2341-A(iii) 的交叉引理量词是全部 $U$，有限族推进不改变 P1a 状态；其二，(iv) 承认 $\bar\Gamma$ 成员性与交叉引理等价，故本弧的归纳接口目前是坐标改写而非证明杠杆，这正是前六轮反复出现的「等价改写不提供杠杆」模式；其三，$(U)$ 侧仍只有 $\mathrm{LS}_n$ 的形式类比，未给 $\frac1n\log\mathrm{LS}\le0$ 或相消指数 $\ge\log c$ 的显号证书，五轮重定标问题未消除。升档路径：先在 $\vert U\vert=3$ 上做判别性证书搜索（若出现负系数则立即记录最小反例并回退），再把 $\bar\Gamma$ 成员性写成一条独立于交叉引理的可判定条件（例如 $\mathcal U+\mathcal V$ 的系数支配），最后把 $\mathrm{LS}$ 的相消指数纳入同一 Gram 分解。改进以通过本审查为准，不以 $5710$ 项门全绿为准。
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

    anchor = '(Δ行 +17, ΔB +9101)'
    assert src.count(anchor) == 1
    src = src.replace(anchor, anchor + '\n' + R_BLOCK.strip('\n'), 1)

    a4 = '### 10.3 缺口总表（GAP）'
    assert src.count(a4) == 1
    src = src.replace(a4, KILL_NEW + '\n\n' + a4, 1)

    lines = src.split('\n')
    hits = [i for i, ln in enumerate(lines)
            if ln.startswith('当前队首（2026-11-07 轮末，R2352-A 后）')]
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
    assert chk.count('R2353-A') >= 2 and chk.count('@@DIFF@@') == 0
    assert '\r' not in chk and '\t' not in chk and '|' not in chk
    assert all(ln.count('$') % 2 == 0 for ln in chk.split('\n'))
    print('diff', diff, 'lines', n0, '->', chk.count('\n'),
          'bytes', b0, '->', len(chk.encode('utf-8')))
    print('R2353-A occurrences', chk.count('R2353-A'), 'pipes', chk.count('|'))


if __name__ == '__main__':
    main()
