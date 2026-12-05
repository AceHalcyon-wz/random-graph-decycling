# -*- coding: utf-8 -*-
"""Atomic in-place update of the single authoritative document for R2347-A.

Reads binary (UTF-8, newline=''), asserts unique anchors, writes once,
then re-checks lines/bytes/UTF-8/dollar-parity/CR/tab/pipe counts.
All LaTeX is carried in raw strings.
"""
import io
import os
import shutil

BASE = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
DOC = os.path.join(BASE, '随机图去环数.md')
BAK = os.path.join(BASE, 'logs', 'backups',
                   'backup_R2347_随机图去环数.md')

R_BLOCK = r"""
**R2347-A（$(U)$ 侧平方—散度精确相消、根化插值的 Gram 凸性与第二变分归约；恒等式 `PROVED` 加精确门）**：(i) 有效域 $\mu=c\kappa\ge1$（§0.4(d)；$\mu<1$ 时 $\psi\equiv0$、$\Lambda^{ann}=0$）。记 $\Lambda^{ann}(\mu)=\mu-1-\log\mu=\mathrm{KL}(\mathrm{Poi}(1)\Vert\mathrm{Poi}(\mu))=\psi(\mu)+\mu\psi'(\mu)$、$\psi(\mu)=\frac\mu2-\log\mu-\frac1{2\mu}$，则
$$\psi=\Lambda^{ann}-\frac{(\mu-1)^2}{2\mu}=\int_1^\mu\frac{(t-1)^2}{2t^2}\,dt,\qquad A(\kappa)=h(\kappa)-\kappa\Lambda^{ann}(c\kappa)+\frac{(c\kappa-1)^2}{2c}.$$
后两项在 $\kappa_0=1/c$ 的二阶系数同为 $c/2$ 且相减精确相消，首非零阶 $-\frac{c^2}{6}(\kappa-\frac1c)^3$（四阶 $\frac{c^3}{12}$）：R2346-A 的三阶接触由「$\chi^2$ 平方减 KL 散度」承担，不是 $\sinh^2$ 偶性的孤立事实。$\int_{1/c}^{\kappa_q}\Lambda^{ann}(3\kappa)d\kappa=0.1309474578=h(\kappa_q)-A(\kappa_q)$ 逐位一致。
(ii) 有限 $n$ 逐图望远镜（无 $o(1)$、无 whp、无独立性）：置 $\pi_j=\frac{(j+1)N_{j+1}}{(n-j)N_j}$、$\pi_j^{ann}=\frac{(j+1)\mathbb E N_{j+1}}{(n-j)\mathbb E N_j}$，则 $\log\frac{\mathbb E N_k}{N_k(G)}=\sum_{j<k}\log\frac{\pi_j^{ann}}{\pi_j(G)}$ 对一切 $k\le k_{\max}$ 精确成立，$\log\binom nk$ 级组合熵两侧相消。故 $(U)$ 的核心是「逐层亏损 $\sum_{j<\kappa n}(\Lambda_j-\Lambda_j^{ann})$ 达到阈值 $A(\kappa)-\beta^*(\kappa_q-\kappa)$」，在 $\kappa_q$ 处阈值 $=A(\kappa_q)=0.264461$，与 $(L)$ 同一常数。
(iii) 根化插值（两侧共用的新对象）：$\mathcal R_G(\alpha;w)=\sum_{F\ \mathrm{forest}}\big(\prod_{e\in F}w_e\big)\prod_{C\in\pi(F)}\vert C\vert^\alpha$、$S=\sum_C\log\vert C\vert$、$\mu_\alpha$ 为其 Gibbs 测度。则 $\mathcal R_G(1)=\det(I+L_w)$（R1213-A 的 Gram 行列式）、$\mathcal R_G(0)=Z_G$（$(L)$ 核心），且精确有 $\partial_\alpha^2\log\mathcal R_G=\mathrm{Var}_{\mu_\alpha}(S)\succeq0$、$\log\mathcal R_G(1)-\log\mathcal R_G(0)=\int_0^1\mathbb E_{\mu_\alpha}[S]d\alpha$、$\frac{\mathcal R_G(1)}{\mathcal R_G(0)}=\mathbb E_{\mu_0}\big[\prod_C\vert C\vert\big]=\big(\mathbb E_{\mu_1}\big[\prod_C\vert C\vert^{-1}\big]\big)^{-1}$；凸性给无条件双侧夹逼 $\mathbb E_{\mu_0}[S]\le$ 税 $\le\mathbb E_{\mu_1}[S]$。故 $(U)$ 的编码税（§2.6）与 $(L)$ 的尺寸偏置门（R1213-B/R1721-E/D-93）是同一一维凸模的两个端点；R1721-C 的 $\alpha$-桥非单调由 $\mathbb E_{\mu_1}[S]-\mathbb E_{\mu_0}[S]=\int_0^1\mathrm{Var}_{\mu_\alpha}(S)d\alpha>0$ 精确承担（四图门每顶点 $0.0128$–$0.0165$），故任何单点 $\alpha$ 空腔估计在 $\Theta(n)$ 尺度必失；该 $\Theta(n)$ 判断为门内推断、未证一般图。
(iv) $(U)$ 的第二变分归约（条件）：$\mathcal D=F_B-F$、$\mathcal D''=\frac1n(\mathrm{Var}_B(\vert A\vert)-\mathrm{Var}_q(\vert A\vert))$。恒等式 $\mathcal D(\beta)=-\int_\beta^{\beta^*}\mathcal D'(s)ds$ 配 $\mathcal D(\beta^*)=\mathrm{gap}\ge0$（§2.1 无条件）给：若 $\mathcal D''\succeq0$ 且 $\mathcal D'(\beta^*)\le0$，则 $\mathcal D'(s)\le\mathcal D'(\beta^*)\le0$、$\mathcal D\ge0$ 于 $(1,\beta^*]$，即 $(U)$。这把 R2346-A 的「开放内容只在第一变分符号」换成二阶 Gram 符号；$\mathrm{Var}_q$ 是 $\mathrm{Hess}\log Z=\mathrm{Cov}\succeq0$ 的 $\mathbf 1^\top\cdot\mathbf 1$ 二次型，$\mathrm{Var}_B$ 是树参照的同一二次型，差为 loop-series 协方差修正（Schur 补形态 `GAP`）。
(v) Gram 迹平方余项（U-2 的显式证书）：对仿射权路 $M(s)=I+L_{w(s)}$、$R_s=M(s)^{-1}$，$\frac{d^2}{ds^2}\log\det M=-\mathrm{tr}(R_s\Delta L R_s\Delta L)\le0$，Taylor 积分余项 $\log\det M(1)=\log\det M(0)+f'(0)+\int_0^1(1-s)f''(s)ds$ 给 $\log\det$ 增量的显号平方积分上界。
门：`research/r2347/u_rooting_identity.py` 与 `decycling_results/finiten/r2347_u_rooting_identity.json`，sympy 1.14 符号零残差、mpmath dps $=50$、Fraction 精确枚举。A1 四式全真且 KL 数值残差 $\le5.4\times10^{-51}$；A2 恒等式残差 $0$、积分对撞 $0.130947457819180657$；A3 二阶系数 $c/2$ 对 $c/2$ 相消、三阶 $-\frac{c^2}{6}$、四阶 $\frac{c^3}{12}$；B1 符号望远镜 $K=1..14$ 加 $n=6$ 八边图（$N=[1,6,15,20,15,4,0]$、$K=5$、最大残差 $3.7\times10^{-51}$）；C 四图（$24/52/82/194$ 个森林）all-minors 行列式与 $\mathcal R_G(1)=\det(I+L_w)$ 逐项相等、税积分残差 $\le1.4\times10^{-50}$、Hermite–Hadamard 双侧与 $\partial_\alpha^2=\mathrm{Var}$ 全过；D Taylor 残差 $0$；E 四个有理点 Gram 迹残差 $0$、Taylor 残差 $1.2\times10^{-41}$、$f''\le0$。
适用条件与残余：(i) 只在 $\mu\ge1$；(iii) 为有限图精确恒等式，边集森林与 $(U)$ 的顶点集伪森林经 R404-A 只在 $\Theta(n)$ 尺度相容，跨模型转换未形式化；(iv) 是条件判据，$\mathcal D''\succeq0$ 未证且未做反例搜索。$(U)$ 剩余两缺口精确为 Bethe 层税相消 $\tilde F_B-F_B\equiv\sigma_B(\beta)$ 与 $\mathcal D''\succeq0$，二者可由 (iii) 的 Gram 对象在同一坐标上判定；P1a 未达成，$(L)$ 未动。
@@DIFF@@
"""

S00 = r"""### 0.0 当前前线（唯一状态块；每轮原位更新，不另设文件）

最新 R = R2347-A。P1a 未达成；$(U)$、$(L)$ 均未证；$\mathcal K$ 仍 `CONDITIONAL`。

R2347-A 的净增量：$(U)$ 侧退火率写成 $A(\kappa)=h(\kappa)-\kappa\Lambda^{ann}(c\kappa)+\frac{(c\kappa-1)^2}{2c}$，两个二阶显号量在 $\kappa_0=1/c$ 精确相消至三阶 $-\frac{c^2}{6}(\kappa-\frac1c)^3$；给出有限 $n$ 逐图望远镜 $\log(\mathbb E N_k/N_k)=\sum_{j<k}\log(\pi_j^{ann}/\pi_j)$；构造两侧共用的根化插值 $\mathcal R_G(\alpha)$，其 $\partial_\alpha^2\log\mathcal R_G=\mathrm{Var}_{\mu_\alpha}(S)\succeq0$ 把 $(U)$ 的编码税与 $(L)$ 的尺寸偏置门合为同一一维凸模；把 $(U)$ 的第一变分符号换成第二变分 Gram 判据 $\mathcal D''\succeq0$ 加 Taylor 积分余项，并给 $\log\det$ 的显式 Gram 迹平方余项。

结论：P1a 的全部剩余内容仍是 $(U)+(L)$，但 $(U)$ 的两个缺口现由同一 Gram 对象判定：Bethe 层税相消 $\tilde F_B-F_B\equiv\sigma_B(\beta)$ 与 $\mathcal D''=\frac1n(\mathrm{Var}_B-\mathrm{Var}_q)\succeq0$；$(L)$ 侧仍为 $\mathcal K=\{T_{\rm c}\succeq0\}$ 与独立入口 $\delta_{\rm H}\le C$。R2280-A 的八类形态是一个义务，不是八个独立义务。

下一步（§10.5 队首，R2347-A 后）：① 在单环与 theta 固定族上用精确有理算术判定 $\tilde F_B-F_B-\sigma_B$ 是否为恒等式（显式证书搜索）；② 用 loop-series 非回溯 resolvent 的带号迹级数给 $\mathcal D''\succeq0$ 的 Schur 补平方和证书；③ $(L)$ 侧交叉引理 $\mathrm{Cross}(U,e)\succeq0$ 与 $A_\Xi\succeq0$ 的标量闭式保留；④ GAP-2/GAP-4 技术前置降为背景；⑤ 把边集森林与顶点集伪森林的口径转换写成精确恒等式。

文档统计：唯一权威 `随机图去环数.md`；行数与字节数以文件系统实时统计为准，不在正文自指。维护纪律见 §12.10。
"""

QUEUE_NEW = ("当前队首（2026-11-07 轮末，R2347-A 后）：① $(U)$ 侧 Bethe 层税相消 "
             "$\\tilde F_B-F_B\\equiv\\sigma_B(\\beta)$ 的固定族精确有理证书（单环、theta、"
             "$K_4$；先写 $\\sigma_B=\\int_0^1\\mathbb E_{\\mu_\\alpha}[S]d\\alpha/n$ 的 "
             "BP 闭式再逐点对撞）；② $\\mathcal D''\\succeq0$ 的 Schur 补平方和证书，"
             "对象为 loop-series 非回溯 resolvent 的带号迹级数 $\\sum_k\\mathrm{tr}\\mathcal B^k/k$；"
             "③ 边集森林到顶点集伪森林的口径转换恒等式（R404-A 的 $\\Theta(n)$ 版精确化）；"
             "④ $(L)$ 侧 $\\mathrm{Cross}(U,e)=B(V_{U-e},V_{U/e})\\succeq0$ 与 "
             "$A_\\Xi\\succeq0$ 的标量闭式；⑤ $\\vert U\\vert=2$ 两项相消 "
             "$P(\\varnothing,\\{12\\})+P(\\{1\\},\\{2\\})\\succeq0$ 为唯一已知最小实例。")

KILL_NEW = ("补充判死（R2347-A）：禁止用单点 $\\alpha$ 空腔估计替代根化插值 "
            "$\\mathcal R_G(\\alpha)$ 的 $\\alpha$-积分（凸性给 "
            "$\\mathbb E_{\\mu_1}[S]-\\mathbb E_{\\mu_0}[S]="
            "\\int_0^1\\mathrm{Var}_{\\mu_\\alpha}(S)d\\alpha>0$，四图门每顶点 "
            "$0.0128$–$0.0165$，单点近似损失 $\\Theta(n)$）；禁止把 "
            "$\\Lambda^{ann}(\\mu)=\\mu-1-\\log\\mu$ 用到 $\\mu<1$（该域 $\\psi\\equiv0$、"
            "$\\Lambda^{ann}=0$，与 D-373 同类的有效域口径）；禁止把 "
            "$\\det(I+L_w)$ 当无根森林 $Z_G$ 使用（R1213-B/R2000-A 已判）。")

REVIEW_NEW = (r"""
R2347 弧审稿结论（顶刊审稿人）：恒等式 (i)(ii)(iii)(v) 是有限图精确陈述，门含独立引擎（sympy 符号、Fraction 全枚举、mpmath 五十位积分、all-minors 行列式对撞），属可发表增量；路线突破在于把 $(U)$ 的编码税与 $(L)$ 的尺寸偏置门合并为同一根化插值 $\mathcal R_G(\alpha)$，把「两侧同一常数」从数值观察升为恒等式。硬伤三条：其一，(iv) 的 $\mathcal D''\succeq0$ 未证且未做反例搜索，条件定理的假设强度与 $(U)$ 本身可比，存在循环风险；其二，(iii) 的 $\Theta(n)$ 税判断只在四张 $n\le6$ 小图上验，未给 $\mathrm{Var}_{\mu_\alpha}(S)\asymp n$ 的解析下界；其三，根化插值定义在边集森林上而 $(U)$ 定义在顶点集伪森林上，两者经 R404-A 只在 $\Theta(n)$ 尺度相容，跨模型口径转换未形式化。升档路径：先在单环族给出 $\tilde F_B-F_B\equiv\sigma_B$ 的精确有理证书，再给 $\mathrm{Var}_{\mu_\alpha}(S)\asymp n$ 的解析下界，最后把边—顶点模型转换写成精确恒等式；改进以通过本审查为准，不以门全绿为准。
""")


def main():
    with io.open(DOC, 'r', encoding='utf-8', newline='') as f:
        src = f.read()
    n0 = src.count('\n') + (0 if src.endswith('\n') else 1)
    b0 = len(src.encode('utf-8'))
    os.makedirs(os.path.dirname(BAK), exist_ok=True)
    shutil.copy2(DOC, BAK)

    # 1. replace the unique status block (from its header to the next header)
    a = src.index('### 0.0 当前前线（唯一状态块；每轮原位更新，不另设文件）')
    b = src.index('### 0.1 对象与目标')
    assert src.count('### 0.0 当前前线（唯一状态块；每轮原位更新，不另设文件）') == 1
    src = src[:a] + S00 + '\n' + src[b:]

    # 2. insert the R block immediately before section 2.5
    anchor = '### 2.5 三枚障碍与同源核'
    assert src.count(anchor) == 1
    src = src.replace(anchor, R_BLOCK.strip('\n') + '\n\n' + anchor, 1)

    # 3. append one KILL line before section 10.3
    a3 = '### 10.3 缺口总表（GAP）'
    assert src.count(a3) == 1
    src = src.replace(a3, KILL_NEW + '\n\n' + a3, 1)

    # 4. replace the queue-head line in place
    lines = src.split('\n')
    hits = [i for i, ln in enumerate(lines)
            if ln.startswith('当前队首（2026-11-07 轮末，R2346-A 后）')]
    assert len(hits) == 1, hits
    lines[hits[0]] = QUEUE_NEW
    src = '\n'.join(lines)

    # 5. append review increment before section 12
    a5 = '## 12 当前状态、依赖地图与下一步'
    assert src.count(a5) == 1
    src = src.replace(a5, REVIEW_NEW.strip('\n') + '\n\n' + a5, 1)

    # 6. compute and inject the diff
    n1 = src.count('\n') + (0 if src.endswith('\n') else 1)
    # the diff token replaces the placeholder; measure the post-injection size
    trial = '(Δ行 %+d, ΔB %+d)' % (n1 - n0, 0)
    b1 = (len(src.encode('utf-8')) - len('@@DIFF@@') +
          len(trial.encode('utf-8')))
    diff = '(Δ行 %+d, ΔB %+d)' % (n1 - n0, b1 - b0)
    assert src.count('@@DIFF@@') == 1
    src = src.replace('@@DIFF@@', diff, 1)

    with io.open(DOC, 'w', encoding='utf-8', newline='') as f:
        f.write(src)

    # 7. four checks
    with io.open(DOC, 'r', encoding='utf-8', newline='') as f:
        chk = f.read()
    assert chk.count('R2347-A') >= 2
    assert chk.count('@@DIFF@@') == 0
    assert '\r' not in chk and '\t' not in chk
    assert all(ln.count('$') % 2 == 0 for ln in chk.split('\n'))
    n2 = chk.count('\n') + (0 if chk.endswith('\n') else 1)
    b2 = len(chk.encode('utf-8'))
    print('diff', diff, 'lines', n0, '->', n2, 'bytes', b0, '->', b2)
    print('R2347-A occurrences', chk.count('R2347-A'),
          'pipes', chk.count('|'),
          'dollar_parity_ok', all(ln.count('$') % 2 == 0
                                  for ln in chk.split('\n')))


if __name__ == '__main__':
    main()
