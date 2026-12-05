# -*- coding: utf-8 -*-
"""Atomic document update for round R2369 (AGENT.md section 0.2 five steps).

Only touches: append one R block before '### 2.5'; in-place replace the unique
status block section 0.0; rewrite the queue head paragraph in section 10.5;
append one KILL entry before '### 10.3'; append one erratum before '### 11.3';
append one review paragraph before '## 12'.
"""
import io
import os
import shutil

DOC = r'd:/Users/15272/Desktop/AI4MATH/随机图去环数.md'
BACK = r'd:/Users/15272/Desktop/AI4MATH/logs/backups/decycling_2026-11-08_r2369.md'

A_RBLOCK = '### 2.5 三枚障碍与同源核'
A_001 = '### 0.1 对象与目标'
A_STATUS = '最新 R = R2368-A。P1a 未达成'
A_QHEAD = '当前队首（2026-11-08 轮末，R2368-A 后）'
A_102 = '### 10.3 缺口总表（GAP）'
A_113 = '### 11.3 口径与实现踩坑（D 表精简）'
A_12 = '## 12 当前状态、依赖地图与下一步'

RBLOCK = r'''**R2369-A（$\mathcal T$ 的行列式坍缩定理、两笔口径税的精确可加性、双分次接口路线与矩阵承载的两条 no-go；恒等式与税账本 `PROVED`，矩阵承载 `FALSE`-候选）**：
探针头：$\mathcal G$ = 队首④ 的双分次接口（§0.0）；对象 = $\mathcal T_G(u,y)=\sum_Fu^{\vert F\vert}y^{c(F)}\prod_C\vert C\vert$（$c$ 取 R2367-A(i) 明定的"含孤立点分量"口径）；量词 = 每图、每 $u>0$、每 $y>0$；定义域 = 全部简单图与多重图（平行边在森林中至多取一）；状态由 `GAP` 升为 `PROVED`。$\mathcal P_1$ = 口径税与根化税的组合律（第二者为率级对象 $\sigma_G(u)$），$\mathcal P_2$ = 队首④ 路线判决；二者由同一行列式对象实例化，不沿用 $\mathcal K$ 与 $\delta_{\rm H}$ 配对。
(i) 行列式坍缩（新，`PROVED`）：$\mathcal T_G(u,y)=\det(yI+uL_G)=y^{n}\det\big(I+\tfrac uyL_G\big)$。故 $\mathcal T$ 只是单参数族 $\{\det(I+rL_G)\}_{r>0}$ 在 $r=u/y$ 的取值乘 $y^n$；$c(F)=n-\vert F\vert$ 使 $y$-分次在该口径下退化。
(ii) 与旧结论的冲突与裁决（`PROVED`-反例）：R2366-A(iii) 的「$K_3$ 给 $\mathcal T=1+6uy+9u^2y$」属"$c$ 只计被覆盖分量"的另一口径；本定义下 $\mathcal T_{K_3}=y^3+6uy^2+9u^2y$ 且 $\deg_u+\deg_y\equiv n=3$，故其「$\mathcal T$ 在 $u,y$ 齐次线性行列式族内不可约、正确对象是 $(\deg_u,\deg_y)$ 双分次多项式而非任何 $2\times2$ 矩阵」作废。R2367-A(iv) 的 C2 判别性 control 连带作废（其"行列式口径"$y^{n-\vert F\vert}$ 就是本定义）。R2368-A(ii) 的闭式 $y(Nu+y)((N+2)u+y)(2u+y)^{N-1}$ 恰属 $\mathcal T^{\rm all}$（$N=1,2,3,4$ 与 $\Theta_4$ 逐项命中），非被覆盖口径。
(iii) 税账本可加性（新，`PROVED`）：令 $\Lambda(\alpha,r)=\frac1n\log\mathcal R^{(\alpha)}_G(r)$，$\mathcal R^{(1)}=\det(I+rL_G)$、$\mathcal R^{(0)}=Z_G(r)$。则精确 telescope
$$\log u+\Lambda(1,1)-\Lambda(0,u)=\big[\log u+\Lambda(1,1)-\Lambda(1,u)\big]+\big[\Lambda(1,u)-\Lambda(0,u)\big],$$
右端第一项为口径税，严格等于 $\log u+\frac1n\sum_j\log\frac{1+\lambda_j}{1+u\lambda_j}$（$\lambda_j$ 为 $L_G$ 全部特征值，含必有的 $0$）；第二项为根化税，$\Lambda(1,u)-\Lambda(0,u)=\frac1n\log\frac{\det(I+uL_G)}{Z_G(u)}=\frac1n\int_0^1\mathbb E_{\mu_\alpha^{(u)}}[S]d\alpha$（R2347-A(iii)）。故交叉项恒 $0$，"三笔独立税"框架作废：两笔是同一二维曲面 $\Lambda(\alpha,r)$ 的两条坐标增量；第三笔 $\rho_{\rm ind}$（诱导对边子集）不在该曲面上，不共享参数。
(iv) 块尺寸族税常数通式（新，`PROVED`）：任一 2-和块 $B$ 的口径税为 $\log u+\frac1{n_B}\big[\log\det(I+L_B)-\log\det(I+uL_B)\big]$，只用 $L_B$ 的谱；$\Theta_N$ 上 $\frac1n\log\frac{\mathcal T(u,u)}{\mathcal T(u,1)}\to\log\frac{3u}{1+2u}$（$n=N+2$），与 R2368-A(iv) 的 $\log\frac32$ 相容；$K_4$ 给 $\log u+\frac14\log\frac{125}{(1+4u)^3}$。逐族计算（$P_k$、$K_4$ 型 R 结点）因此不再需要。
(v) 接口路线的形式化 no-go（`PROVED`-判决）：$\mathcal T$-数据是 $L_G$ 的谱函数；存在 $6$ 顶点 $7$ 边的图对 $\{(0,2),(1,2),(1,3),(1,4),(2,5),(3,5),(4,5)\}$ 与 $\{(0,2),(0,5),(1,3),(1,4),(2,3),(3,4),(3,5)\}$，其 $\det(rI+L)$ 同为 $r^6+14r^5+73r^4+176r^3+192r^2+72r$，而 $Z_G(t)$ 相差 $2t^4+t^3$。故任何仅为谱函数的论证都不能判定无根森林 GF；又 $\alpha=1$ 侧两点负相关免费（R1721-B 的 $\log\det$ 凹性），$\alpha=1\to0$ 无行列式且无单调桥（R1721-C/E）。故队首④ 作为 $\mathcal K$ 或 $(L)$ 的证明路线关闭。
(vi) 矩阵承载 no-go（`FALSE`-候选）：$U$-展开纤维矩阵 $\tilde M_{ST}=\tfrac12[B(v_S,v_T)+B(v_T,v_S)]$ 在 $\vert U\vert=2$（$P_3$ 型，$n=6$）上非 PSD：$t=1$ 的三阶顺序主子式 $-93\,312<0$，有理见证 $w=(6/1379,-687/1004,272/373)$ 给 $w^{\top}\tilde Mw=-10\,388\,872\,022\,342\,127/4\,762\,396\,984\,805\,054$；$\vert U\vert=1$ 时 PSD 成立，与 R2331-A(iii) 的单边基例 `PROVED` 相容。故 Gram/PSD 载体不能作为交叉引理的证明路线。
适用条件与残余：(i)(iii)(iv) 是对一切图与一切 $u,y>0$ 的精确恒等式，无松弛；(ii) 只裁决口径，不否证被覆盖口径对象自身的任何已验读数——$\mathcal T^{\rm cov}$ 的 $\Theta_N$ 无闭式（$\Theta_1$ 给 $1+4uy+3u^2y$），不得与 $\mathcal T^{\rm all}$ 混用。(v) 依赖 R1721-B/C/E 的已证内容与上述精确谱对撞，不依赖猜想；它关闭的是"以 $\mathcal T$ 为载体的 $(L)/\mathcal K$ 证明路线"，不关闭谱数据在别处的用途（谱与非谱数据联合使用的论证未被排除）。(vi) 只否证 PSD 承载，不否证交叉引理。$\mathcal K$ 仍 `CONDITIONAL`，$(U)$、$(L)$ 未动，P1a 未达成。
门：`research/r2369/gates_r2369.py`、`research/r2369/u_gram_psd.py`、`research/r2369/tau_convention_gate.py` 与 `decycling_results/finiten/r2369_tau_identity_tax_psd.json`；sympy 1.14 符号残差 $0$（$7$ 具名图含一条平行边、另 $24$ 张随机图 $n\le8$、$m\le13$）；判别性 control 拒绝 $\det(uI+yL)$（$K_3$ 残差 $-u^3+3u^2y-3uy^2+y^3$）、拒绝 $\det(yI+uA_G)$（残差 $-2u^3+12u^2y+6uy^2$）、拒绝被覆盖口径闭式；税账本在 $K_3,P_4,C_4,K_4,\theta_{222},\Theta_4$ 与一多重图上 $\mathrm e^{\text{残差}}-1=0$；Fraction 精确主子式判定与显式有理见证；谱对撞为精确整系数多项式比较。
(Δ行 +{DL}, ΔB +{DB})
{TAIL}'''

STATUS = r'''最新 R = R2369-A。P1a 未达成；$(U)$、$(L)$ 均未证；$\mathcal K$ 仍 `CONDITIONAL`。

R2369-A：$\mathcal T_G(u,y)=\det(yI+uL_G)$（$c$ 含孤立点分量），队首④ 的双分次接口坍缩为单参数行列式族；R2366-A(iii) 的不可约断言与 $K_3$ 值、R2367-A(iv) 的 C2 control 一并作废；R2368-A(ii) 闭式属 $\mathcal T^{\rm all}$。

两笔税（口径、根化）是同一曲面 $\Lambda(\alpha,r)$ 的两条坐标增量，严格可加、交叉项 $0$；块税通式 $\log u+\frac1{n_B}\big[\log\det(I+L_B)-\log\det(I+uL_B)\big]$，逐族计算不再需要。

路线判决：$\mathcal T$ 数据是谱函数而谱不决定 $Z_G(t)$（$6$ 顶点显式对撞差 $2t^4+t^3$），且 $\alpha=1\to0$ 无行列式、无单调桥（R1721-B/C/E），故队首④ 关闭；$U$-展开 Gram/PSD 承载被 $\vert U\vert=2$ 的显式负见证否证。

下一步（§10.5 队首）：① 交叉引理 $\mathrm{Cross}(U,e)\succeq0$／$\mathcal K$ 任一形态的证明思想级推进；② 稳定 BP 不动点存在性下重建 P 扇率级参照并判 $\tilde F_B-F_B\equiv\sigma_B(\beta)$；③ 正确 BP-Bethe 口径下 3-连通 R 结点的 $\mathrm{LS}_R$ 显号证书；④ 主矩阵非局部 $2$-jet 扰动；⑤ ER 2-核上 $\sigma_G(u)=\frac1n[\log\det(I+uL)-\log Z_G(u)]$ 的率级定标。

文档统计：唯一权威 `随机图去环数.md`；行数与字节数以文件系统实时统计为准，不在正文自指。维护纪律见 §12.10。

'''

QHEAD = r'''当前队首（R2369-A 后）：① 交叉引理 $\mathrm{Cross}(U,e)\succeq0$（$\iff\mathcal K$）的证明思想级推进，禁止再用 $\mathcal T$ 为载体的口径税路线（R2369-A(v) 已关闭）；② 在稳定 BP 不动点存在性下重建 P 扇率级参照，并以恒等式而非估计判 $\tilde F_B-F_B\equiv\sigma_B(\beta)$；③ 于正确 BP-Bethe 口径在 3-连通 R 结点给 $\mathrm{LS}_R$ 显号证书（R1725-E）；④ 主矩阵非局部 $2$-jet 扰动（并行诊断）；⑤ ER 2-核上 $\alpha=0\leftrightarrow1$ 的精确距离 $\sigma_G(u)=\frac1n[\log\det(I+uL)-\log Z_G(u)]$ 的率级定标（R2369-A(iii) 税账本的读数）。R2369-A 取代原 ① 与 ④：三笔税被可加性定理取代，双分次接口被坍缩恒等式与路线判决取代；原 ②③⑤ 不变，原 ⑤ 主矩阵诊断保留为 ④。'''

KILL = r'''补充判死（R2369-A）：禁止把 $\mathcal T_G(u,y)=\sum_Fu^{\vert F\vert}y^{c(F)}\prod_C\vert C\vert$（$c$ 含孤立点分量）当作 $\mathcal K$ 或 $(L)$ 的证明载体——它是 $\det(yI+uL_G)$，属 $\alpha=1$ 尺寸偏置族，该族上两点负相关免费（R1721-B），且 $\alpha=1\to0$ 无行列式、无单调桥（R1721-C/E）；谱不决定 $Z_G(t)$ 有 $6$ 顶点精确对撞（差 $2t^4+t^3$）。禁止混用被覆盖口径 $\mathcal T^{\rm cov}$ 与 $\mathcal T^{\rm all}$（R2366-A(iii) 的 $K_3$ 值与 R2368-A(ii) 的 $\Theta_N$ 闭式分属两者）。禁止用 $U$-展开纤维矩阵 $\tilde M_{ST}=\frac12[B(v_S,v_T)+B(v_T,v_S)]$ 的 PSD／Gram 性证明交叉引理（$\vert U\vert=2$ 三阶主子式 $-93\,312<0$，有理见证 $w^{\top}\tilde Mw=-10\,388\,872\,022\,342\,127/4\,762\,396\,984\,805\,054$）。

'''

ERRATA = r'''勘误（R2369-A）：R2366-A(iii) 的「$K_3$ 给 $\mathcal T=1+6uy+9u^2y$」与由其得出的「$\mathcal T$ 在 $u,y$ 齐次线性行列式族内不可约、队首④ 的正确对象是 $(\deg_u,\deg_y)$ 双分次多项式而非任何 $2\times2$ 矩阵」作废：该值属 $c$ 只计被覆盖分量的口径；R2367-A(i) 明定的口径（$c$ 含孤立点分量）下 $\mathcal T_{K_3}=y^3+6uy^2+9u^2y$，且 $\mathcal T_G(u,y)=\det(yI+uL_G)$。连带撤回 R2367-A(iv) 的 C2 判别性 control（其所称「行列式口径 $y^{n-\vert F\vert}$」即本定义下的 $\mathcal T$ 本身），以及 §11.6 中 R2366/R2367 弧对「双分次不可约」的肯定。R2368-A(ii) 的 $\Theta_N$ 闭式与 (iv) 的 $\log\frac32$ 属 $\mathcal T^{\rm all}$，在 R2367-A(i) 口径下有效，但须显式声明口径；被覆盖口径 $\mathcal T^{\rm cov}$ 无对应闭式（$\Theta_1$ 给 $1+4uy+3u^2y$）。撤回范围只限口径与上述两条推断，$L_G$ 谱的其余用途不受影响。

'''

REVIEW = r'''R2369 弧审稿结论（顶刊审稿人，分项判定）：恒等式与税账本通过、路线判决成立、矩阵承载 no-go 成立。通过部分：$\mathcal T_G(u,y)=\det(yI+uL_G)$ 由 all-minors 矩阵—森林恒等式取 $x_v\equiv y$ 一行得出，却同时给出三件事——两笔口径税的精确可加性（telescoping，交叉项恒 $0$）、块尺寸族税常数化为 $\log u+\frac1{n_B}\sum_j\log\frac{1+\lambda_j}{1+u\lambda_j}$、以及用精确谱对撞（$r^6+14r^5+73r^4+176r^3+192r^2+72r$ 对应 $Z$ 差 $2t^4+t^3$）证明 $\mathcal T$ 数据不能承载无根森林 GF 的判定。三者均为可独立复核的精确陈述，并一次消解 R2366-A/R2367-A/R2368-A 三弧的队首（接口重定标）。硬伤三条：其一，口径裁决与 R2366-A(iii) 的 $K_3$ 值正面冲突，须再核一次 `r2368` 脚本的 $K_3$ 读数，否则读者无法判断是定义错还是实现错；其二，(v) 只证明「以 $\mathcal T$ 为唯一载体的证明不可能」，不能排除谱数据与非谱数据联合使用的论证，不得写成「$(L)$ 的谱路线全部关闭」；其三，本弧对 $\mathcal K$ 与 $(U)$ 无任何不等式增量，其价值是把一条错误方向清出关键路径。升档路径：把 $\sigma_G(u)$ 在 ER 2-核上的率级定标做出来（这是 $\alpha=0\leftrightarrow1$ 的精确距离，属 $(U)$ 侧 F24 的编码税读数），并把交叉引理改到不含 $\mathcal T$ 的坐标（直接在 $(R,B)$ 有序森林对上）。改进以通过率级部分审查为准，不以恒等式成立与门全绿为准。

'''


def build(s, dl, db):
    rblock = RBLOCK.replace('{DL}', str(dl)).replace('{DB}', str(db)).replace('{TAIL}', '')
    # 1. append R block before section 2.5
    i = s.index(A_RBLOCK)
    s = s[:i] + rblock + '\n' + s[i:]
    # 2. replace status block 0.0
    j = s.index(A_STATUS)
    k = s.index(A_001, j)
    s = s[:j] + STATUS + s[k:]
    # 3. queue head paragraph
    j = s.index(A_QHEAD)
    k = s.index('\n', j)
    s = s[:j] + QHEAD + s[k:]
    # 4. KILL entry
    j = s.index(A_102)
    s = s[:j] + KILL + s[j:]
    # 5. errata
    j = s.index(A_113)
    s = s[:j] + ERRATA + s[j:]
    # 6. review
    j = s.index(A_12)
    s = s[:j] + REVIEW + s[j:]
    return s


def main():
    raw = io.open(DOC, encoding='utf-8', newline='').read()
    old_lines = raw.count('\n')
    old_bytes = len(raw.encode('utf-8'))
    shutil.copy2(DOC, BACK)

    new = build(raw, 0, 0)
    new_dl = new.count('\n') - old_lines
    new_db = len(new.encode('utf-8')) - old_bytes
    for _ in range(8):
        cand = build(raw, new_dl, new_db)
        dl = cand.count('\n') - old_lines
        db = len(cand.encode('utf-8')) - old_bytes
        if (dl, db) == (new_dl, new_db):
            break
        new_dl, new_db = dl, db
    final = build(raw, new_dl, new_db)

    # integrity checks before writing
    assert final.count('### 0.0 当前前线') == 1
    assert final.count('### 2.5 三枚障碍与同源核') == 1
    assert final.count('R2369-A') >= 4
    assert final.count('|') == raw.count('|'), 'pipe count changed'
    assert '\r' not in final
    assert '\t' not in final
    for ln in final.split('\n'):
        if ln.startswith('**R2369-A'):
            continue
    # dollar parity per new physical line
    for ln in (STATUS + QHEAD + KILL + ERRATA + REVIEW).split('\n'):
        assert ln.count('$') % 2 == 0, 'dollar parity broken: ' + ln[:40]

    with io.open(DOC, 'w', encoding='utf-8', newline='\n') as fh:
        fh.write(final)

    out_lines = final.count('\n')
    out_bytes = len(final.encode('utf-8'))
    print('OK')
    print('old lines/bytes', old_lines, old_bytes)
    print('new lines/bytes', out_lines, out_bytes)
    print('delta lines/bytes', out_lines - old_lines, out_bytes - old_bytes)
    print('embedded delta', new_dl, new_db)
    print('pipes', final.count('|'), 'CR', final.count('\r'), 'tabs', final.count('\t'))


if __name__ == '__main__':
    main()
