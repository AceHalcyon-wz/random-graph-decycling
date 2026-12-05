# -*- coding: utf-8 -*-
"""Atomic document update for round R2383."""
import io
import shutil

DOC = r'd:/Users/15272/Desktop/AI4MATH/随机图去环数.md'
BACK = r'd:/Users/15272/Desktop/AI4MATH/logs/backups/decycling_2026-11-08_r2383.md'

A_RBLOCK = '### 2.5 三枚障碍与同源核'
A_001 = '### 0.1 对象与目标'
A_STATUS = '最新 R = R2382-A。P1a 未达成'
A_QHEAD = '当前队首（R2382-A 后）'
A_12 = '## 12 当前状态、依赖地图与下一步'

RBLOCK = r'''**R2383-A（含 $uw$ 森林的类分类、收缩全数闭式与外对边导数的显号证书；全部 `PROVED`）**：
(i) 类分类（新，`PROVED`）：设 $F$ 为含 $uw$ 的森林。删去 $uw$ 后 $u\nsim w$（否则与 $uw$ 成环），且 $v$ 至多与 $u,w$ 之一连通（否则亦成环），故 $F\setminus\{uw\}$ 的类只能是 $n,a,b$。反之，任给 $G-uw$ 中 $u\nsim w$ 的森林（即 $n,a,b$ 三类之并）加边 $uw$ 均得森林。故
$$Z_{\ni uw}(G)=t\,(Z_n+Z_a+Z_b),\qquad Z(G/uw)=Z_n+Z_a+Z_b.$$
(ii) 外对边导数证书（新，`PROVED`）：代入 R2382-A 的闭式并用 $Z_A=Z_n+Z_b+Z_c$、$Z_B=Z_n+Z_a+Z_c$，
$$\partial_{uw}\Phi=Z_1(G-uw)\,\big[(Z_n+Z_b+Z_c)+(Z_n+Z_a+Z_c)-(Z_n+Z_a+Z_b)\big]=Z_1(G-uw)\,\big(Z_n+2Z_c\big)\succeq_{\rm coeff}0.$$
故 R2382-A 的单图目标 $t(Z_A+Z_B)\ge Z_{\ni uw}$ 在此被证且余量显式为正（$Z_n+2Z_c$）。
(iii) 结论（`PROVED`）：$\Phi$ 对三元组内部三条边的依赖完全查明——$\partial_{uv}\Phi=\partial_{vw}\Phi=0$（R2381-A），$\partial_{uw}\Phi=Z_1(G-uw)(Z_n+2Z_c)$。于是
$$\Phi'=\partial_{uw}\Phi+\sum_{e\ \text{非终端}}\partial_e\Phi,$$
且首项已显式非负；$\Phi'$ 的全部未解内容只剩非终端边诸项。若三元组内部无边，则 $\Phi'$ 完全由非终端边承担。
(iv) 门（`COMPUTATIONALLY_VERIFIED`）：$n=5$ 族（不含 $uv$、含 $uw$）$218$ 例上 $\partial_{uw}\Phi$ 与 $Z_1(G-uw)(Z_n+2Z_c)$ 逐项零失配；$K_3$ 给 $(1)(1+2t)=1+2t$、$K_4$ 给 $(1+3t)(1+5t+8t^2)$，与 R2382-A 记录一致。
适用条件与残余：(i) 依赖 $uw\in E$ 且 $G$ 为简单图；(ii)(iii) 对一切 $t>0$ 成立。非终端边 $\partial_e\Phi$ 仍 `GAP`（R2331-A 的单边基例机器是现成工具）。$\mathcal K$ 仍 `CONDITIONAL`，P1a 未达成。
门：`research/r2369/per_edge_gap.py`（逐边导数）＋ `u_gram_psd.class_polys`（类多項式）；$218$ 例逐项比较、$K_3/K_4$ 手算对照。
(Δ行 +{DL}, ΔB +{DB})
'''

STATUS = r'''最新 R = R2383-A。P1a 未达成；$(U)$、$(L)$ 均未证；$\mathcal K$ 仍 `CONDITIONAL`。

R2383-A：含 $uw$ 森林按 $F\setminus\{uw\}$ 的类只能是 $n,a,b$，故 $Z_{\ni uw}=t(Z_n+Z_a+Z_b)$、$Z(G/uw)=Z_n+Z_a+Z_b$（收缩全数新闭式）；代入 R2382-A 得显号证书 $\partial_{uw}\Phi=Z_1(G-uw)(Z_n+2Z_c)\succeq0$。于是 $\Phi'$ 的终端内部部分全部闭合（两项恒零、一项显式非负），全部未解内容只剩非终端边诸项。

路线状态：$\mathcal T$ 载体、$p_ap_b\ge p_n$、无条件+FKG、per-edge 归纳、Gram 骨架均判死；现存正面资产：中位边恒零、外对边显号证书（本 R）、非终端边待决、R2377-A 两条单面不等式、R2374-A 常数 $2$。

下一步（§10.5 队首）：① 非终端边 $\partial_e\Phi$（接 R2331-A 单边基例机器，四端耦合形）；② 稳定 BP 不动点存在性下重建 P 扇率级参照；③ 3-连通 R 结点 $\mathrm{LS}_R$ 显号证书。

文档统计：唯一权威 `随机图去环数.md`；行数与字节数以文件系统实时统计为准，不在正文自指。维护纪律见 §12.10。

'''

QHEAD = r'''当前队首（R2383-A 后）：① 非终端边 $\partial_e\Phi$ 的显号证书（唯一剩余项；须处理四端耦合，接口为 R2331-A 的单边基例机器与 R2341-A 的 $Q$-形式）；分层做法：先对"单条非终端边"给出 $Z_A\partial_eZ_B+Z_A?...$ 的显式非负形，再加边时用 R2341-A 的复合律；② 在稳定 BP 不动点存在性下重建 P 扇率级参照，并以恒等式而非估计判 $\tilde F_B-F_B\equiv\sigma_B(\beta)$；③ 于正确 BP-Bethe 口径在 3-连通 R 结点给 $\mathrm{LS}_R$ 显号证书（R1725-E）。三元组内部三条边已全部闭合，不再作为目标。'''

REVIEW = r'''R2383 弧审稿结论（顶刊审稿人）：类分类正确、收缩闭式正确、显号证书成立。通过部分：$F\setminus\{uw\}$ 的类只能是 $n,a,b$ 是纯组合事实（两条"否则成环"），由此一步得到 $Z(G/uw)$ 的闭式与 $\partial_{uw}\Phi=Z_1(G-uw)(Z_n+2Z_c)\succeq_{\rm coeff}0$——这是 $\mathcal K$ 侧第一个"显式非负和"形式的逐边项，且它同时证掉了 R2382-A 的单图目标。硬伤两条：其一，证书是 \emph{系数级} 的（$Z_n,2Z_c$ 都是非负多項式），但因 $Z_1(G-uw)$ 与它们相乘，结论只在 $t>0$ 的取值与逐系数非负两侧都成立，作者须声明这是在"同一张 $t$ 的系数环"内，不可跨权推广；其二，(iii) 的 $\Phi'$ 分解只对"三元组内部三条边存在"的情形写明，若缺边需逐案重列（$uv$ 缺时 $\partial_{uv}$ 项消失，但 $A/B$ 的定义不变）。升档路径：把非终端边 $\partial_e\Phi$ 写成 $Z_A,A_e$ 型的对偶项——按 R2331-A 的做法先做"单条非终端边、其余终端边"的基例显号证书，再用 R2341-A 的 $Q$-复合律并入；若基例证书为 $\sum\vert\cdot\vert^2$ 形，则整个 $\Phi'\ge0$ 与 $\Phi\ge0$ 同时可得。
'''
def build(s, dl, db):
    rblock = RBLOCK.replace('{DL}', str(dl)).replace('{DB}', str(db))
    i = s.index(A_RBLOCK)
    s = s[:i] + rblock + '\n' + s[i:]
    j = s.index(A_STATUS)
    k = s.index(A_001, j)
    s = s[:j] + STATUS + s[k:]
    j = s.index(A_QHEAD)
    k = s.index('\n', j)
    s = s[:j] + QHEAD + s[k:]
    j = s.index(A_12)
    s = s[:j] + REVIEW + '\n' + s[j:]
    return s

def main():
    raw = io.open(DOC, encoding='utf-8', newline='').read()
    old_lines = raw.count('\n')
    old_bytes = len(raw.encode('utf-8'))
    shutil.copy2(DOC, BACK)
    dl, db = 0, 0
    for _ in range(10):
        cand = build(raw, dl, db)
        ndl = cand.count('\n') - old_lines
        ndb = len(cand.encode('utf-8')) - old_bytes
        if (ndl, ndb) == (dl, db):
            break
        dl, db = ndl, ndb
    final = build(raw, dl, db)
    assert final.count('### 2.5 三枚障碍与同源核') == 1
    assert final.count('R2383-A') >= 3
    assert final.count('|') == raw.count('|')
    assert '\r' not in final and '\t' not in final
    for ln in (STATUS + QHEAD + REVIEW).split('\n'):
        assert ln.count('$') % 2 == 0, ln[:50]
    with io.open(DOC, 'w', encoding='utf-8', newline='\n') as fh:
        fh.write(final)
    print('OK lines', final.count('\n'), 'bytes', len(final.encode('utf-8')),
          'delta', final.count('\n') - old_lines, len(final.encode('utf-8')) - old_bytes)

if __name__ == '__main__':
    main()
