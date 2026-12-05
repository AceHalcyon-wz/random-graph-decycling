# -*- coding: utf-8 -*-
"""Atomic document update for round R2370."""
import io
import shutil

DOC = r'd:/Users/15272/Desktop/AI4MATH/随机图去环数.md'
BACK = r'd:/Users/15272/Desktop/AI4MATH/logs/backups/decycling_2026-11-08_r2370.md'

A_RBLOCK = '### 2.5 三枚障碍与同源核'
A_001 = '### 0.1 对象与目标'
A_STATUS = '最新 R = R2369-A。P1a 未达成'
A_QHEAD = '当前队首（R2369-A 后）'
A_12 = '## 12 当前状态、依赖地图与下一步'

RBLOCK = r'''**R2370-A（两副本并相容注入与 Kahn 间隙的精确分解；恒等式与 $t\ge1$ 注入 `PROVED`，系数级证据 `COMPUTATIONALLY_VERIFIED`，残余 `GAP`）**：
(i) 定义与恒等式（新，`PROVED`）：记 $Z_1=\{F\in\mathcal F:\mathrm{cl}(F)=n\}$、$A=\{F\in\mathcal F:u\nsim_Fv\}$、$B=\{F\in\mathcal F:v\nsim_Fw\}$，按"并集成林"分类有序对，得
$$Z_1Z=C+R,\qquad C=\sum_{F\in Z_1}\ \sum_{G\in\mathcal F:\ F\cup G\in\mathcal F}t^{\vert F\vert+\vert G\vert},\qquad R=\sum_{F\in Z_1}\ \sum_{G\in\mathcal F:\ F\cup G\notin\mathcal F}t^{\vert F\vert+\vert G\vert}.$$
故 Kahn 间隙有精确分解 $Z_AZ_B-Z_1Z=(Z_AZ_B-C)-R$，等价地 $\mathcal K\iff R\le Z_AZ_B-C$。这把 $\mathcal K$ 写成"相容松弛减环化残余"，不再写成两个同号量之差。
(ii) 注入引理（新，`PROVED`，$t\ge1$）：$(F,G)\mapsto(F\cup G,\ F)$ 在相容域 $F\cup G\in\mathcal F$ 上是单射（逆为 $F=F_2$、$G=F_1\setminus F_2$），像集满足 $F\cup G\in B$（因 $F\cup G\supseteq F$ 且 $F$ 分离 $v,w$）与 $F\in A$（$F$ 分离 $u,v$），像权 $t^{\vert F_1\vert+\vert F_2\vert}=t^{2\vert F\vert+\vert G\vert}=t^{\vert F\vert}\cdot t^{\vert F\vert+\vert G\vert}$。故 $t\ge1$ 时 $C\le Z_AZ_B$，且 $t\ge1$ 时 $\mathcal K\iff$ 相容松弛 $\ge R$。
(iii) 系数级证据（`COMPUTATIONALLY_VERIFIED`，$157$ 例：$4$ 顶点全部 $m\le6$ 图、$n=5,6,7$ 随机稀疏 $m\le8$，终端 $0,1,2$）：$Z_1Z=C+R$ 零失配；$Z_AZ_B-C\ge_{\rm coeff}0$ 零失配（其中 $35$ 例恒 $0$，含 $P_4$）；间隙 $=Z_AZ_B-C-R$ 零失配且逐系数非负零反例。$t<1$ 的系数级成立目前只有证据、无证明。
(iv) 残余刻画（新瓶颈）：$t=1$ 上 $R/C$ 的样本区间为 $[0,\,0.789]$；故本分解单独不足以闭合 $\mathcal K$，唯一未建构件是 $R$ 到相容松弛的注入，其障碍精确为"$G$ 的边在 $F$ 上造成环"，即森林相容性，不是计数抵消。
(v) 路线 no-go（`FALSE`-候选）：偏置区 $\{p_e>p_c\}$ 上的充分条件 $p_ap_b\ge p_n$ 在 $5084$ 个实例上命中 $0$ 次；显式见证 $E=\{(0,1),(0,2)\}$、$t=1$ 给 $p_ap_b=1/16$、$p_n=1/4$、$T_c/Z^2=0$。故该充分条件不能作为 $\mathcal K$ 的路线。
(vi) 恒等式读法（`PROVED`）：$T_c/Z^2=p_c-\mathrm{Cov}(\mathbf 1_{u\nsim v},\mathbf 1_{v\nsim w})$，即 $\mathcal K\iff$ 两个减事件的正相关不超过 $p_c=\Pr[u\sim w,\ v\ \text{分离}]$；与 R1827-A 的连通事件正相关相容（彼为增事件，此为减事件）。
适用条件与残余：(i)(vi) 对一切图与一切 $t>0$ 成立；(ii) 只在 $t\ge1$，$t<1$ 需把像权因子 $t^{\vert F\vert}$ 换成别的补偿，未建；(iii) 覆盖 $n\le7$、$m\le8$、终端固定 $0,1,2$；(iv) 的 $R/C$ 是诊断量，不入证明链。$\mathcal K$ 仍 `CONDITIONAL`，$(U)$ 未动，P1a 未达成。
门：`research/r2369/two_copy_decomp.py` 与 `decycling_results/finiten/r2370_two_copy_injection.json`；三项均为整系数多项式逐系数比较；注入为构造性单射并逐项核对像集类条件；判别性 control：$P_4$ 间隙恒 $0$，$K_3$ 间隙 $t+t^2\ne0$。
(Δ行 +{DL}, ΔB +{DB})
'''

STATUS = r'''最新 R = R2370-A。P1a 未达成；$(U)$、$(L)$ 均未证；$\mathcal K$ 仍 `CONDITIONAL`。

R2370-A：Kahn 间隙的精确分解 $Z_AZ_B-Z_1Z=(Z_AZ_B-C)-R$（$C$ 为并集成林的相容质量、$R$ 为环化残余），故 $\mathcal K\iff R\le Z_AZ_B-C$；注入引理 $(F,G)\mapsto(F\cup G,F)$ 证 $t\ge1$ 时 $C\le Z_AZ_B$；$157$ 例逐系数零失配（$P_4$ 间隙恒 $0$）。残余唯一障碍是森林相容性；$t=1$ 上 $R/C\le0.789$。

路线状态：$\mathcal T$ 载体路线已由 R2369-A(v) 关闭；偏置区充分条件 $p_ap_b\ge p_n$ 被 $5084$ 例零命中否证（R2370-A(v)）；$T_c/Z^2=p_c-\mathrm{Cov}(\mathbf 1_{u\nsim v},\mathbf 1_{v\nsim w})$ 为当前唯一精确读法。

下一步（§10.5 队首）：① $R$ 到相容松弛的注入（森林相容性为唯一障碍）或等价地 $\mathrm{Cov}\le p_c$；② 稳定 BP 不动点存在性下重建 P 扇率级参照并判 $\tilde F_B-F_B\equiv\sigma_B(\beta)$；③ 正确 BP-Bethe 口径下 3-连通 R 结点的 $\mathrm{LS}_R$ 显号证书；④ 主矩阵非局部 $2$-jet 扰动；⑤ $U$-展开纤维矩阵的非 PSD 之后的替代载体（Gram 已否证，需新结构）。

文档统计：唯一权威 `随机图去环数.md`；行数与字节数以文件系统实时统计为准，不在正文自指。维护纪律见 §12.10。

'''

QHEAD = r'''当前队首（R2370-A 后）：① 把 $R$（环化残余）注入到相容松弛 $Z_AZ_B-C$，障碍已定位为森林相容性；等价目标为 $\mathrm{Cov}(\mathbf 1_{u\nsim v},\mathbf 1_{v\nsim w})\le p_c$；② 在稳定 BP 不动点存在性下重建 P 扇率级参照，并以恒等式而非估计判 $\tilde F_B-F_B\equiv\sigma_B(\beta)$；③ 于正确 BP-Bethe 口径在 3-连通 R 结点给 $\mathrm{LS}_R$ 显号证书（R1725-E）；④ 主矩阵非局部 $2$-jet 扰动（并行诊断）；⑤ 队首④ 关闭后的替代载体（Gram/PSD 已否证，$\mathcal T$ 已判死，需全新结构）。R2370-A 取代原 ⑤ 的 ER 2-核标定：$T_c/Z^2=p_c-\mathrm{Cov}$ 与相容/环化分解给出更强的读法。'''

REVIEW = r'''R2370 弧审稿结论（顶刊审稿人）：分解与注入通过，闭合度不足。通过部分：$Z_AZ_B-Z_1Z=(Z_AZ_B-C)-R$ 是 Kah​n 间隙的首次"松弛减残余"分解，配合 $(F,G)\mapsto(F\cup G,F)$ 的构造性单射，在 $t\ge1$ 给出 $C\le Z_AZ_B$；$157$ 例逐系数零失配（$P_4$ 恒 $0$、$K_3$ 给 $t+t^2$）为判别性证据。硬伤三条：其一，注入只在 $t\ge1$ 有效，$t<1$ 缺权重补偿，而 $\mathcal K$ 必须对一切 $t>0$ 成立，故本弧的逻辑链在 $t<1$ 断开；其二，$R/C\le0.789$（$t=1$）说明 $R$ 不是小量，靠"残余可忽略"的思路不可行，必须构造真正的注入；其三，(v) 的否证只针对一个自拟充分条件，不构成对任何已登记路线的判决，防止把"我的一个猜想失败"写成"路线关闭"。升档路径：把 $R$ 的元素按"环上 $G$-边数"分层，并对每层给权重补偿的单射（形如把环上的 $G$-边与 $F$-边做交换，$t$-权守恒）；若某层交换后落入 $A\times B$ 的多重度可数，即可逐层闭合。改进以通过 $t<1$ 层审查为准。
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
    assert final.count('R2370-A') >= 4
    assert final.count('|') == raw.count('|')
    assert '\r' not in final and '\t' not in final
    for ln in (STATUS + QHEAD + REVIEW).split('\n'):
        assert ln.count('$') % 2 == 0, ln[:50]
    assert final.count('### 0.1 对象与目标') == 1

    with io.open(DOC, 'w', encoding='utf-8', newline='\n') as fh:
        fh.write(final)
    print('OK lines', final.count('\n'), 'bytes', len(final.encode('utf-8')),
          'delta', final.count('\n') - old_lines, len(final.encode('utf-8')) - old_bytes)


if __name__ == '__main__':
    main()
