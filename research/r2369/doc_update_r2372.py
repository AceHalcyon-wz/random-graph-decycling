# -*- coding: utf-8 -*-
"""Atomic document update for round R2372."""
import io
import shutil

DOC = r'd:/Users/15272/Desktop/AI4MATH/随机图去环数.md'
BACK = r'd:/Users/15272/Desktop/AI4MATH/logs/backups/decycling_2026-11-08_r2372.md'

A_RBLOCK = '### 2.5 三枚障碍与同源核'
A_001 = '### 0.1 对象与目标'
A_STATUS = '最新 R = R2371-A。P1a 未达成'
A_QHEAD = '当前队首（R2371-A 后）'
A_12 = '## 12 当前状态、依赖地图与下一步'

RBLOCK = r'''**R2372-A（终端—终端边的显式交换映射与纤维缺口；映射有效性与等价形 `PROVED`，终端边不等式 `GAP`，门 `COMPUTATIONALLY_VERIFIED`）**：
(i) 等价形（`PROVED`）：$e=uv$ 时 $\partial_e\Phi\ge0\iff Z_{u\nsim v}(G)\,Z_{z\nsim w}(G/uv)\ge Z_1(G)\,Z(G/uv)$（$z$ 为 $u,v$ 的像）。理由：含 $e$ 的森林与 $G/uv$ 的森林经 $K\mapsto K\cup\{e\}$ 双射，且 $e\in F$ 时"$w$ 与 $u,v$ 同时分离"$\iff$$w\nsim_Fu$（因 $u\sim_Fv$），故 $Z_{A_e}=Z_{z\nsim w}(G/uv)$。
(ii) 显式交换映射（新，映射有效性 `PROVED`）：取 $F\in Z_1$、$G\ni e$。若 $w\nsim_Gu$ 取恒等 $(F,G)$；否则取 $G$ 中唯一 $u$–$w$ 路径 $P$，搬移 $P$ 上一条端点分属 $F$ 两个不同分量的边 $h\ne e$，得 $(F+h,\ G-h)$。已核五条：$F+h$ 为森林、$F+h$ 仍分离 $u,v$、$G-h$ 仍含 $e$、$w\nsim_{G-h}u$、$\vert F+h\vert+\vert G-h\vert=\vert F\vert+\vert G\vert$。$466$ 例：$0$ 像违例、$0$ 缺交叉边（交叉边必存在因 $F$ 分离 $u,v,w$ 而 $P$ 连接 $u,w$）。
(iii) 纤维缺口（新，精确 `GAP`）：该映射非单射；$n=5,m\le7$ 上纤维上界 $3$，$291/466$ 例出现纤维 $>1$，且碰撞恰为"恒等像与交换像同点"，与选边规则（近 $w$／近 $u$／最小下标）无关。故传输法到此只差纤维控制或规范截面；这是终端边不等式的唯一剩余构件。
(iv) 系数级证据（`COMPUTATIONALLY_VERIFIED`）：终端边不等式在 $466$ 个含 $uv$ 的 $5$ 顶点 $m\le7$ 图上逐系数非负（$0$ 负系数）；另 $72$ 例 $t=k/8$ 网格值判据零违例。
(v) 路线诊断（新，`PROVED`-no-go）：链式充分条件"$Z_1/Z_A\le\Pr_G[w\nsim u]$"不可用——R1827-A 的连通事件正相关只给 $\Pr[w\nsim u\mid u\nsim v]\ge\Pr[w\nsim u]$，方向与所需相反；故终端边不等式不能拆成"无条件 $\to$ 条件"两段链。
适用条件与残余：(i)(ii) 只在 $e$ 为终端—终端边、$G$ 简单图；(ii) 的 $h$ 存在性依赖 $F\in Z_1$（$F\in Z_A$ 不足）；(iii) 纤维上界 $3$ 是实测值，非普遍上界；(iv) 系数级只覆盖上述有限族，故不升 `PROVED`。$\mathcal K$ 仍 `CONDITIONAL`，$(U)$ 未动，P1a 未达成。
门：`research/r2369/exchange_map.py`、`research/r2369/exchange_rules.py` 与 `decycling_results/finiten/r2372_exchange_map.json`；像集五条性质逐对核验，纤维按像点计数，选边规则三档对照。
(Δ行 +{DL}, ΔB +{DB})
'''

STATUS = r'''最新 R = R2372-A。P1a 未达成；$(U)$、$(L)$ 均未证；$\mathcal K$ 仍 `CONDITIONAL`。

R2372-A：终端边判据等价于 $Z_{u\nsim v}(G)Z_{z\nsim w}(G/uv)\ge Z_1(G)Z(G/uv)$；给出显式交换映射 $(F,G)\mapsto(F+h,G-h)$（沿 $G$ 的 $u$–$w$ 路径搬移跨分量边），五条约束全部核验通过、$466$ 例 $0$ 违例，但非单射（纤维上界 $3$，碰撞为恒等像与交换像同点）。

路线状态：$\mathcal T$ 载体由 R2369-A(v) 关闭；$p_ap_b\ge p_n$ 由 R2370-A(v) 否证；逐边判据（R2371-A）与终端边等价形（R2372-A）为当前唯一主靶；链式"无条件 $\to$ 条件"证明被 (v) 否掉。

下一步（§10.5 队首）：① 终端边不等式的纤维控制／规范截面（唯一剩余构件，碰撞机制已精确定位）；② 稳定 BP 不动点存在性下重建 P 扇率级参照并判 $\tilde F_B-F_B\equiv\sigma_B(\beta)$；③ 正确 BP-Bethe 口径下 3-连通 R 结点的 $\mathrm{LS}_R$ 显号证书；④ 主矩阵非局部 $2$-jet 扰动。

文档统计：唯一权威 `随机图去环数.md`；行数与字节数以文件系统实时统计为准，不在正文自指。维护纪律见 §12.10。

'''

QHEAD = r'''当前队首（R2372-A 后）：① 终端边不等式 $Z_{u\nsim v}(G)Z_{z\nsim w}(G/uv)\ge Z_1(G)Z(G/uv)$ 的纤维控制——交换映射已逐点有效，唯一缺口是"恒等像与交换像同点"造成的非单射，需规范截面或纤维重数记账；② 在稳定 BP 不动点存在性下重建 P 扇率级参照，并以恒等式而非估计判 $\tilde F_B-F_B\equiv\sigma_B(\beta)$；③ 于正确 BP-Bethe 口径在 3-连通 R 结点给 $\mathrm{LS}_R$ 显号证书（R1725-E）；④ 主矩阵非局部 $2$-jet 扰动（并行诊断）。R2372-A 把 R2371-A 的首个里程碑降到单一纤维问题；非终端边四端耦合形仍在其后。'''

REVIEW = r'''R2372 弧审稿结论（顶刊审稿人）：映射构造通过、纤维缺口成立。通过部分：$e=uv$ 时 $Z_{A_e}=Z_{z\nsim w}(G/uv)$ 的类同一化把三终端的分离条件化成单终端对，从而给出显式交换 $(F,G)\mapsto(F+h,G-h)$；五条约束（森林性、$u\nsim v$、含 $e$、$w\nsim u$、权重守恒）在 $466$ 例上零违例，交叉边存在性有证明（$F$ 分离三点而 $P$ 连接 $u,w$ 迫使跨分量边存在且可避开 $e$）。硬伤三条：其一，非单射是实质障碍而非技术细节——恒等像与交换像同点意味着朴素传输只给出"像集 $\ge$ 定义域／纤维上界"，不足以得不等式；其二，(v) 只否掉一条链式充分条件，不构成对终端边不等式本身的任何信息；其三，纤维上界 $3$ 是 $n=5$ 实测，作者不得据此推断一般图。升档路径：把恒等分支改为"总是交换"（当 $w\nsim_Gu$ 时也搬一条 $G$ 内跨 $F$-分量的非 $e$ 边），使像集全部落在"$G'$ 缺一条边"的层，从而与恒等层不相交；再证新映射在该层上单射。改进以该层隔离通过审查为准。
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
    assert final.count('R2372-A') >= 3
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
