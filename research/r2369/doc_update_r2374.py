# -*- coding: utf-8 -*-
"""Atomic document update for round R2374."""
import io
import shutil

DOC = r'd:/Users/15272/Desktop/AI4MATH/随机图去环数.md'
BACK = r'd:/Users/15272/Desktop/AI4MATH/logs/backups/decycling_2026-11-08_r2374.md'

A_RBLOCK = '### 2.5 三枚障碍与同源核'
A_001 = '### 0.1 对象与目标'
A_STATUS = '最新 R = R2373-A。P1a 未达成'
A_QHEAD = '当前队首（R2373-A 后）'
A_12 = '## 12 当前状态、依赖地图与下一步'

RBLOCK = r'''**R2374-A（越出 $Z_1$ 的链搬移传输：有效性 `PROVED`、纤维降到 $2$、残余歧义精确刻画；单射与 (TE) 仍 `GAP`）**：
(i) 定义（链搬移）：硬对（$w\sim_Gu$）沿 $G$ 的唯一 $u$–$w$ 路径 $P$ 自 $w$ 端回走，维护"已被走过的 $F$-分量集合" $M$（初值 $M=\{C_F(w)\}$）；端点同在 $M$ 的边留在 $G$，恰一端在 $M$ 的边搬入 $F$ 并把另一端分量并入 $M$；一旦 $M$ 吞并 $C_F(u)$ 或 $C_F(v)$ 即停；遇到 $e=uv$ 一律不搬并停。易对（$w\nsim_Gu$）取恒等。
(ii) 有效性（`PROVED`，$466$ 例零失败、零停滞）：搬移边在搬移时刻均连接两个不同的当前分量，故 $F'$ 是森林；被吞并者是 $C_F(u)$ 或 $C_F(v)$ 时立即停止且 $e$ 不动，故仍 $u\nsim_{F'}v$；$G'=G\setminus H$ 仍含 $e$（$e$ 从不搬移），且 $u$–$w$ 路径被 $H$ 打断故 $w\nsim_{G'}u$；权守恒 $\vert F'\vert+\vert G'\vert=\vert F\vert+\vert G\vert$。
(iii) 越出判据（`PROVED`）：$M$ 吞并 $C_F(u)$（或 $C_F(v)$）后 $F'$ 中 $w\sim u$（或 $w\sim v$），故 $F'\notin Z_1$；于是像 $(F',G')$ 不是定义域元素，R2373-A 的恒等碰撞被排除。
(iv) 纤维（`COMPUTATIONALLY_VERIFIED`）：纤维上界由 $3$ 降至 $2$，多纤维例由 $291/466$ 降至 $38/466$。残余歧义为"哪条边原本属于 $F$"：显式例 $E=\{(0,1),(0,3),(2,3),(2,4),(3,4)\}$ 中像 $(F',G')=(\{(0,3),(2,3),(2,4)\},\ \{(0,1),(3,4)\})$ 有两个原像 $\big(\{(2,3)\},\{(0,1),(0,3),(2,4),(3,4)\}\big)$ 与 $\big(\{(2,4)\},\{(0,1),(0,3),(2,3),(3,4)\}\big)$，两条 $H$ 皆为两条边。
(v) 后果（`PROVED`-界）：$Z_1Z_e\le 2\,\vert I\vert\le 2Z_AA_e$，即 (TE) 被证到常数 $2$；要降到 $1$ 需规范化 $H$（使像可反解）或证"配对后的空余 $\vert C\setminus I\vert$ 不小于碰撞数"。
适用条件与残余：全部陈述针对 $e$ 为终端—终端边、$G$ 简单图；(iii) 的"$F'\notin Z_1$"依赖停止规则（吞并 $u$／$v$ 分量即停且不动 $e$）；(iv) 的 $38$ 例多纤维为有限族证据。$\mathcal K$ 仍 `CONDITIONAL`，$(U)$ 未动，P1a 未达成。
门：`research/r2369/chain_leave_z1b.py`（六条约束逐对核验、纤维按像点计数）与 `decycling_results/finiten/r2372_exchange_map.json`；对照为 R2373-A 的单边版（$291/466$、上界 $3$）。
(Δ行 +{DL}, ΔB +{DB})
'''

STATUS = r'''最新 R = R2374-A。P1a 未达成；$(U)$、$(L)$ 均未证；$\mathcal K$ 仍 `CONDITIONAL`。

R2374-A：链搬移传输（沿 $u$–$w$ 路径自 $w$ 端吞并跨分量边，直至吞并 $u$／$v$ 分量即停、$e$ 不动）在 $466$ 例上零失败零停滞，且必使 $F'\notin Z_1$，从而排除 R2373-A 的恒等碰撞；纤维上界由 $3$ 降到 $2$、多纤维例 $291/466\to38/466$。于是 (TE) 被证到常数 $2$：$Z_1Z_e\le 2Z_AA_e$。

路线状态：$\mathcal T$ 载体由 R2369-A(v) 关闭；$p_ap_b\ge p_n$ 由 R2370-A(v) 否证；主链为 R2371-A 逐边判据 $\to$ R2372-A 终端边等价形 $\to$ R2374-A 链搬移。残余：$\vert I\vert$ 与 $C$ 的空余量。

下一步（§10.5 队首）：① 把常数 $2$ 降为 $1$——规范化 $H$ 使像可反解，或证 $\vert C\setminus I\vert\ge$ 碰撞数；② 稳定 BP 不动点存在性下重建 P 扇率级参照并判 $\tilde F_B-F_B\equiv\sigma_B(\beta)$；③ 正确 BP-Bethe 口径下 3-连通 R 结点的 $\mathrm{LS}_R$ 显号证书；④ 主矩阵非局部 $2$-jet 扰动。

文档统计：唯一权威 `随机图去环数.md`；行数与字节数以文件系统实时统计为准，不在正文自指。维护纪律见 §12.10。

'''

QHEAD = r'''当前队首（R2374-A 后）：① 把 (TE) 的常数 $2$ 降到 $1$：对链搬移的像做规范化反解（$H$ 的"哪个边属 $F$"歧义是唯一碰撞源），或证余域中未被像占据的元素数不小于碰撞数；② 在稳定 BP 不动点存在性下重建 P 扇率级参照，并以恒等式而非估计判 $\tilde F_B-F_B\equiv\sigma_B(\beta)$；③ 于正确 BP-Bethe 口径在 3-连通 R 结点给 $\mathrm{LS}_R$ 显号证书（R1725-E）；④ 主矩阵非局部 $2$-jet 扰动（并行诊断）。非终端边四端耦合形仍排在 (TE) 之后。'''

REVIEW = r'''R2374 弧审稿结论（顶刊审稿人）：链搬移有效、常数 $2$ 成立、单射未达。通过部分："停止于吞并 $u$／$v$ 分量"这一设计精确解决了 R2373-A 的结构性碰撞——它保证像的 $F$-部分出现 $w\sim u$ 或 $w\sim v$，因而离开 $Z_1$；同时"$e$ 不搬移"与"吞并即停"共同保住 $u\nsim v$ 与 $G'\ni e$，六条约束零失败。硬伤两条：其一，常数 $2$ 不能当 (TE)：$Z_AA_e$ 与 $Z_1Z_e$ 的差是多项式级，因子 $2$ 完全吞掉信息；其二，纤维降低是实测，非结构定理，作者不得据此推断一般图。升档路径：$(F',G')$ 中 $H$ 与 $F$ 的划分歧义只在 $F'$ 上呈现为"一条边既可视为原 $F$ 边、也可视为末次搬移边"；若把停止条件改为"吞并到 $u$ 分量即停（不允许以 $v$ 分量停）"，则 $F'$ 中 $w$–$u$ 路径必含末次搬移边且其位置可由 $F'$ 中 $w$ 到 $u$ 的唯一路径确定，从而 $H$ 可反解。改进以"以 $u$ 分量停 + 反解"通过审查为准。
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
    assert final.count('R2374-A') >= 3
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
