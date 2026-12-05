# -*- coding: utf-8 -*-
"""Atomic document update for round R2382."""
import io
import shutil

DOC = r'd:/Users/15272/Desktop/AI4MATH/随机图去环数.md'
BACK = r'd:/Users/15272/Desktop/AI4MATH/logs/backups/decycling_2026-11-08_r2382.md'

A_RBLOCK = '### 2.5 三枚障碍与同源核'
A_001 = '### 0.1 对象与目标'
A_STATUS = '最新 R = R2381-A。P1a 未达成'
A_QHEAD = '当前队首（R2381-A 后）'
A_12 = '## 12 当前状态、依赖地图与下一步'

RBLOCK = r'''**R2382-A（外对边 $uw$ 的导数闭式与 $\Phi'$ 的单图归约；`PROVED` 恒等式，$218$ 例零失配）**：
(i) 闭式（新，`PROVED`）：对 $e=uw$，
$$\partial_{uw}\Phi=Z_1(G-uw)\big[(Z_A+Z_B)(G)-Z(G/uw)\big],$$
其中 $Z(G/uw)$ 为把 $u,w$ 合并后的森林全数。故
$$\partial_{uw}\Phi\ge0\iff Z_A(G)+Z_B(G)\ge Z(G/uw)\iff t\big(Z_A+Z_B\big)\ge Z_{\ni uw}(G),$$
最后一式由 $uw$ 的删—缩 $Z(G)=Z(G-uw)+tZ(G/uw)$ 得到，已是**单图**不等式（无收缩图）。
(ii) 证明：$Z_A$ 与 $Z_B$ 对 $uw$ 的导数同值，均等于 $Z_1(G-uw)$（因 $e$ 在则 $u\sim w$，而"$u\nsim v$"与"$v\nsim w$"都化为"$v$ 与 $\{u,w\}$ 分量分离"，在 $G-uw$ 上即三分离）；$\partial_{uw}Z_1=0$（$u\sim w$ 使三分离不可能）；$\partial_{uw}Z=Z(G/uw)$；$Z_1(G)=Z_1(G-uw)$。代入 $\partial_e\Phi=\partial_eZ_AZ_B+Z_A\partial_eZ_B-Z_1\partial_eZ$ 即得。
(iii) 判别性诊断（`COMPUTATIONALLY_VERIFIED`）：$K_3$ 给 $\partial_{uw}\Phi=2t+1$（$Z_1(G-uw)=1$、$Z_A+Z_B-Z(G/uw)=1+2t$）；$K_4$ 给 $(3t+1)(8t^2+5t+1)$（$Z_1(G-uw)=1+3t$、$(Z_A+Z_B)-(Z(G/uw))=(2+10t+16t^2)-(1+5t+8t^2)=1+5t+8t^2$）。
(iv) 子路线 no-go（`FALSE`）：由 $Z_A,Z_B\ge Z_1$ 得 $Z_A+Z_B\ge2Z_1$，故"$\Pr_{G/uw}[z\nsim v]\ge\frac12$"是一条充分条件；但非邻接对的分离概率最小值在 $5$ 顶点族上为 $0.2022$（显式图 $\{(0,1),(0,2),(0,3),(1,2),(1,3),(2,4),(3,4)\}$、对 $(2,3)$、$t=3$），故该"折半"路线不成立。
适用条件与残余：(i) 对一切图与一切 $t>0$ 成立，但只在 $uw\in E$ 时可用；(iv) 只否证一条充分条件。$\Phi'$ 现分解为"$uw$ 一项 + 非终端边诸项"，中位边两项恒零（R2381-A）。$\mathcal K$ 仍 `CONDITIONAL`，P1a 未达成。
门：`research/r2369/per_edge_gap.py` 与 `dc_induction.py`；$n=5$ 全图（不含 $uv$、含 $uw$）$218$ 例：闭式残差 $0$、$\partial_{uw}\Phi$ 逐系数非负零反例；$K_3,K_4$ 显式数值与闭式一致。
(Δ行 +{DL}, ΔB +{DB})
'''

STATUS = r'''最新 R = R2382-A。P1a 未达成；$(U)$、$(L)$ 均未证；$\mathcal K$ 仍 `CONDITIONAL`。

R2382-A：外对边导数闭式 $\partial_{uw}\Phi=Z_1(G-uw)[(Z_A+Z_B)(G)-Z(G/uw)]$，故 $\partial_{uw}\Phi\ge0\iff t(Z_A+Z_B)\ge Z_{\ni uw}(G)$（单图不等式，$218$ 例零失配）。子路线"$\Pr_{G/uw}[z\nsim v]\ge1/2$"被 $0.2022$ 的显式反例否掉。

路线状态：$\mathcal T$ 载体、$p_ap_b\ge p_n$、无条件+FKG、per-edge 归纳、Gram 骨架均判死；$\Phi'$ 的非终端边诸项仍未处理。现存资产：中位边两项恒零（R2381-A）＋外对边单图归约（本 R）＋R2377-A 两条单面不等式＋R2374-A 常数 $2$。

下一步（§10.5 队首）：① 证单图不等式 $t(Z_A+Z_B)\ge Z_{\ni uw}$（外对边唯一剩余项）；② 非终端边的逐边项（R2331-A 单边基例机器）；③ 稳定 BP 不动点存在性下重建 P 扇率级参照；④ 3-连通 R 结点 $\mathrm{LS}_R$ 显号证书。

文档统计：唯一权威 `随机图去环数.md`；行数与字节数以文件系统实时统计为准，不在正文自指。维护纪律见 §12.10。

'''

QHEAD = r'''当前队首（R2382-A 后）：① 证 $t(Z_A+Z_B)\ge Z_{\ni uw}(G)$（外对边唯一剩余项，已化为单图不等式）；分层读法：$Z_{\ni uw}=X+Y$（$X$ 为 $v$ 与 $\{u,w\}$ 分离部分、$Y$ 为类 $e$ 部分），$X\subseteq Z_A\cap Z_B$，故只需处理 $Y$ 与 $t$ 的配合；② 非终端边的逐边项 $\partial_e\Phi$（四端耦合，接 R2331-A 单边基例机器）；③ 在稳定 BP 不动点存在性下重建 P 扇率级参照；④ 3-连通 R 结点 $\mathrm{LS}_R$ 显号证书。R2371–R2381 的判死结论一律沿用，不再重开。'''

REVIEW = r'''R2382 弧审稿结论（顶刊审稿人）：闭式正确、单图归约成立、折半路线否证有效。通过部分：$\partial_{uw}\Phi$ 的两因子结构（$Z_1(G-uw)$ 乘"(两侧分离和) 减 (收缩全数)"）把外对边从"两副本比较"降为"单图森林计数比较"，这是本弧第一次把逐边项写成不含第二副本的形式；$218$ 例零失配与 $K_3/K_4$ 的手算一致。硬伤两条：其一，$Z_{\ni uw}(G)\le Z_A$ 与 $\le Z_B$ 各自成立，但"$\le$ 一半"不成立（$0.2022$ 反例），故 $t\ge1$ 时的 $t(Z_A+Z_B)\ge Z_{\ni uw}$ 尚无非平凡证明；其二，闭式只在 $uw\in E$ 时可用，若三元组内部无边则 $\Phi'$ 全落在非终端边上。升档路径：用 $Z_{\ni uw}=X+Y$ 分层，先证 $t\cdot2X\ge X+Y$ 的等价形式（即 $(2t-1)X\ge Y$），再检验 $Y$（全部为类 $e$ 的含 $uw$ 森林）能否被 $X$（$v$ 分离部分）结构性支配——若成立，外对边即闭合，$\Phi'$ 只剩非终端边。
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
    assert final.count('R2382-A') >= 3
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
