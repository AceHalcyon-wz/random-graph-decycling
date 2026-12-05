# -*- coding: utf-8 -*-
"""R2341-A documentation update: append the Q-form / cross-lemma block before
## 6, replace the section-0.0 state block, prepend the new queue item in 10.5,
and append the adversarial review at EOF."""
import io
import os
import shutil
import time

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))
DOC = os.path.join(ROOT, '随机图去环数.md')

NEW0 = [
    r"最新 R = R2341-A（$\mathcal K$ 的生成函数证书重构：$Q$-形式、星因子共轭恒等式与删除—收缩交叉引理。两个精确卷积恒等式 `PROVED`；交叉引理只在 $P_3$ 双边、$K_3$（含独立重数）、$P_4$/$K_{1,3}$（共享重数）等有限实例上 `COMPUTATIONALLY_VERIFIED`，一般情形 `GAP`；$\vert U\vert=4$ 独立重数补门：$P_5$ 为 $53506$ 项、$\min2$，$K_{1,4}$ 为 $46269$ 项、$\min4$，独立引擎 $2+2$ 轮零失配；$\mathcal K$ 仍 `CONDITIONAL`。前序：R2339-A 全 $\alpha$ 网格；R2338-A $(U)$ 窗口几何。）",
    "",
    r"结论：R2341-A 把 $\mathcal K$ 的生成函数证书精确写成 $B_\Sigma(z)=Q(V_U(z))$，并把归纳步归约到单条交叉引理 ${\rm Cross}(U,e)=B(V_{U-e},V_{U/e})\succeq0$；恒等式本身 `PROVED`，交叉引理未证，故 P1a 未达成。",
    "",
    r"下一步：① 证交叉引理（叶子情形已化到 $T_2+T_3\succeq0$，一般情形建议用双指标对象 $V_{U/S,-T}$）；② $P_3$、$K_{1,4}$ 的独立重数交叉门与含圈 $U$ 的交叉门；③ $(U)$ 侧不变（$A-H_q$ 恒等式）。",
]

RBODY = [
    r"**R2341-A（$\mathcal K$ 的生成函数证书重构：$Q$-形式、星因子共轭恒等式与删除—收缩交叉引理；恒等式 `PROVED`，交叉引理 `COMPUTATIONALLY_VERIFIED`/`GAP`）**：探针头：$\mathcal G=\mathcal K$（取自 §0.0），对象 = $B_\Sigma(z)=Q(V_U(z))$ 及其删除—收缩交叉项，量词 = 每个简单 $U$、每条边 $e$、每独立重数向量、每 $t$-次数，定义域 = 纯星图（三终端、终端权 $t$），状态 `PROVED`（恒等式）/`COMPUTATIONALLY_VERIFIED`（所列有限实例）/`GAP`（一般交叉引理）。$\mathcal P_1$ = 交叉引理的一般证明；$\mathcal P_2$ = 独立的交叉门与含圈实例。",
    r"**(i) $Q$-形式（`PROVED`，sympy 精确）**：对族聚合 $v=(g,\alpha,\beta,\gamma,\varepsilon,D)$ 置 $u=\alpha+\gamma$、$v'=\beta+\gamma$、$w=\varepsilon+D-\gamma$、$Q(v)=uv'-gw$。单星因子满足 $Q({\rm star}(P))=P_0P_2t^2(1+P_0t)(1+P_2t)\succeq0$；一般族的精确卷积律为 $Q(X\otimes Y)=g_Y^2Q(X)+g_X^2Q(Y)+2g_Xg_Y\gamma_X\gamma_Y$。故每个 $U$-森林 $F$ 的聚合一经分块归纳即得 $Q(v_F)\succeq0$，且不需要 $D_F$ 的任何符号信息。验证脚本 `research/r2337/star_conv.py` 与 `q_identity.py`；落盘 `q_identity.json`。",
    r"**(ii) 生成函数与删除—收缩（`PROVED`，代数恒等式）**：置 $V_U(z)=\sum_{F}z^Fv_F$，则证书 $B_\Sigma(z)=Q(V_U(z))$ 恰为 R2337-A 的 $B_{\rm cal}$（同一六分量有序族；$z$-指数按加法计，故 $[z^S]$ 只取 $F+G=S$ 的有序对）。对任一非环边 $e$ 有向量恒等式 $V_U=V_{U-e}+z_eV_{U/e}$，从而 $B_\Sigma(U)=B_\Sigma(U-e)+2z_e{\rm Cross}(U,e)+z_e^2B_\Sigma(U/e)$，${\rm Cross}(U,e):=B(V_{U-e},V_{U/e})$，$B(X,Y)=\frac12[Q(X+Y)-Q(X)-Q(Y)]$。另有精确共轭恒等式 $B(S\otimes X,S\otimes Y)=g_Xg_YQ(S)+g_S^2B(X,Y)+g_S\gamma_S(g_X\gamma_Y+g_Y\gamma_X)$：当 $B(X,Y)\succeq0$ 且 $Q(S)\succeq0$ 时，乘以任一星因子仍保持 $B$-非负。",
    r"**(iii) 交叉引理与归约（`PROVED` 归约）**：若对每个简单 $U$、每条边 $e$、每独立重数向量都有 ${\rm Cross}(U,e)\succeq0$，则对 $\vert U\vert$ 归纳（基 $U=\varnothing$ 时 $B_\Sigma=Q(v_\varnothing)\succeq0$，由 (i)）得 $B_\Sigma(U)\succeq0$ 对所有 $U$，进而由 R2337-A 的生成函数引理得 MTP$_{\rm star}$ 对一切 $\alpha$ 与 $U$ 成立，进而 $\mathcal K=T_{\rm c}\succeq0$。故 $(L)$ 侧的不可约核从此可改写为单条交叉引理；本条只给归约，不给交叉引理的证明。",
    r"**(iv) 交叉实例（`COMPUTATIONALLY_VERIFIED`）**：$P_3$（两条边）：共享重数 $3$ 个 $z$-项、$\min4$，独立重数 $3$ 个 $z$-项、$\min0$；三角形 $K_3$：共享重数 $8$ 个 $z$-项、$\min4$，独立重数 $8$ 个 $z$-项、$\min0$；$P_4$（三条边）共享重数：每条边 $9$ 个 $z$-项、$\min5$；$K_{1,3}$ 共享重数：每条边 $9$ 个 $z$-项、$\min5$。$P_4$ 的独立重数交叉门在 590 秒限时内未结束（退出码 124），记为计算上限、不作结论。脚本 `cross_lemma.py`、`cross_indep.py`；落盘 `cross_lemma.json`、`cross_lemma_indep_P2.json`、`cross_lemma_indep_tri.json`。",
    r"**(v) 非逐项性（`PROVED` 反例口径）**：极形式的单项 $A(F,G)=u_Fv'_G+u_Gv'_F-g_Fw_G-g_Gw_F$ 可以取负：$P_4$ 在 $20$ 轮随机整重数 $0..2$ 上出现 $14/720$ 个负对、最负 $-48$（`q_identity.json`）。故交叉引理不是逐对陈述，只能按 $F+G$ 分组求和；$K_2$ 独立重数下单对最负 $-1$ 而聚合 $z$-系数仍 $\min0$。对称化配对 $B(v_F,w_H)+B(v_H,w_F)$ 在 $P_3$ 独立重数上全非负（离对角 $679$ 项、两条对角 $1035$ 与 $252$ 项，$\min$ 均 $0$），可作候选更强的中间引理。",
    r"**(vi) 叶子情形的部分证明（`PROOF_CANDIDATE`）**：若 $e$ 是叶子边，记 $W$ 为去掉叶子后图的森林和、$A$ 为叶子的重数向量，则交叉项就是模块不等式 $B({\rm star}(A)\otimes W,W^{+A})\succeq0$。对 $\vert E\vert$ 作一步归纳可把它写成 $T_1+z(T_2+T_3)+z^2T_4$：$T_1\succeq0$ 由 (ii) 的共轭恒等式与归纳假设，$T_4\succeq0$ 由归纳假设，$T_2+T_3$ 在单块基例上已精确验证（$679$ 项、$\min0$）；一般 $T_2+T_3$ 混合不同森林对，尚未闭。建议把双指标对象 $V_{U/S,-T}$（收缩集 $S$、删除集 $T$，三态边模型）作为下一坐标。",
    r"**(vii) 独立重数补门（`COMPUTATIONALLY_VERIFIED`）**：$\vert U\vert=4$ 的 $\alpha\equiv1$ 独立重数符号计算（R2339 队列项）已完：$P_5$ 为 $53506$ 项、$\min2$、零负，$K_{1,4}$ 为 $46269$ 项、$\min4$、零负；本轮补齐独立引擎门 `verify_indep4.py`，在随机 $0/1$ 重数上 $P_5$ 与 $K_{1,4}$ 各 $2$ 轮、共 $2+2$ 轮零失配（落盘 `verify_indep4.json`）。生成函数侧：$P_1..P_4$ 共享重数的 $z$-支撑为 $3/9/27/81$ 项且系数全非负（`research/r2331/genfunc_positivity.json`）；$P_1/P_2$ 独立重数 $3/9$ 项全非负；$P_3$ 与 $K_{1,3}$ 的独立重数生成函数在 590 秒内未结束（退出码 124），记计算上限。",
    r"**(viii) 边界与风险**：本条不构成 $\mathcal K$ 的证明；交叉引理的一般情形、独立重数的 $P_4$/$K_{1,3}$、含圈图（除三角形外）均未证或未测。已知的“合并末段”$A({\rm merged}_1,{\rm fam}_2)+A({\rm fam}_1,{\rm merged}_2)-\lambda A({\rm fam}_1,{\rm fam}_2)\succeq0$ 在 $\lambda=0,1,2$ 上均假（`A_merge.json`：$\min-2/-2/-4$，负系数 $340/456/704$），与 (v) 的逐项失败一致；不得把交叉引理误写成逐对载体。",
    "",
]


def build_rblock(dl, db):
    return RBODY + ["(Δ行 +%d, ΔB +%d)" % (dl, db)]


REVIEW = [
    r"R2341 弧审稿结论（顶刊审稿人对抗审查，增量）。档次：把 $\mathcal K$ 的生成函数证书精确化为 $Q$-形式并归约到单条删除—收缩交叉引理，属路线级结构增量；不含 P1a 定理，期刊档次不变。硬伤清单：① 交叉引理只在 $P_3$ 双边、$K_3$、$P_4$/$K_{1,3}$（共享重数）等有限实例上验证，一般 $U$ 与独立重数的 $P_4$/$K_{1,3}$ 未测，不得写成“已证”；② $B_\Sigma\succeq0\Rightarrow$ MTP$_{\rm star}$ 依赖 R2337-A 的 $\frac12\sum A$ 与 $z$-指数加法口径，正文须保持该因子约定，混用会给因子 $2$ 假象；③ 单项 $A(F,G)$ 可取负（$P_4$ 上 $14/720$、最负 $-48$），交叉引理是聚合陈述，任何“逐对正性”改写都已被本条否证；④ 叶子归纳的 $T_2+T_3$ 只在单块基例验证，一般情形未闭，不能把“叶子情形”写成已解；⑤ $\vert U\vert=4$ 独立门只用了随机 $0/1$ 重数的 $2+2$ 轮，非全重数。升档路径：① 以双指标对象 $V_{U/S,-T}$ 把叶子归纳的 $T_2+T_3$ 写成同余类求和并证明；② 在 $P_4$、$K_{1,4}$ 与含圈图上补独立重数交叉门；③ 若交叉引理两轮无实质推进，转为对 $\vert U\vert=5$ 的小图做 $B_\Sigma\succeq0$ 反例搜索以检验归约的真实性。改进以通过本审查为准。",
]


def main():
    old = io.open(DOC, encoding='utf-8', newline='').read()
    assert old.endswith('\n')
    n_old = old.count('\n')
    b_old = len(old.encode('utf-8'))
    dl = db = 0
    for _ in range(8):
        new = assemble(old, dl, db)
        ndl = new.count('\n') - n_old
        ndb = len(new.encode('utf-8')) - b_old
        if (ndl, ndb) == (dl, db):
            break
        dl, db = ndl, ndb
    else:
        raise SystemExit('delta fixed point failed')
    assert new.count('|') == 0, 'pipe character'
    assert new.count('\r') == 0 and new.count('\t') == 0
    for k, line in enumerate(new.split('\n'), 1):
        if line.count('$') % 2:
            raise SystemExit('odd dollar at line %d' % k)
    assert '最新 R = R2341-A' in new
    assert new.count('R2341-A') >= 2
    new.encode('utf-8').decode('utf-8')
    bdir = os.path.join(ROOT, 'logs', 'backups')
    os.makedirs(bdir, exist_ok=True)
    stamp = time.strftime('%Y%m%d_%H%M%S')
    bak = os.path.join(bdir, '随机图去环数_before_R2341_%s.md' % stamp)
    shutil.copy2(DOC, bak)
    tmp = DOC + '.tmp_r2341'
    with io.open(tmp, 'w', encoding='utf-8', newline='\n') as f:
        f.write(new)
    os.replace(tmp, DOC)
    print('backup', bak)
    print('lines %d -> %d (delta %+d)' % (n_old, n_old + dl, dl))
    print('bytes %d -> %d (delta %+d)' % (b_old, b_old + db, db))
    print('pipes', new.count('|'), 'cr', new.count('\r'),
          'tabs', new.count('\t'))


def assemble(old, dl, db):
    lines = old.split('\n')
    starts = [i for i, l in enumerate(lines) if l.startswith('最新 R = R2339-A')]
    assert len(starts) == 1, starts
    i0 = starts[0]
    assert lines[i0 + 1] == ''
    assert lines[i0 + 2].startswith('结论：')
    assert lines[i0 + 3] == ''
    assert lines[i0 + 4].startswith('下一步：')
    lines = lines[:i0] + NEW0 + lines[i0 + 5:]
    # 10.5 queue: prepend cross lemma as item 0 of the current queue line
    qidx = [i for i, l in enumerate(lines)
            if l.startswith('当前队首（2026-11-07 轮末，R2336-A 后；主攻已转 $(U)$）：')]
    assert len(qidx) == 1, qidx
    j = qidx[0]
    lines[j] = lines[j].replace(
        '当前队首（2026-11-07 轮末，R2336-A 后；主攻已转 $(U)$）：①',
        '当前队首（2026-11-07 轮末，R2341-A 后）：⓪ $(L)$ 侧交叉引理 '
        '${\\rm Cross}(U,e)=B(V_{U-e},V_{U/e})\\succeq0$（R2341-A；先叶子情形，再双指标 $V_{U/S,-T}$）；①')
    tops = [i for i, l in enumerate(lines) if l == '## 6 严格下界机器']
    assert len(tops) == 1, tops
    j = tops[0]
    assert lines[j - 1] == ''
    lines = lines[:j] + build_rblock(dl, db) + [''] + lines[j:]
    # append review at EOF
    while lines and lines[-1] == '':
        lines.pop()
    lines = lines + [''] + REVIEW + ['']
    return '\n'.join(lines)


if __name__ == '__main__':
    main()
