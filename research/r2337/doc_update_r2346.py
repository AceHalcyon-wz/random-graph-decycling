# -*- coding: utf-8 -*-
"""R2346-A documentation update: (U)-side square-integral identity, the
2-jet contact at kappa_0=1/c, the curvature dictionary, and the
component reduction of the leaf off-diagonal lemma."""
import io
import os
import shutil
import time

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))
DOC = os.path.join(ROOT, '随机图去环数.md')

NEW0 = [
    r"最新 R = R2346-A（$(U)$ 侧显号平方积分：$A(\kappa)=h(\kappa)-\kappa\psi(\log(c\kappa))=h(\kappa)-2\kappa\int_0^{\log(c\kappa)}\sinh^2\frac t2\,dt$，$h$ 为二元熵；$\psi$ 的偶次 Taylor 系数全零给出 $A-h$ 在 $\kappa_0=1/c$ 处零、一、二阶导全 $0$、三阶差 $-c^2$（首项 $-\frac{c^2}6(\kappa-\frac1c)^3$），Legendre 对偶在 $\beta_0=\log(c-1)$ 共享 2-jet；$Q$-形式即 $\mathrm{Hess}_{\log w}\log Z=\mathrm{Cov}\succeq0$ 的非对角；叶边非对角经分量归约 $30/30$ 零负。Bethe 修正首次从三阶进入；$(U)$、$(L)$ 未证，$\mathcal K$ 仍 `CONDITIONAL`。）",
    "",
    r"结论：R2346-A 把 $(U)$ 侧的退火率写成二元熵减单圈平方积分，并证明该修正对 $\kappa$ 在 $\kappa_0=1/c$ 处是三阶零（偶次精确相消）；同时把 $(L)$ 侧的 $Q$-形式识别为 $(U)$ 侧自由能的二阶变分，并把叶边非对角引理归约到标记顶点所在连通分量。P1a 未达成。",
    "",
    r"下一步：① 把 $\int\sinh^2$ 罚项与 R1238 的振荡预算联立，给 $H_q\le A$ 的逐图显式余量；② 在 $\kappa_0=1/c$ 邻域用三阶接触加单圈计数做局部 $(U)$；③ $(L)$ 侧交叉引理（分量归约后只剩连通分量与含圈边）。",
]

RBODY = [
    r"**R2346-A（$(U)$ 侧的显号平方积分形式与高阶精确相消：退火率等于二元熵减单圈平方积分；$Q$-形式即自由能二阶变分；叶边非对角的分量归约）**：探针头：$\mathcal G=(U)$ 的线性界 $H_q(\kappa)\le\beta^*(\kappa_q-\kappa)$（取自 §0.0 的 $(U)$；规范形见 §6.4），对象 = 退火率 $A(\kappa)$、二元熵 $h(\kappa)$ 与 $Q$-形式，量词 = 每 $c>1$、每 $\kappa\in(0,1)$、每图每边对，定义域 = ER 率函数与森林 GF，状态 `PROVED`（恒等式）/`COMPUTATIONALLY_VERIFIED`（有限门）/`GAP`（$(U)$、$(L)$ 本身）。$\mathcal P_1$ = 平方积分形式与 2-jet 接触；$\mathcal P_2$ = $Q$-形式作为 $(U)$ 自由能的二阶变分。",
    r"**(i) 退火率的平方积分形式（`PROVED`，sympy 残差 $0$）**：由 R2335-A(ii) 的闭式直接相消 $\kappa\log c-\kappa\log(c\kappa)=-\kappa\log\kappa$，R2335-A 的辅助量 $H$ 恰是二元熵 $h(\kappa)=-\kappa\log\kappa-(1-\kappa)\log(1-\kappa)$，故$$A(\kappa)=h(\kappa)-\kappa\psi(\log(c\kappa))=h(\kappa)-2\kappa\int_0^{\log(c\kappa)}\sinh^2\frac t2\,dt,$$其中 $\psi(\beta)=\sinh\beta-\beta$ 与 $\psi=2\int_0^\beta\sinh^2\frac t2dt$ 取 R2335-A(i) 与 R2336-A(i)。末式被积函数为显号平方、系数 $2\kappa>0$，仅 $\kappa=1/c$ 时积分为零。于是 $(U)$ 的规范形改写为$$H_q(\kappa)\le h(\kappa)-2\kappa\int_0^{\log(c\kappa)}\sinh^2\frac t2\,dt\quad(\kappa\le\kappa_q),$$即“淬火计数必须支付单圈平方积分罚项”；罚项相对平凡界 $H_q\le h$ 的差额是显式的，且不取自 $L$ 的谱数据、也不逐因子拼装（与 R2334-A/R2334-B 的禁区相容）。门：`research/r2337/u_side_identity.py`，$\log$ 合并后符号残差 $0$，$5$ 个有理点数值残差 $\le6\times10^{-41}$；落盘 `u_side_identity.json`。",
    r"**(ii) 高阶精确相消与 $\kappa_0=1/c$ 的三阶接触（`PROVED`）**：$\psi$ 的偶次 Taylor 系数在 $0,2,\dots,12$ 阶全为零（$\psi=\frac{\beta^3}6+\frac{\beta^5}{120}+\cdots$，R2335-A(i)）。由此 $A-h=-\kappa\psi(\log(c\kappa))$ 在 $\kappa_0=1/c$ 处的值、一阶导、二阶导全为零，三阶导差为 $-c^2$，即$$A(\kappa)=h(\kappa)-\frac{c^2}6\Big(\kappa-\frac1c\Big)^3+O\Big(\Big(\kappa-\frac1c\Big)^4\Big).$$读法：$\kappa_0=1/c$ 是 ER 诱导子图平均内度 $c\kappa=1$ 的临界密度，单圈修正在此从三阶开始；一切二阶（Gauss/两矩）近似给出 $\psi\equiv0$ 是恒等式而非数值巧合。等价的一阶与二阶导恒等式为$$A'(\kappa)=h'(\kappa)-e^\beta+\beta+1,\qquad A''(\kappa)=h''(\kappa)-\frac{e^\beta-1}{\kappa}=-\frac1{1-\kappa}-c,$$故 $A$ 与 $h$ 在 $\kappa_0$ 处共享 2-jet。",
    r"**(iii) 自由能级的同一相消（`PROVED` 加数值门）**：$A$ 与 $h$ 在 $(0,1)$ 上均严格凹（$A''<0$），且在 $\kappa_0$ 处同值、同斜率 $\beta_0=\log(c-1)$、同曲率；Legendre 对偶 $F^\ast(\beta)=\sup_\kappa(\beta\kappa-F(\kappa))$ 的包络公式 $(F^\ast)'=F^{-1}$、$(F^\ast)''=1/F''$ 给出：$A$ 与 $h$ 的对偶在 $\beta_0$ 处共享值、斜率与曲率，首次偏离为三阶。$c=3/4/6/10$ 的精确读数曲率差 $0$（`u_side_identity.json`）。读法：Bethe 自由能与全子图自由能在 $\lambda_0=c-1$ 处二阶接触，这是 $(U)$ 侧“偶数阶精确相消”的自由能表述。",
    r"**(iv) $Q$-形式即自由能的二阶变分（`PROVED`，三角形门残差 $0$）**：对森林 GF $Z_G(x)=\sum_{F}e^{\sum_{e\in F}x_e}$（$x_e=\log w_e$），$\mathrm{Hess}_x\log Z=\mathrm{Cov}_\mu(X)\succeq0$ 是 Gram/PSD 恒等式（$X_e$ 为边指示、$\mu$ 为森林测度）；非对角元$$\frac{\partial^2\log Z}{\partial x_e\partial x_f}=-\frac{Q_{ef}}{Z^2},\qquad Q_{ef}=N_eN_f-N_{ef}Z,$$其中 $N_e=w_e\partial_{w_e}Z$、$N_{ef}=w_ew_f\partial^2_{w_ew_f}Z$；对角元为 $p_e(1-p_e)\ge0$。故 R2341-A 的 $Q$-形式恰是 $(U)$ 侧自由能的二阶变分，交叉引理是聚合曲率非负，$(L)$ 与 $(U)$ 共用同一曲率对象。顶点模型同形：$(\log Z)''=\mathrm{Var}(\vert S\vert)=\sum_{u,v}\mathrm{Cov}(X_u,X_v)$，即 U-2 所要求的 $p=2$ 平方和形态；树/Bethe 参照的交叉协方差为零，故插值的二阶余项恒为平方和，开放内容只在第一变分的符号。门：三角形上 $\mathrm{Hess}=\mathrm{Cov}$ 与非对角 $=-Q/Z^2$ 逐项残差 $0$。",
    r"**(v) 叶边非对角的分量归约（`PROVED` 加 $30/30$ 精确门）**：修正 R2345-A(ii) 的 $26$ 项读法。当两侧共享同一右因子时，由 $Q(X\otimes R)=g_R^2Q(X)+g_X^2Q(R)+2g_Xg_R\gamma_X\gamma_R$ 得$$B(X\otimes R,Y\otimes R)=g_R^2B(X,Y)+g_Xg_YQ(R)+g_R\gamma_R(g_X\gamma_Y+g_Y\gamma_X),$$右端后两项在 $Q(R)\succeq0$ 且各 $g,\gamma$ 分量非负（森林和自动满足）时显号非负。于是对 $G=G_1\sqcup G_2$、标记顶点 $w\in G_1$、$W_2$ 为 $G_2$ 的森林和，有$$M_{01}+M_{10}(G)=g_{W_2}^2\big(M_{01}+M_{10}\big)(G_1)+R_+,\qquad R_+\succeq0\ \text{若}\ Q(W_2)\succeq0,$$其中 $R_+$ 为 $g_{U_1}g_{V_1}Q(W_2)+g_{W_2}\gamma_{W_2}(g_{U_1}\gamma_{V_1}+g_{V_1}\gamma_{U_1})$ 与 $U_2,V_2$ 的同形项之和。故叶边非对角引理归约到标记顶点所在连通分量；R2345-A 的 $26$ 项只在一般相异右因子时存在，不构成分量归纳的障碍。门：`research/r2337/component_reduction2.py` 在 $30$ 组随机不相交并（$G_1$ 树、$G_2$ 森林、独立整重数 $0..2$）上恒等式残差 $0$、余项最小系数 $0$、$Q(W_2)$ 最小系数 $0$；落盘 `component_reduction2.json`（`n_bad 0`）。",
    r"**(vi) 状态与边界（`GAP`）**：$(U)$ 与 $(L)$ 均未证；$A$ 的平方积分形式是恒等式，不构成 $(U)$ 或 $(L)$ 的证明，端点 $\kappa_q$ 的 $(L)$ 义务不变。分量归约依赖 $Q(W_2)\succeq0$（另一分量的对角证书），是互归纳而非无条件。$\mathcal K$ 仍 `CONDITIONAL`，P1a 未达成；不得把 (i) 的平方积分读作 $(L)$ 的平方积分恒等式。",
    "",
]

REVIEW = [
    r"R2346 弧审稿结论（顶刊审稿人对抗审查，增量）。档次：退火率的平方积分重写、$\kappa_0=1/c$ 三阶接触与 $(L)$-$(U)$ 曲率词典，属结构性恒等式级增量；不含 $(U)$/$(L)$ 证明，期刊档次不变。硬伤清单：① $A=h-\kappa\psi$ 主要是把 R2335-A 的辅助量 $H$ 识别为二元熵，属重写而非新定理，偶次相消已由 R2335-A(i) 记录；② 2-jet 接触只钉住 $\kappa_0=1/c$，距 $\kappa_q\approx0.865$ 很远，对 $(U)$ 无直接推论；③ $Q=$ 曲率与 R2301-A(v) 的三矩恒等式同源，不能据此宣称两侧已统一证明；④ 分量归约的 $R_+\succeq0$ 依赖 $Q(W_2)\succeq0$，是互归纳而非无条件；⑤ Gram 恒等式只在三角形一例、符号检查只在 $P_3$ 与三角形上验，非全称门。升档路径：① 把 $\int\sinh^2$ 罚项与 R1238 的振荡预算联立，给 $H_q\le A$ 的逐图显式余量；② 在 $\kappa_0=1/c$ 邻域用三阶接触加单圈计数做局部 $(U)$ 定理；③ 若两轮无实质推进，按丙路径整理。改进以通过本审查为准。",
]

QUEUE_OLD_PREFIX = '当前队首（2026-11-07 轮末，R2341-A 后）'
QUEUE_NEW = r"当前队首（2026-11-07 轮末，R2346-A 后）：⓪ $(L)$ 侧交叉引理 ${\rm Cross}(U,e)=B(V_{U-e},V_{U/e})\succeq0$（R2341-A；R2346-A 已把不相交并通过 $R_+$ 归约到标记顶点所在连通分量，剩单连通分量与含圈边）；① $(U)$ 侧 $H_q\le h-2\kappa\int_0^{\log(c\kappa)}\sinh^2\frac t2\,dt$ 的逐图余量（R2346-A 给退火侧恒等式与 $\kappa_0=1/c$ 的三阶接触，缺淬火侧与端点）；② 窗口 $[\kappa_q-0.006373,\kappa_q]$ 上的单向斜率界 $H_q'\ge-\beta^*$，平均版无条件（R1238），缺 per-graph 转换；③ GAP-2/GAP-4 技术前置；④ $(L)$ 侧保留：$A_\Xi\succeq0$ 的标量闭式，$\vert U\vert=2$ 两项相消 $P(\varnothing,\{12\})+P(\{1\},\{2\})\succeq0$ 为唯一已知最小实例。"


def assemble(old, dl, db):
    lines = old.split('\n')
    starts = [i for i, l in enumerate(lines) if l.startswith('最新 R = R2345-A')]
    assert len(starts) == 1, starts
    i0 = starts[0]
    assert lines[i0 + 1] == ''
    assert lines[i0 + 2].startswith('结论：')
    assert lines[i0 + 3] == ''
    assert lines[i0 + 4].startswith('下一步：')
    lines = lines[:i0] + NEW0 + lines[i0 + 5:]
    tops = [i for i, l in enumerate(lines) if l == '## 6 严格下界机器']
    assert len(tops) == 1, tops
    j = tops[0]
    assert lines[j - 1] == ''
    lines = lines[:j] + RBODY + ["(Δ行 +%d, ΔB +%d)" % (dl, db)] + [''] + lines[j:]
    qs = [i for i, l in enumerate(lines) if l.startswith(QUEUE_OLD_PREFIX)]
    assert len(qs) == 1, qs
    lines[qs[0]] = QUEUE_NEW
    while lines and lines[-1] == '':
        lines.pop()
    lines = lines + [''] + REVIEW + ['']
    return '\n'.join(lines)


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
            raise SystemExit('odd dollar at line %d: %s' % (k, line[:80]))
    assert '最新 R = R2346-A' in new
    assert new.count('R2346-A') >= 3
    new.encode('utf-8').decode('utf-8')
    bdir = os.path.join(ROOT, 'logs', 'backups')
    os.makedirs(bdir, exist_ok=True)
    stamp = time.strftime('%Y%m%d_%H%M%S')
    bak = os.path.join(bdir, '随机图去环数_before_R2346_%s.md' % stamp)
    shutil.copy2(DOC, bak)
    tmp = DOC + '.tmp_r2346'
    with io.open(tmp, 'w', encoding='utf-8', newline='\n') as f:
        f.write(new)
    os.replace(tmp, DOC)
    print('backup', bak)
    print('lines %d -> %d (delta %+d)' % (n_old, n_old + dl, dl))
    print('bytes %d -> %d (delta %+d)' % (b_old, b_old + db, db))
    print('pipes', new.count('|'), 'cr', new.count('\r'),
          'tabs', new.count('\t'))


if __name__ == '__main__':
    main()
