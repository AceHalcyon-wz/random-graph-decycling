# -*- coding: utf-8 -*-
"""R2331 document update: one R block, in-place replacement of the 0.0 state
block, queue-head swap, one retraction line, one adversarial-review block.
Atomic: backup -> read/modify/write with io.open(newline='') -> verify.
"""
import io
import os
import shutil

ROOT = r'D:\Users\15272\Desktop\AI4MATH'
DOC = os.path.join(ROOT, '随机图去环数.md')
BACKUP = os.path.join(ROOT, 'logs', 'backups', '随机图去环数_pre_r2331.md')

R_BLOCK = r'''
**R2331-A（单非终端边基例的显式系数证书与混合项的双边缘全正展开；PROVED 加 PROOF_CANDIDATE）**：探针头：$\mathcal G=C_h(\mu,\nu;F)\succeq_{\rm coeff}0$（取自 §0.0 下一步①与 §10.5 队首①），对象 = 基类因子模型的类级多项式与 R2329-A(i) 的混合项 $D_{h,g}$，量词 = 每对非负整数重数向量、每个公共基类因子族 $F$、每个 $t$-系数，定义域 = 三终端互异、每条边触终端的多重图加非终端--非终端边，状态：单边基例 `PROVED`（独立复核支持）、双边缘 $D$ 证书 `PROOF_CANDIDATE`；$\mathcal P_1$ = 显式非负系数证书，$\mathcal P_2$ = 与一般 $H$ 的混合项接口。
**R2331-A(i)（八项分解恒等式；PROVED）**：记 $G=\prod_{f\in F}g_f$、$P_f=G/g_f$，$a,b,c,w,s$ 为 $F$ 的单连接子与双连接子多项式，$g_\mu=1+\vert\mu\vert t$、$g_\nu=1+\vert\nu\vert t$、$g_\lambda=1+(\vert\mu\vert+\vert\nu\vert)t$。则$$C_h=A\,G^2+B\,Gc+\Lambda\big[ab+ac+bc+c^2-G(w+s)\big],\qquad\Lambda=2g_\mu g_\nu g_\lambda,$$$A,B\in\mathbb Z[\mu,\nu,t]$ 为显式多项式（$63$ 与 $107$ 个单项）。机制：对 $F\cup\{\mu,\nu\}$ 与 $F\cup\{\mu+\nu\}$ 用因子卷积 $G'=Gg$、$a'=ag+G\alpha$、$b'=bg+G\beta$、$c'=cg+G\gamma$、$w'=wg+G\varepsilon$、$s'=gs+a(\beta+\gamma)+b(\alpha+\gamma)+c(\alpha+\beta)$ 展开 $C_h=X_0Y_1+X_1Y_0-n_0Z_1-n_1Z_0$；$s'$ 中曾出现的因子 $2$ 是双重计数，由 R2330-A(ii) 锚点排除。门：`research/r2331/base_edge_cert.py` 与 `base_edge_cert.json`，sympy 1.14 零残差；R2330-A(ii) 的 $C_h=2t^2(t+1)(9t^2+8t+2)$、$T_0=t^2(t+1)^2(3t+1)^2$、$T_1=3t^2(t+1)(3t+1)$ 三式逐项残差 $0$。
**R2331-A(ii)（三条逐因子恒等式；PROVED）**：任一基类因子（星 $(m_0,m_1,m_2)$ 或终端束）满足 $W_f:=\alpha_f\beta_f+\alpha_f\gamma_f+\beta_f\gamma_f=\varepsilon_f(g_f-1)$ 与 $g_f\gamma_f-\varepsilon_f\succeq_{\rm coeff}0$（星给 $m_0m_2t^2(1+(m_0+m_2)t)$，束给 $0$ 或 $mt$）；配 $P_fP_{f'}=GP_{ff'}\ (f\ne f')$ 与 $GP_f=g_fP_f^2$ 得 $ab+ac+bc=Gs+\sum_fW_fP_f^2$、$Gw=\sum_f\varepsilon_fg_fP_f^2$，故$$ab+ac+bc+c^2-G(w+s)=c^2-\sum_f\varepsilon_fP_f^2,\qquad\sum_f\varepsilon_fP_f^2\preceq_{\rm coeff}Gc.$$门：`base_edge_certificate.py`/JSON，$125$ 组符号星与束零失配，$240$ 组随机 $F$ 上两恒等式与 $\preceq$ 零违例。
**R2331-A(iii)（证书闭合；PROVED）**：$A\succeq_{\rm coeff}0$（$63$ 项，最小系数 $1$）、$B-\Lambda\succeq_{\rm coeff}0$（$61$ 项，最小系数 $2$）、$\Lambda\succeq_{\rm coeff}0$，故$$C_h=AG^2+BGc+\Lambda c^2-\Lambda\sum_f\varepsilon_fP_f^2\succeq_{\rm coeff}AG^2+(B-\Lambda)Gc+\Lambda c^2\succeq_{\rm coeff}0.$$独立路径：`base_edge_verify.py`/JSON 用全 $2^m$ 森林枚举在 $18/18$ 例上逐项零残差、$800$ 组对抗搜索零负系数；独立 Review Worker（新上下文、证据包齐备、结论支持）复核 H1--H5 并确认无致命硬伤。故 R2330-A(v) 的单边基例由 `OPEN` 升 `PROVED`，$\mathcal K\Longleftarrow D_{h,g}\succeq_{\rm coeff}0$ 成为唯一承重件。
**R2331-A(iv)（混合项的双边缘全正展开；PROOF_CANDIDATE）**：对 $H$ 恰有两条非终端边，$D_{h,g}=\mathrm{polar}(v((H-g)-h),v((H/g)/h))+\mathrm{polar}(v((H/g)-h),v((H-g)/h))$。在抽象六聚合量 $(G,a,b,c,w,s)$ 与全部星重数、$t$ 上展开：共享端点情形 $679$ 个单项、最小系数 $1$、零负项（两分项各有 $24$ 与 $8$ 个负单项）；不共享情形 $10\,309$ 个单项、最小系数 $2$、零负项（两分项各有 $366$ 与 $104$ 个负单项）。故两分项的高阶负项在 $D$ 中精确相消，且因六聚合量对任意 $F$ 系数非负，$D_{h,g}\succeq_{\rm coeff}0$ 在这两类基例上由有限精确整数比较给出。门：`D_hg_probe.py`/`D_hg_four.py` 与同名 JSON；`D_hg_brute.py`/JSON 用全 $2^m$ 森林枚举在 $40$ 例（两类各半）上验证递推 $C_h=C_h(H-g)+t^2C_h(H/g)+tD$ 零残差、$C_h\succeq0$ 与 $D\succeq0$ 各 $40/40$、共享类因子公式 $20/20$ 零残差。
**R2331-A(v)（残余缺口的精确形式；GAP）**：(iv) 只覆盖 $H$ 恰有两条非终端边；$H$ 含第三条非终端边 $k$ 时 $D_{h,g}(H)$ 的四个图仍含 $k$，按 R2329-A(i) 再展开给出三阶交叉项 $E_{h,g,k}$，其一般正性未证。$\mathcal K$ 仍为 `CONDITIONAL`，唯一承重件现为「各阶交叉项在抽象因子坐标下的全正系数展开」；P1a 未达成，$(U)$ 未动。禁止把 (iii) 或 (iv) 读作 $\mathcal K$ 已闭合；$A,B-\Lambda$ 与 (iv) 的两张展开是有限精确整数比较，证书已落盘。
__DIFF__
'''

REVIEW = r'''
R2331 弧审稿结论（顶刊审稿人对抗审查，增量）。档次：把 $\mathcal K$ 的归纳基例从有限门升为无条件定理，并给出混合项在双边缘基例上的有限精确证书与「两分项负项精确相消」的显式载体，属证明完成级增量；若各阶交叉项同法闭合则 $\mathcal K$ 闭合、$(L)$ 半边成立，可升 Q1，当前 P1a 未解、期刊档次不变（二区）。独立复核：Review Worker 新上下文复核 H1--H5 结论「支持」，确认无循环论证；非致命事项六条列于下。硬伤清单：① 八项分解依赖卷积律 $s'$ 的组合证明（$P_fP_{f'}=GP_{ff'}$ 与 $Q$ 减项的逐项对应）须写入正文，不得只引锚点；② $A$ 与 $B-\Lambda$ 的 $63+61$ 个整系数须落盘并由独立引擎复算（已落 `base_edge_coeffs.json`）；③ R2330-A(ii) 锚点与 $18$ 例暴力对撞只验公式，不替代 H2--H5 的纸面证明；④ $F$ 为空、束因子 $\varepsilon_f=0$、重数为 $0$ 的退化情形须逐一写明；⑤ (iv) 的两张展开只覆盖两条非终端边，禁止外推；⑥ 平行非终端边 $h,g$ 未被 (iv) 覆盖，须单独判定。升档路径：① 给 $A,B-\Lambda$ 与 (iv) 展开的组合（计数）解释以去掉有限比较；② 证三阶及以上交叉项 $E_{h,g,k}$ 的全正展开；③ 补平行边与更多非终端边拓扑。改进以通过本审查为准，不以数值吻合或与证书一致为准。
探针协议配额（五对象源逐字替换，统一映射 森林换伪森林、边权换 $t$、图换 2-核、圈换环、层换剖面、余维换壳层）：(1) shifted symplectic 结构（代数几何，最不像）——派生栈换 $\mu$ 桶分次模、闭 $2$-形式换二次型 $Q$、非退化换 Gram 行列式；失效在第 2 步，$\Phi$ 惯性 $(2,2,1)$ 使虚基本类只给整体 Euler 数而非逐壳正性。(2) 离散 Morse 理论（组合，最不像）——Morse 匹配换度级注入、临界胞腔换紧桶、塌缩换 $\mu$-混合移动；失效在第 3 步，R2314-A(iii) 已证保桶塌缩不改紧桶计数，塌缩后仍是重言式。(3) loop series 与高阶项精确相消（概率，最不像）——圈换非终端边回路、修正换 $t$ 幂、树图换基类；合法，(iv) 的 $679$ 与 $10\,309$ 项全正正是该形态，两分项 $24/8$ 与 $366/104$ 个负单项在求和中精确相消。(4) Schur 补与算子单调性（分析）——分块换 $z_e$ 方向劈裂、Schur 余换 $T_{\rm c}(Pz)$；失效在第 2 步，$P$ 幂等且 $\Phi$ 秩亏 1，Schur 余退化。(5) Witt 群与 Hasse--Minkowski 不变量（数论，最不像）——位换 2-点割界面、局部不变量换块上剖面、Hilbert 符号换 $\Phi$ 符号差；失效在第 1 步，块割分解是张量粘合而非平坦局部化。五个失效点（整体 Euler 而非逐壳、保桶塌缩重言、高阶相消载体、秩亏 Schur 余、带内积的局部--整体群）指向同一构件：分次桶级 Gram 对应范畴 $\mathcal G_G$ 上的逐壳符号证书；本轮把它实现为「因子卷积加抽象六聚合量的系数正性」，L3 普适性闸由 $\mathcal K$（单边基例）与 $D$（混合项）两个子问题同时实例化。
'''

RETRACTION = ('撤回（R2331-A）：R2330-A(v) 与 §0.0 的「单边基例仍为 `OPEN`」作废，'
              '改为 `PROVED`（R2331-A(iii) 显式证书并经独立复核）；R2330-A(iv) 的 '
              '$295$ 组门与四个子例保留为交叉验证，不作证明。\n')

OLD_LATEST = ('最新 R = R2330-A：**基类因子模型的类级精确公式（含重数）与单非终端边基例的显式多项式化**：'
              '$e=G(W+AB+AC+BC-Q)$、$T_{\\rm c}=G^2(C^2+C+Q-W)$，修复两星模型对 $e$ 的 '
              '$6t^4$ 过计；单边基例归约为显式多项式 $C_h(\\mu,\\nu;F)\\succeq_{\\rm coeff}0$，门 '
              '$295$ 组零负例并给出四个子例。$\\mathcal K$ 仍为 `CONDITIONAL`；P1a 未达成；$(U)$ 未动。')
NEW_LATEST = ('最新 R = R2331-A：**单非终端边基例 $C_h(\\mu,\\nu;F)\\succeq_{\\rm coeff}0$ 的显式系数证书**：'
              '八项分解 $C_h=AG^2+BGc+\\Lambda[ab+ac+bc+c^2-G(w+s)]$ 配 '
              '$W_f=\\varepsilon_f(g_f-1)$、$g_f\\gamma_f\\succeq\\varepsilon_f$ 给 '
              '$C_h=AG^2+BGc+\\Lambda c^2-\\Lambda\\sum_f\\varepsilon_fP_f^2\\succeq AG^2+(B-\\Lambda)Gc+\\Lambda c^2\\succeq0$；'
              '$A$（$63$ 项 min $1$）、$B-\\Lambda$（$61$ 项 min $2$）、$\\Lambda=2g_\\mu g_\\nu g_\\lambda$ '
              '为有限精确证书，经独立复核支持。混合项 $D_{h,g}$ 在两条非终端边的两类基例上给 '
              '$679$ 与 $10\\,309$ 项全正展开。')

OLD_CONCL = ('结论：单非终端边基例已代数化（每个 $(\\mu,\\nu;F)$ 一条显式多项式），两星过计告警已关闭；'
             '$\\mathcal K$ 无一般证明，P1a 未达成。')
NEW_CONCL = ('结论：单边基例由 `OPEN` 升 `PROVED`；$\\mathcal K$ 仍 `CONDITIONAL`，唯一承重件改为'
             '「各阶删除--收缩交叉项在抽象因子坐标下的全正系数展开」（三阶及以上未证）；'
             'P1a 未达成；$(U)$ 未动。')

OLD_NEXT = ('下一步（唯一）：① 对 (iii) 的显式多项式做纸面系数分解（按 $F$ 与 $\\mu,\\nu$ 支撑分层；两轮内）；'
            '② 若①两轮无纸面推进，回 $\\partial\'$ 与紧化边界；③ 低优先：$(U)$ 的 F24 余项定号、'
            'Cao 条件化 $\\theta$、$\\bar\\pi$ 与 $\\mathcal D$。')
NEW_NEXT = ('下一步（唯一）：① 证三阶交叉项 $E_{h,g,k}$ 的全正展开并补平行非终端边拓扑（两轮内）；'
            '② 若①两轮无纸面推进，回 $\\partial\'$ 与紧化边界；③ 低优先：$(U)$ 的 F24 余项定号、'
            'Cao 条件化 $\\theta$、$\\bar\\pi$ 与 $\\mathcal D$。')

OLD_QUEUE = ('当前队首（2026-11-06，R2330-A 后）：① 证单边基例的显式多项式 '
             '$C_h(\\mu,\\nu;F)\\succeq_{\\rm coeff}0$（按支撑集与公共因子类型分层；两轮内）；'
             '② 证混合项 $D_{h,g}\\succeq_{\\rm coeff}0$，再按 R2329-A(i) 的边数归纳闭合 '
             '$C_h\\succeq0$；③ 若①②两轮无纸面推进，回 $\\partial\'$ 与紧化边界；'
             '④ 低优先：$(U)$ 的 F24 余项定号、Cao 条件化 $\\theta$、$\\bar\\pi$ 与 $\\mathcal D$。'
             '两项两轮无实质推进则回到 $(L)$ 的层熵律。历史分层路线保留如下，不再作为主攻。')
NEW_QUEUE = ('当前队首（2026-11-06，R2331-A 后）：① 把 R2331-A(iv) 的因子卷积证书推广到三阶及以上'
             '删除--收缩交叉项 $E_{h,g,k}$，并补平行非终端边 $h,g$ 的拓扑（两轮内）；'
             '② 若①两轮无纸面推进，回 $\\partial\'$ 与紧化边界；'
             '③ 低优先：$(U)$ 的 F24 余项定号、Cao 条件化 $\\theta$、$\\bar\\pi$ 与 $\\mathcal D$；'
             '④ 两项两轮无实质推进则回到 $(L)$ 的层熵律。历史分层路线保留如下，不再作为主攻。')

ANCHOR_R = '\n### 2.2 $(L)$ 的七个等价投影（同一标量）\n'
ANCHOR_RETRACTION = '\n### 11.3 口径与实现踩坑（D 表精简）\n'
ANCHOR_REVIEW = '\n## 12 当前状态、依赖地图与下一步\n'


def main():
    os.makedirs(os.path.dirname(BACKUP), exist_ok=True)
    shutil.copy2(DOC, BACKUP)
    with io.open(DOC, 'r', encoding='utf-8', newline='') as f:
        txt = f.read()
    orig_lines = txt.count('\n')
    orig_bytes = len(txt.encode('utf-8'))

    def one_replace(s, old, new, label):
        n = s.count(old)
        assert n == 1, '%s: expected 1 occurrence, got %d' % (label, n)
        print(label, 'OK', flush=True)
        return s.replace(old, new, 1)

    txt = one_replace(txt, OLD_LATEST, NEW_LATEST, '0.0 latest')
    txt = one_replace(txt, OLD_CONCL, NEW_CONCL, '0.0 conclusion')
    txt = one_replace(txt, OLD_NEXT, NEW_NEXT, '0.0 next')
    txt = one_replace(txt, OLD_QUEUE, NEW_QUEUE, '10.5 queue')
    txt = one_replace(txt, ANCHOR_R, R_BLOCK + ANCHOR_R, 'R block')
    txt = one_replace(txt, ANCHOR_RETRACTION,
                      '\n' + RETRACTION + ANCHOR_RETRACTION, '11.2 retraction')
    txt = one_replace(txt, ANCHOR_REVIEW, REVIEW + ANCHOR_REVIEW, '11.6 review')

    new_lines = txt.count('\n')
    new_bytes = len(txt.encode('utf-8'))
    diff = '(Δ行 +%d, ΔB +%d)' % (new_lines - orig_lines, new_bytes - orig_bytes)
    txt = one_replace(txt, '__DIFF__', diff, 'diff marker')
    with io.open(DOC, 'w', encoding='utf-8', newline='') as f:
        f.write(txt)

    # verify
    with io.open(DOC, 'r', encoding='utf-8', newline='') as f:
        chk = f.read()
    assert chk.count('R2331-A') >= 7, 'R block missing'
    assert chk.count('__DIFF__') == 0
    assert '\r' not in chk, 'CR found'
    pipes = sum(1 for line in chk.split('\n') if line.count('|') > 0)
    dollars = sum(1 for line in chk.split('\n') if line.count('$') % 2 != 0)
    print('VERIFY lines=%d bytes=%d pipes_lines=%d odd_dollar_lines=%d' % (
        chk.count('\n'), len(chk.encode('utf-8')), pipes, dollars))
    print('DIFF', diff)


if __name__ == '__main__':
    main()
