# -*- coding: utf-8 -*-
"""R2332: unified-root diagnosis, Theorem E (strict), edge-level certificates,
induction framework, gates, and the precise remaining gap."""
import io
import os
import shutil

ROOT = r'D:\Users\15272\Desktop\AI4MATH'
DOC = os.path.join(ROOT, '随机图去环数.md')
BACKUP = os.path.join(ROOT, 'logs', 'backups', '随机图去环数_pre_r2332.md')

BLOCK = r'''
**R2332-A（统一根诊断：所有阻碍都来自 $\varepsilon$ 的边支撑坍缩；PROVED-新对象与定理，$\mathcal K$ 仍 `CONDITIONAL`）**：探针头 $\mathcal G=\mathcal B_{\rm gen}\in\mathbb N[z,m,t]$（§10.5 队首①），对象 = 每条边独立变量的边级多元环，量词 = 每个单项式、每个基类因子族、每对删缩分支，定义域 = 纯星图与其删缩闭包，状态 `PROOF_CANDIDATE`（新对象与定理已证、归纳最后一步未闭合）。
**R2332-A(i)（统一根；PROVED-诊断）**：R2281-A 的 Farkas 权 $w=(2,-2,-2,-2,2)$ 唯一暴露 $ne$；R2312-A(ii) 与 R2327-A(i) 把系数障碍全部定位于 $z_e$ 方向；R2331 弧的全部残余负项（$\varepsilon_1g_2$、$D_1g_2$、$\mathcal C(\mathcal E+\mathcal D)$、$A$ 的 $64$ 项负系数、宽 2 注入缺陷、低阶递推无解、$A$ 在独立重数下的交叉划分负对）无一例外是 $\varepsilon$ 与 $g\gamma$ 的跨因子配对。根因：统一权 $t$ 把不同边支撑的单项式坍缩到同一 $t$ 次数，制造伪相消；H4 $g_f\gamma_f-\varepsilon_f\succeq0$ 只在同因子内成立，跨因子时 $\varepsilon_1g_2$ 与 $g_1\gamma_2$ 的边支撑不同、无法相消。新对象为边级多元环 $\mathbb Z[w_e]$（每条终端边与每条 $U$ 边各一变量，指数 $0,1,2$ 以三进制编码）。
**R2332-A(ii)（定理 E；PROVED-符号恒等式）**：在 $\mathbb Z[w_e]$ 上对任意基类因子族（$g_f=1+\sum_i m_i^fw_{f,i}$、$\gamma_f=m_0^fm_2^fw_{f,0}w_{f,2}$、$\varepsilon_f=m_0^fm_1^fm_2^fw_{f,0}w_{f,1}w_{f,2}$、$P_f=G/g_f$、$c=GC=\sum_f\gamma_fP_f$）有$$T_{\rm c}=\sum_{f\ne f'}\gamma_f\gamma_{f'}P_fP_{f'}+\sum_f\big(\gamma_f^2+\gamma_f g_f-\varepsilon_f\big)P_f^2,$$且 $\gamma_f g_f-\varepsilon_f=m_0^fm_2^fw_{f,0}w_{f,2}\big(1+m_0^fw_{f,0}+m_2^fw_{f,2}\big)$ 是单项式级全正（$\varepsilon_f$ 与 $g_f-1$ 的 $m_1^fw_{f,1}$ 项精确相消）。故 $T_{\rm c}$ 在边级多元环上系数全正，**无需任何松弛或不等式估计**。门：`theorem_E.py`/JSON，$5$ 个单星、两星、三星共 $8$ 例 sympy 符号恒等式零残差、最小系数 $\ge1$。
**R2332-A(iii)（单边基例证书在边级多元环上复活；PROVED-符号）**：把 R2331-A(i) 的星因子换为边级多元形式后，八项分解形状不变，$A$（$63$ 项 min $1$）、$B-\Lambda$（$61$ 项 min $2$）、$\Lambda=2g_\mu g_\nu g_\lambda$（$64$ 项 min $2$）在 $12$ 个变量上逐单项式全正，且 $\mathcal G$、$Gw,Gs,ab,ac,bc,c^2$ 的配对恒等式全部成立（$\Lambda_{\rm factored}=2g_\mu g_\nu g_\lambda$）。同时 R2331-A(ii) 的 H5 由不等式升级为**恒等式**$$Gc-\sum_f\varepsilon_fP_f^2=\sum_f\big(g_f\gamma_f-\varepsilon_f\big)P_f^2\succeq_{\rm coeff}0.$$门：`edge_level_cert.py`/JSON 的 sympy 展开零残差。
**R2332-A(iv)（归纳框架；PROVED-恒等式）**：对任一 $U$-边 $h$，含 $h$ 的森林与 $H/h$ 的森林双射且三终端划分不变，故五类向量 $v(H)=v(H-h)+w_hv(H/h)$，二次型展开给$$T_{\rm c}(H)=Q(v_0)+w_h\,\mathrm{polar}(v_0,v_1)+w_h^2Q(v_1).$$基例 $U=\varnothing$ 由 (ii)，$Q(v_0),Q(v_1)$ 由边数归纳，$\mathrm{polar}(v_0,v_1)$ 由 (iii) 的单边基例证书（当 $v_0,v_1$ 共享公共基类因子族时）。三者为归纳闭合的全部承重件。
**R2332-A(v)（精确门）**：`edge_level_mtp.py`/JSON 在 $261$ 例纯星图（$n_{nt}\le5$、$U$ 含环、边数 $\le14$）上验证 $T_{\rm c}$ 的每个边级多元单项式系数全非负（零负例）；`polar_edge_level.py`/JSON 在 $184$ 例删缩分支上验证 $\mathrm{polar}$ 全系数非负（零负例）；`genfunc_positivity.py`/`genfunc_numeric.py` 的 $3^k$ 系数门与 $120$ 例独立重数门不变；`A_general_edge.py`/JSON 给反例侧。
**R2332-A(vi)（剩余缺口的精确形式；GAP）**：$\mathrm{polar}(v_0,v_1)$ 中 $v_0,v_1$ 只在「$H$ 的其它 $U$ 边已全部删缩」时才共享公共基类因子族；一般分支里公共结构是含 $U$ 边的广义因子，其 $W_f=\varepsilon_f(g_f-1)$ 不成立（合并块 $g_{uv}=g_ug_v-({\rm 交叉项})$ 带负项），故 (iii) 的证书不能逐分支施用。`A_general_edge.py` 在独立重数下对 $n=3$ 的任意块划分对给 $5/16$ 个负 $A$（`min=-2$），`ne_injection.py` 的精确 $(n,e)\to$ 正格规则在 $183\,474$ 个负对上覆盖 $135\,767$、碰撞 $1\,563$；二者共同确认「跨分支整体相消」不可绕过。$\mathcal K$ 仍 `CONDITIONAL`，P1a 未达成，$(U)$ 未动；禁止把 $261$/$184$ 例门或定理 E 读作 $\mathcal K$ 已闭合。
'''

REVIEW = ('R2332 弧审稿结论（顶刊审稿人对抗审查，增量）。档次：把所有反复出现的 '
          '负项、注入碰撞与递推失败统一归因于 $\\varepsilon$ 的边支撑坍缩，并在边级多元环上 '
          '给出无松弛的定理 E 与单边基例证书，属机制级突破；若 (vi) 缺口闭合则 MTP 与 '
          '$\\mathcal K$ 同时成立、$(L)$ 半边完成，可升 Q1，当前 P1a 未解、期刊档次不变（二区）。'
          '硬伤清单：① 定理 E 只对基类因子族（每条边触终端）成立，一般图的广义因子不满足 '
          '$W_f=\\varepsilon_f(g_f-1)$；② (iii) 的证书是符号级有限比较，须落盘全多项式供独立复算；'
          '③ (iv) 的归纳在「其它 $U$ 边未删缩」的分支上不闭合，不得把 $184$ 例门当作该步证明；'
          '④ (v) 的 $261$ 例是有限门，禁写成定理；⑤ (vi) 的碰撞与未覆盖数是规则依赖读数，'
          '不是「注入不存在」的证明；⑥ 特化 $w_e=t$ 虽保持系数非负，但不得由此循环读出 '
          '$\\mathrm{MTP}_{\\rm star}$ 的一般证明。升档路径：① 把 (iii) 的单边基例证书推广到 '
          '含 $U$ 边的广义因子（关键是合并块的 $g_{uv}$ 负交叉项相消）；② 或构造跨分支的 '
          '容量分配双射；③ 二者失败则回 $\\partial\'$ 与紧化边界。改进以通过本审查为准，'
          '不以数值吻合或与证书一致为准。\n')


def rep(s, old, new, label):
    n = s.count(old)
    assert n == 1, '%s: %d occurrences' % (label, n)
    print(label, 'OK', flush=True)
    return s.replace(old, new, 1)


def main():
    shutil.copy2(DOC, BACKUP)
    with io.open(DOC, 'r', encoding='utf-8', newline='') as f:
        txt = f.read()
    before_lines, before_bytes = txt.count('\n'), len(txt.encode('utf-8'))

    # insert the new R block AFTER the R2331-A diff line
    anchor = '(Δ行 +30, ΔB +29625)\n'
    assert txt.count(anchor) == 1
    txt = rep(txt, anchor, anchor + BLOCK.lstrip('\n') + '\n', 'R2332 block')

    txt = rep(txt,
              '最新 R = R2331-A：',
              '最新 R = R2332-A（统一根：所有阻碍来自 $\\varepsilon$ 的边支撑坍缩；边级多元环上定理 E 与单边基例证书已证，$\\mathcal K$ 仍 CONDITIONAL）。上一里程碑 R2331-A：',
              '0.0 latest')
    txt = rep(txt,
              '结论：单边基例由 `OPEN` 升 `PROVED`，两类双边缘混合项同步闭合；$\\mathcal K$ 仍 `CONDITIONAL`，由八项同型引理压缩为纯星图多元全正性 $\\mathrm{MTP}_{\\rm star}$，再压缩为 $\\mathcal B_{\\rm gen}\\in\\mathbb N[z,m,t]$（(xiv) 的精确因式分解、单因子基例由 H4 无条件得证、$3^k$ 系数门 $k\\le4$ 零负例）；P1a 未达成，$(U)$ 未动。',
              '结论：单边基例与两类混合项 `PROVED`；R2332-A 把所有残余负项统一归因于 $\\varepsilon$ 的边支撑坍缩，并在每边独立变量的环上给出无松弛的定理 E 与三张证书；$\\mathcal K$ 仍 `CONDITIONAL`，唯一承重缺口为「含 $U$ 边的广义因子上 $\\mathrm{polar}(v_0,v_1)$ 的跨分支整体相消」；P1a 未达成，$(U)$ 未动。',
              '0.0 conclusion')
    txt = rep(txt,
              '下一步（唯一）：① 用树形 DP 转移矩阵证 $\\mathcal C(\\mathcal E+\\mathcal D)\\preceq(\\mathcal A+\\mathcal G)(\\mathcal B+\\mathcal G)+\\mathcal C\\mathcal G$（两轮内）；② 补平行非终端边拓扑；',
              '下一步（唯一）：① 把 R2332-A(iii) 的单边基例证书推广到含 $U$ 边的广义因子（合并块 $g_{uv}=g_ug_v-\\text{交叉项}$ 的负项相消）；② 或构造跨分支容量分配双射（两轮内）；',
              '0.0 next')
    txt = rep(txt,
              '当前队首（2026-11-06，R2331-A 后）：① 用树形 DP 转移矩阵证 (xiv) 的 $\\mathcal C(\\mathcal E+\\mathcal D)$ 被正部吸收，再用 Kronecker 替换完成独立重数推广（两轮内）；② 补平行非终端边 $h,g$ 的拓扑；',
              '当前队首（2026-11-06，R2332-A 后）：① 把边级多元环上的定理 E 与单边基例证书推广到广义因子（含 $U$ 边），关键是合并块的负交叉项相消；② 或构造跨分支容量分配双射（两轮内）；③ 补平行非终端边拓扑；',
              '10.5 queue')
    txt = rep(txt, '参考文档对齐（qwen3.8max 调研成果',
              REVIEW + '参考文档对齐（qwen3.8max 调研成果', '11.6 review')

    dl = txt.count('\n')-before_lines
    db = len(txt.encode('utf-8'))-before_bytes
    diff = '(Δ行 +%d, ΔB +%d)' % (dl, db)
    # append diff to the new block (its last line)
    txt = rep(txt,
              '禁止把 $261$/$184$ 例门或定理 E 读作 $\\mathcal K$ 已闭合。\n',
              '禁止把 $261$/$184$ 例门或定理 E 读作 $\\mathcal K$ 已闭合。\n' + diff + '\n',
              'R2332 diff')
    with io.open(DOC, 'w', encoding='utf-8', newline='') as f:
        f.write(txt)
    with io.open(DOC, 'r', encoding='utf-8', newline='') as f:
        chk = f.read()
    print('VERIFY lines=%d bytes=%d pipes=%d odd_dollars=%d CR=%d' % (
        chk.count('\n'), len(chk.encode('utf-8')),
        sum(1 for l in chk.split('\n') if '|' in l),
        sum(1 for l in chk.split('\n') if l.count('$') % 2), chk.count('\r')))
    print('DIFF', diff, 'from', before_lines, before_bytes)


if __name__ == '__main__':
    main()
