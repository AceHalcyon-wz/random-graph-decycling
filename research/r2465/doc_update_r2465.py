#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
research/r2465/doc_update_r2465.py

按 AGENT.md §0.1-§0.5 更新权威文档：
  1) 追加一个 R 块 R2465-A 到 §2.4 末（锚点 [S2.5] 之前）
  2) 原位替换 §0.0 唯一状态块
  3) 替换 §10.5 队首行
  4) 在 §11.2 追加六条勘误
先 shutil.copy2 备份，再单次原子写；写后做四查与美元符配平检查。
"""
import io, os, shutil, hashlib, datetime, sys

DOC = '随机图去环数.md'
BK = 'logs/backups'
os.makedirs(BK, exist_ok=True)

# ---------- 备份 ----------
src = io.open(DOC, 'rb').read()
h = hashlib.sha256(src).hexdigest()
tag = datetime.datetime.now().strftime('%Y-%m-%d_%H%M%S')
bpath = os.path.join(BK, 'decycling_pre_r2465_%s.md' % tag)
shutil.copy2(DOC, bpath)
assert io.open(bpath, 'rb').read() == src, 'backup mismatch'
print('backup %s sha256 %s bytes %d' % (bpath, h[:16], len(src)))

txt = src.decode('utf-8')
lines = txt.split('\n')
n0, b0 = len(lines), len(src)


def find_unique(prefix):
    idx = [i for i, l in enumerate(lines) if l.startswith(prefix)]
    assert len(idx) == 1, 'anchor not unique: %r -> %s' % (prefix, idx)
    return idx[0]


# ---------- 1) R2465-A 块 ----------
R_BLOCK = r"""[R2465-A]
object=桶级 $\tau_\alpha$ 的串约化 Tutte 型展开恒等式、串约化核归纳归约、骨架表证书与 theta 族闭式；附六条归档勘误。
exact=(i) 串约化展开（PROVED，纸面证明加双引擎门）：设 $\alpha$ 为无自环边多重集（每边重数 $\le2$），终端 $u,v,w$ 互异；顶点称特殊当且仅当它是终端或度 $\ne2$；段为极大「内点全为非特殊顶点」的路径（可为闭链，两端可重合）；骨架 $\bar\alpha$ 在特殊顶点集上每段一条边，段 $\sigma_i$ 长 $L_i$。则
  exact+=$\tau_\alpha=\sum_{S\subseteq E(\bar\alpha)}\tau_{\bar\alpha-S}\prod_{i\in S}\bigl(2^{L_i}-2\bigr)=\sum_{A\subseteq E(\bar\alpha)}\tau_A\prod_{e\notin A}\phi(L_e)$，其中 $\phi(L)=2^L-2$，$\tau_A$ 为骨架子多重图 $A$ 的 $\tau$。
  exact+=证明要点：含混合段的圈不存在——段内点度 2 迫使整段入圈，与混合矛盾；终端连通性只由满段决定（终端不落段内）。故分裂与「混合段集 $S$ 的 $\prod(2^{L_i}-2)$ 种混合着色 $\times$ $\bar\alpha-S$ 的分裂」双射且 $\Phi_{\mathrm{cl}F,\mathrm{cl}G}$ 保持。长度 1 的段给 $\phi(1)=0$ 自动消失；闭链段在骨架上给自环，骨架含自环时 $\tau=0$，与展开一致。
exact=(ii) 随机簇读法（PROVED）：$\tau_\alpha$ 是骨架子多重图格上函数 $A\mapsto\tau_A$ 的随机簇变换，边活性 $\phi(L_e)$；即 $\tau_\alpha$ 是段变量 $x_e=2^{L_e}-2$ 的多项式，系数恰为骨架各子多重图的 $\tau$。
exact=(iii) 归纳归约（PROVED）：$\tau_\alpha\ge0$ 对一切 $\alpha$ 成立 $\iff$ 对一切串约化 $\beta$（无非终端度 2 顶点）成立。若 $\alpha$ 非串约化则某段 $L_i\ge2$，故每项 $\vert E(\bar\alpha-S)\vert<\vert E(\alpha)\vert$，按边数归纳闭合。门：串约化核 1888 例零负，最小 $\tau=0$。
exact=(iv) 骨架表证书（PROVED）：固定骨架 $\bar\alpha$（$k$ 条边）的 $2^k$ 项表 $\{\tau_{\bar\alpha-S}\}$ 全非负 $\Rightarrow$ 该骨架上任意段长的无限族 $\tau_\alpha\ge0$。这把有限门升为无限族，是本条的主要机制增量。门：120 个随机骨架的表 120/120 全非负。
exact=(v) theta 族闭合（PROVED）：theta(4,4,4) 全 $990$ 个有序终端三元组归为 $54$ 个骨架类，$54/54$ 类的系数表零负项。主类（每路恰一终端且均非分支点）的骨架为 $K_{2,3}$，$16$ 个非零系数全正。
  exact+=显式闭式（$s,t$ 为分支点，$u\in P_1$、$v\in P_2$、$w\in P_3$；$x_0=2^{d(s,u)}-2$、$x_1=2^{d(u,t)}-2$、$x_2=2^{d(s,v)}-2$、$x_3=2^{d(v,t)}-2$、$x_4=2^{d(s,w)}-2$、$x_5=2^{d(w,t)}-2$）：
  exact+=$\tau=4\bigl[1+x_2(1+x_1)(1+x_5)+x_3(1+x_0)(1+x_4)+x_2x_3(3+x_0+x_1+x_4+x_5)\bigr]+2x_2x_3(x_0x_4+x_1x_5)$，系数全正；对 $u\leftrightarrow w$ 对称、对 $v$ 不对称，与 $\Phi$ 形式逐项吻合；318 个 theta 实例零失配。
exact=(vi) 新坐标（PROVED）：$\tau_\alpha=2\bigl[\#\{(F,G)\in\mathcal S_\alpha:\mathrm{cl}F\in\{b,c\},\ v\nsim_Gw\}-\#\{(F,G)\in\mathcal S_\alpha:\mathrm{cl}F=n,\ v\sim_Gw\}\bigr]$，两侧分裂集不相交（与 R2448-A 的 $B\subseteq A$ 形式不同）；正侧只依赖「$w$ 在 $F$ 中恰与 $u,v$ 之一连通」。门：400 桶零残差，转置形式与 $u\leftrightarrow w$ 形式同为零残差。
exact=(vii) 勘误（§11.2 同步六条）：R2449-A(i) 的 $\mathrm{cl}=e$ 分支漏挂枝因子；R2450-A(ii) 单加倍边合法分裂数为 2；R2456-A(i) 两处显示式因子 2 应删；R2455-A(i) Petersen 非零无序三元组 44 应为 90；R2456-A(iv) $C_6$ 耳 $(0,2,2)$ 最大值 48 应为 88；R2455-A(ii) $\theta(2,2,2)$ 加中位点弦的读数按其标号应为 5 点 7 边图上 10 个无序三元组全非零、取值 $\{60,64,72\}$。
gate=research/r2465/tau_engine.py（400 桶五恒等式零残差；判别性 control 拒 200 个故意错解）；research/r2465/series_expansion.py（串约化展开 238 例双引擎零残差；串约化核 1888 例零负；骨架表 120/120 全非负）；research/r2465/theta_family.py（森林修正式 800 例零失配；theta 骨架 54 类零负；$K_{2,3}$ 表 16 项零负；theta 闭式 318 例零失配）；research/r2465/engine_validation.py、research/r2465/engine_validation2.py、research/r2465/petersen_vs_prism.py（耳族与 Petersen 读数复核）；decycling_results/finiten/r2465_series_expansion.json。
status=PROVED;COMPUTATIONALLY_VERIFIED;GAP。
residual=(iii) 把桶级义务从「一切 $\alpha$」压到「串约化核」，但核仍含全部 3-正则图（$3n/2\le\vert E\vert\le2n-2$），ER 尺度不因此闭合；(iv) 的证书条件与「骨架各子多重图 $\tau\ge0$」等价，故不是独立捷径而是有限门到无限族的放大器；theta 族已闭，2-连通圈秩 2 族仍含哑铃与 figure-eight（由 R2461-A 割点转移覆盖）；$\mathcal K$、$(U)$、$(L)$、P1a 均未证。
"""

i_s25 = find_unique('[S2.5] ')
newlines = lines[:i_s25] + R_BLOCK.rstrip('\n').split('\n') + lines[i_s25:]
lines = newlines

# ---------- 2) §0.0 状态块 ----------
i_s00 = find_unique('[S0.0] ')
i_s01 = find_unique('[S0.1] ')
new_s00 = [
 "object=最新 R = R2465-A。P1a 未达成；$(U)$、$(L)$ 均未证；$\\mathcal K$ 仍 CONDITIONAL。",
 "object=主靶：桶级 $\\tau_\\alpha\\ge0$ 的非单射论证；R2465-A 给出串约化 Tutte 型展开，把义务从「一切 $\\alpha$」压到「串约化核」，并给骨架表证书（有限表 $\\Rightarrow$ 无限族）与 theta 族闭式；与 $\\delta_{\\rm H}=o(n/\\log n)$（R2240-A）并列；$(U)$ 侧为 GAP-4／GAP-2。",
 "object=桶级前沿（R2465-A）：$\\tau_\\alpha=\\sum_{S\\subseteq E(\\bar\\alpha)}\\tau_{\\bar\\alpha-S}\\prod_{i\\in S}(2^{L_i}-2)$（238 例双引擎零残差）；归纳归约到串约化核（1888 例零负）；theta 骨架 54 类系数表零负，$K_{2,3}$ 主类 16 项系数全正并给显式闭式（318 例零失配）；新坐标 $\\tau_\\alpha=2[\\#\\{\\mathrm{cl}F\\in\\{b,c\\},v\\nsim_Gw\\}-\\#\\{\\mathrm{cl}F=n,v\\sim_Gw\\}]$ 两侧不相交。",
 "object=已证／已否（前沿）：R2465-A 串约化展开与 theta 闭式、R2464-A 后缀映射单射与纯移动 no-go、R2463-A 终端投影格 no-go、R2462-A 规范后缀映射、R2461-A 割点传递、R2460-A 好边归纳否证、R2459-A 三标记点树化、R2458-A 修复半径 3、R2457-A 四型字典、R2455-A Petersen 否证（计数已修正）、R2454-A 52 态传递、R2451-A 块分解、R2450-A 单圈闭式、R2449-A 森林桶分类、R2448-A 无权化与 last-crossing、R2447-A 桶分解。",
 "object=下一动作：① 串约化核（无非终端度 2 顶点）上的 $\\tau_\\beta\\ge0$——核含全部 3-正则图，Petersen 型正例已由 R2455-A 给出，须非单射机制；② 用骨架表证书系统闭合更多族（哑铃、figure-eight、圈秩 3 的圈加倍弦、theta 其余骨架类）；③ 算 $\\Delta_{\\rm top}(7)$；④ $\\delta_{\\rm H}\\le C$ 的结构证明；⑤ GAP-4／GAP-2。禁止再用桶级纯移动单射、后缀映射加纯移动第二规则、FG／BG／EX／LERW／firstW／字典序简单路规则。",
 "",
]
lines = lines[:i_s00 + 1] + new_s00 + lines[i_s01:]
assert lines[i_s00] == '[S0.0] 当前前线'

# ---------- 3) §10.5 队首 ----------
i_q = [i for i, l in enumerate(lines) if l.startswith('exact=队首（R2464-A 后）：')]
assert len(i_q) == 1, i_q
NEW_Q = ("exact=队首（R2465-A 后）：① 串约化核上的 $\\tau_\\beta\\ge0$——R2465-A(iii) 把桶级义务从「一切 $\\alpha$」压到「无非终端度 2 顶点的核」，"
         "核含全部 3-正则图（$3n/2\\le\\vert E\\vert\\le2n-2$），Petersen 型正例已由 R2455-A 给出，须非单射机制；"
         "② 用 R2465-A(iv) 的骨架表证书系统闭合更多族（哑铃、figure-eight、圈秩 3 的圈加倍弦、theta 其余骨架类）；"
         "③ 算 $\\Delta_{\\rm top}(7)$、证 $\\delta_{\\rm H}=o(n/\\log n)$；④ GAP-4／GAP-2。"
         "禁止再用桶级纯移动 $(F,G)\\mapsto(F\\cup R,G-R)$ 单射、后缀映射加纯移动第二规则、FG／BG／EX／LERW／firstW／字典序简单路规则；"
         "R2463-A D2 的 twin-exchange 轨道加权检验不再作单射修复手段。")
lines[i_q[0]] = NEW_Q

# ---------- 4) §11.2 勘误 ----------
i_s113 = find_unique('[S11.3] ')
CORR = [
 "exact=R2465-A：R2449-A(i) 的 $\\mathrm{cl}(\\alpha)=e$ 分支原写「$q=0$ 给 $\\tau_\\alpha=0$，$q\\ge1$ 给 $\\tau_\\alpha=2^{q+1}-4$」；替代为「$q=0$ 给 $0$，$q\\ge1$ 给 $\\tau_\\alpha=2^{N-p-q-r}(2^{q+1}-4)$」，$N=\\vert\\alpha\\vert$，$p,q,r$ 为中位点三臂长；旧式仅在 Steiner 树即全体森林时成立。门 800 例：旧式失配 171、修正式失配 0。R2449-A(ii)(iii) 的零集刻画与 $\\tau\\ge4$ 不受影响。",
 "exact=R2465-A：R2450-A(ii) 原写「$\\alpha=\\{2h\\}$ 只有唯一合法分裂，故 $\\tau_{2h}=\\Phi_{\\mathrm{cl}h,\\mathrm{cl}h}=2\\cdot\\mathbf 1[h=uw]$」；替代为「有两个合法分裂，$\\tau_{2h}=2\\Phi_{\\mathrm{cl}h,\\mathrm{cl}h}=4\\cdot\\mathbf 1[h=uw]$」。门 2562 例：旧式失配 210（恰为全部 $h=uw$ 例）、新式失配 0。R2450-A(i) 单圈闭式不受影响。",
 "exact=R2465-A：R2456-A(i) 原写 $\\Phi_{\\mathrm{cl}F,\\mathrm{cl}G}=2(pq'+p'q)-2(pp'r+qq's)$ 与 $\\tau_\\alpha=2\\Sigma_S(pq'+p'q-pp'r-qq's)$；替代为去掉因子 2 的 $\\Phi_{\\mathrm{cl}F,\\mathrm{cl}G}=(pq'+p'q)-(pp'r+qq's)$ 与 $\\tau_\\alpha=\\Sigma_S(pq'+p'q-pp'r-qq's)$。门 300 例：带因子 2 失配 18、不带失配 0。R2456-A(ii) 的等价计数形式与 (iii)–(v) 不受影响。",
 "exact=R2465-A：R2455-A(i) 原写 Petersen「在 120 个终端三元组中 44 个给 $\\tau\\ne0$」；替代为「120 个无序三元组中 90 个给 $\\tau\\ne0$；720 个有序三元组中 300 个非零，取值 $680$ 计 $180$、$1204$ 计 $120$」。四个随机重标号与引擎 B 全部一致；五棱柱与 Möbius 梯亦各 90 个非零但取值不同，故 90 不是本图特有。取值集合 $\\{680,1204\\}$ 与 (iii)(iv)(v) 结论不受影响。",
 "exact=R2465-A：R2456-A(iv) 原写「$C_6$ 耳 $(0,2,2)$ 给至 $48$（$72/210$ 非零）」；替代为「给至 $88$，取值 $\\{4,16,20,24,28,48,64,68,72,88\\}$」，非零计数 $72/210$ 不变；两引擎与三个重标号一致。",
 "exact=R2465-A：R2455-A(ii) 原写「$\\theta(2,2,2)$ 加弦 $(1,2)$（2-连通、非 3-连通、7 边）20 个中 4 个给 $64$ 或 $72$」；按其标号（分支点 $0,5$、中位点 $1,2,3$）该图为 5 点 7 边，替代为「全部 10 个无序三元组非零，取值 $\\{60,64,72\\}$；60 个有序三元组中 20 个非零」。(iii) 的「零与非零在 2-连通与 3-连通两侧都出现」结论不受影响。",
]
assert lines[i_s113 - 1] != '', 'unexpected blank line before [S11.3]'
lines = lines[:i_s113] + CORR + lines[i_s113:]

# ---------- 写盘 ----------
out = '\n'.join(lines).encode('utf-8')
n1, b1 = len(lines), len(out)
# 四查
assert b'\r' not in out, 'CR present'
assert b'\t' not in out, 'tab present'
assert out.count(b'|') == 0, 'pipe present'
assert not out.startswith(b'\xef\xbb\xbf'), 'BOM present'
# 美元符逐行配平
bad_dollar = [i + 1 for i, l in enumerate(out.decode('utf-8').split('\n')) if l.count('$') % 2 != 0]
assert not bad_dollar, 'unbalanced dollar at lines %s' % bad_dollar[:10]
# 行宽
toolong = [(i + 1, len(l.encode('utf-8'))) for i, l in enumerate(out.decode('utf-8').split('\n'))
           if len(l.encode('utf-8')) > 1600]
assert not toolong, 'lines too long: %s' % toolong[:10]

tmp = DOC + '.tmp'
with io.open(tmp, 'wb') as f:
    f.write(out)
os.replace(tmp, DOC)
print('lines %d -> %d (delta %d)' % (n0, n1, n1 - n0))
print('bytes %d -> %d (delta %d)' % (b0, b1, b1 - b0))
print('sha256 %s -> %s' % (h[:16], hashlib.sha256(out).hexdigest()[:16]))
