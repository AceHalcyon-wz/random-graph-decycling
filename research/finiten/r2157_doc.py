# -*- coding: utf-8 -*-
"""Round update: append R2157-A, replace §0.0, add D-362 and GAP-89 note."""
import io
import shutil
import os

P = 'd:/Users/15272/Desktop/AI4MATH/随机图去环数.md'
BK = 'd:/Users/15272/Desktop/AI4MATH/logs/backups/decycling_2026-11-02_pre_R2157.md'

s = io.open(P, encoding='utf-8', newline='').read()
n0 = len(s.encode('utf-8'))
l0 = s.count('\n')
os.makedirs(os.path.dirname(BK), exist_ok=True)
shutil.copy2(P, BK)

SEC00_START = '### 0.0 当前前线'
SEC01 = '### 0.1 对象'
i0 = s.find(SEC00_START)
i1 = s.find(SEC01)
assert 0 <= i0 < i1
NEW00 = '''### 0.0 当前前线（唯一状态块；每轮原位更新，不另设文件）

最新 R = R2157-A。主靶：MTP（$T_{\\rm c}\\succeq0$，$\\Delta_{ef}$ 逐单项非负）为主线，P1a 主链 $(U)$ 的 GAP-4 与 $(L)$ 的 $(BL)$ 并行推进；$T_{\\rm c}$ 的证明责任已压到单坏格 $(1,5)$ 的桶级注入（五格族宽 $2$ 在五图电池全过，$Q_3$ 需宽 $3$）。
本轮净结论：R1725-D 的 q-随机簇证明链在 $q<1$ 处断裂——随机簇正关联（FKG）只对 $q\\ge1$ 成立，显式见证为三角形 $q=1/2$ 的边距 $-12/529<0$；而 $q\\to0$ 才是 arboreal gas 极限，故 FKG 步与所用极限同处失败侧，R1725-D 由 `PROOF_CANDIDATE` 降为 `GAP`（仅值级证据），R1725-E 的 3-连通归约相应保留为 `CONDITIONAL` 但假设降级（D-362）。
已证族（可直接引用）：割点零点定理（R2128-A/R2150-A）、$2$-和类律（R2131-A）、叶剥离（R2113-A）、终端无关块（R2115-A）、单圈合成（R2125-A）、$\\theta$ 显号分解（R2126-A/R2127-A）、蜘蛛闭式（R2128-A 副产物）、VC-3 全线（R1939-A/R1940-A/R1944-A/R1948-A/R1949-A）。
机检边界：$T_{\\rm c}$ 单变量系数门 $10\\,504+16\\,610$ 加具名族；真类标号多元门 $64+128$ 三元组；$Q_3$ 全部 $56$ 三元组 $5\\,577\\,260$ 单项；$\\Delta\\succeq0$ 穷举 $n\\le6$（$514\\,278$ 例）与 $n=7$ 2-连通 $m\\le9$（$3\\,447\\,780$ 例）。均零负，反例窗口在 $n\\ge7$ 或极高位。
下一动作：① 五格桶级 Hall 的无宽度证书（按 $v$-臂/树通道分派，或独立代数定号）；② $(U)$ 的 F24 GAP-4 小 $n$ 判定；③ $(L)$ 的 $(BL)_1$ 电学带号和。文档统计见 §12 末。

'''
s = s[:i0] + NEW00 + s[i1:]

ANCHOR6 = '\n## 6 严格下界机器\n'
assert s.count(ANCHOR6) == 1
R2157 = '''
R2157-A（R1725-D 的 q-随机簇证明链审计：FKG 在 $q<1$ 失效，状态降级）：R1725-D 原记 `PROOF_CANDIDATE`，其链为“置 $p_e=qt_e/(1+qt_e)$，$q\\to0$ 弱收敛到 arboreal gas；对每个 $q>0$ 用 FKG 与 Holley 得单调，再取极限”。第二步对 $q<1$ 不成立：随机簇测度的正关联（FKG）只对 $q\\ge1$ 成立。显式见证（精确有理数）：三角形、$q=1/2$、三边权相等，$P(e_1)=P(e_2)=14/23$、$P(e_1\\wedge e_2)=8/23$，边距 $P(e_1\\wedge e_2)-P(e_1)P(e_2)=-12/529<0$；$q=9/10$ 同号（$-1900/564001$）；$q=1$ 恰 $0$；$q=2$ 为正（$+3/196$）。而 $q\\to0$（$q<1$ 侧）才是 arboreal gas 极限（森林权 $q^n\\prod t_e$，含环构型被 $q^{k+|F|-n}$ 压制），故 FKG 步与所用极限同处失败侧。结论：R1725-D 无现存证明，降为 `GAP`（证据仅值级 $1\\,116$ 正／$342$ 零／$0$ 负）；R1725-E 的 Kahn 3-连通归约仍 `CONDITIONAL`，但唯一假设改为 GAP 项。修复需补一条 $q<1$ 的“边–连通正相关”，其本身即 Kahn 型相关不等式。门：`research/finiten/r2157_fkg_audit.py`（Fraction 精确，$q\\in\\{1/2,9/10,1,2\\}$ 乘两组权、$8$ 构型全枚举）；同脚本核验三角形上 $p(s\\sim t)$ 对 $r_1$ 单调（$q=1/2$ 的精确差分 $0.0951/0.0823/0.0582$ 全正），说明仅证明技术失效、命题本身未被否证。与旧结论关系：R1725-D 由 `PROOF_CANDIDATE` 降 `GAP`；D-362 登记于 §11.2。（Δ行 $+6$，ΔB $+2\\,007$）

'''
s = s.replace(ANCHOR6, R2157 + ANCHOR6, 1)

# D-362 in §11.2
ANCH_ERR = 'D-360 “连接事件负相关”读法假。'
assert s.count(ANCH_ERR) == 1
s = s.replace(ANCH_ERR, ANCH_ERR + 'D-362（R2157-A）：q-随机簇的正关联仅对 $q\\ge1$ 成立（三角形、$q=1/2$、等权：$P(e_1e_2)-P(e_1)P(e_2)=-12/529$），故 $p_e=qt_e/(1+qt_e)$ 加 FKG 的证明链在 $q<1$ 失效；R1725-D 降 GAP。', 1)

# GAP-89 note in §10.3
OLD89 = '子口为 R1725-D 与 R1725-D′。'
assert s.count(OLD89) == 1
s = s.replace(OLD89, '子口为 R1725-D 与 R1725-D′；R1725-D 的 q-FKG 链已判失效（R2157-A/D-362），只剩值级证据。', 1)

assert '\r' not in s and '\t' not in s
out = s
io.open(P, 'w', encoding='utf-8', newline='\n').write(out)
n1 = len(out.encode('utf-8'))
l1 = out.count('\n')
print('bytes %d->%d (%+d), lines %d->%d (%+d)' % (n0, n1, n1 - n0, l0, l1, l1 - l0))
print('pipes', out.count('|'), 'dollars even?', out.count('$') % 2 == 0)
