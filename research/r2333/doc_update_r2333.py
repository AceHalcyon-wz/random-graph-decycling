# -*- coding: utf-8 -*-
"""R2333-A document update: one R block, in-place §0.0, §10.5 queue, §11.6 review."""
import io, os, shutil, time

DOC = r'D:\Users\15272\Desktop\AI4MATH\随机图去环数.md'
BK = r'D:\Users\15272\Desktop\AI4MATH\logs\backups'
os.makedirs(BK, exist_ok=True)
stamp = time.strftime('%Y%m%d_%H%M%S')
shutil.copy2(DOC, os.path.join(BK, f'随机图去环数_{stamp}_pre_R2333.md'))

raw = io.open(DOC, encoding='utf-8', newline='').read()
assert '\r' not in raw and '\t' not in raw
lines = raw.split('\n')
n0, b0 = len(lines), len(raw.encode('utf-8'))

# ---------- 1. R block inserted before "## 6 严格下界机器" ----------
R = """**R2333-A（边级多元环上的一般图门、双图极化否证与 $U$-展开的纤维恒等式；CONDITIONAL 加两条 no-go 加一条恒等式）**：探针头：$\\mathcal G=T_{\\rm c}\\succeq_{\\rm coeff}0$（取自 §0.0 的 $\\mathcal K$），对象 = 边级多元环 $\\mathbb Z[x_e]$ 中的 $T_{\\rm c}=Z_{u\\nsim v}Z_{v\\nsim w}-Z_{uvw}Z_H$，量词 = 每图每单项式，定义域 = 三终端互异的多重图，状态 `CONDITIONAL`；$\\mathcal P_1$ = 一般图（非纯星）上的多元门，$\\mathcal P_2$ = 残余缺口的精确形态（成对极化对纤维和）。
**R2333-A(i)（一般图多元门；COMPUTATIONALLY_VERIFIED）**：$T_{\\rm c}\\in\\mathbb N[x_e]$ 在 $63\\,006$ 个（图,有序三元组）例上逐单项非负、零反例：$n=4$ 全部图（$756$ 例）、$n=5$ 且 $m\\le7$ 全部图（$29\\,766$）、含 $U$ 边的随机 $n=6,7,8$（$32\\,484$）；随机档覆盖 $m\\le11$ 并强制存在 $U$ 边。此前记录的多元门只覆盖纯星 $261$ 例与 $184$ 个删缩分支（R2332-A(v)），故「多元非负」不再依赖纯星结构。门：`research/r2333/mtp_scan.py` 与 `mtp_scan.json`。
**R2333-A(ii)（多元切片门；COMPUTATIONALLY_VERIFIED）**：对每条至多一个终端端点的边 $h$，切片 $[x_h]T_{\\rm c}$ 逐单项非负：$15\\,378$ 个（图,三元组）的 $107\\,494$ 条边实例零负；二阶交叉切片 $[x_hx_g]T_{\\rm c}$ 同样零负。这把 R2164-A 的 (DC) 门（单变量 $2\\,022$ 例）提升到边级多元环，并给出「三切片各自非负」在多元坐标下的首个大域读数。门：`dc_probe.py` 与 `dc_probe.json`。
**R2333-A(iii)（双图极化的否证；PROVED-no-go）**：对任意两张基类图 $A,B$（同终端标号、变量集不交），$\\mathrm{polar}(v_A,v_B)\\succeq0$ 为假：$480$ 对中 $368$ 对含负系数（$n=4..7$，每种 $30$ 组随机基类图乘 $4$ 个有序三元组）。故 R2331-A(vi) 中「$A_\\Xi$ 必须由多个 $\\mathrm{polar}$ 的正系数和承担」不是证书选择问题而是必然：任何把 $\\mathcal K$ 化归为成对极化的路线不成立。门：`bilinear.py` 与 `bilinear.json`。
**R2333-A(iv)（$\\vert U\\vert=2$ 纤维中单项的否证；PROVED-no-go）**：$U=\\{h_1,h_2\\}$ 为路径时，$x_{h_1}$-切片的两项 $P(\\varnothing,\\{12\\})$ 与 $P(\\{1\\},\\{2\\})$ 在 $40$ 例中分别有 $24$ 与 $5$ 例含负系数，而其和 $40/40$ 非负。故最小残余不等式是真正的两项相消，单项（单极化）证书不存在。门：`fiber.py` 与 `fiber.json`。
**R2333-A(v)（$U$-展开的纤维恒等式；PROVED-恒等式加精确门）**：设 $U$ 为非终端--非终端边集、$H_S$ 为收缩 $S$ 并删去 $U\\setminus S$ 所得基类图、$v_S=v(H_S)$；令 $B(v,w):=a_vb_w+a_vc_w+b_vc_w+c_vc_w+c_vn_w-n_ve_w$（非对称，但 $Q(v)=B(v,v)$），则$$T_{\\rm c}(H)=\\sum_{S,T\\subseteq U}x^Sx^T B(v_S,v_T).$$写 $S_2=\\{e:\\alpha_e=2\\}$、$S_1=\\{e:\\alpha_e=1\\}$，逐单项为$$[x^\\alpha]T_{\\rm c}=\\sum_{T\\sqcup T'=S_1}B\\big(v_{S_2\\cup T},v_{S_2\\cup T'}\\big)=[y^{S_1}]Q\\Big(\\sum_{T\\subseteq S_1}y^Tv_{S_2\\cup T}\\Big),$$等价地 $[x^\\alpha]T_{\\rm c}=\\sum_{\\beta\\subseteq\\alpha}(-1)^{\\vert\\alpha\\vert-\\vert\\beta\\vert}T_{\\rm c}(H_\\beta)$（$H_\\beta$ 只保留 $\\beta$ 中的 $U$ 边）。故 $T_{\\rm c}\\in\\mathbb N[x]\\iff\\beta\\mapsto T_{\\rm c}(H_\\beta)$ 在 $U$-边子集的 Boolean 格上 Möbius 非负。证明为对 $\\vert U\\vert$ 迭代 $v(H)=v(H-h)+x_hv(H/h)$（R2332-A(iv)）并展开二次型；非对称性是 $B$ 的取法而非对象性质（对称口径 $\\tfrac12[Q(v+w)-Q(v)-Q(w)]$ 与本式差一个约定，混用会造因子 $2$ 假象）。门：`fiber_identity.py`/JSON 与直接引擎逐系数对撞 $160/160$ 零失配（$\\vert U\\vert=1,2$、$n\\le6$）。
**R2333-A(vi)（规范 toggle 对合的不足；COMPUTATIONALLY_VERIFIED-no-go）**：$x_h$-切片上「把 $h$ 移到另一森林」是唯一免选择的自然对合 $\\tau$；配对条件为受者加 $h$ 后仍为森林，未配对的「卡住」对恰为 $x\\sim_Fy$（$h\\in G$）或 $x\\sim_Gy$（$h\\in F$）。$72$ 例上轨道部分含负 $3$ 例、卡住部分含负 $42$ 例，而总和 $72/72$ 非负，故 $\\tau$ 不能把切片化归为局部命题。门：`toggle.py`/JSON。
诚实项：(iii)(iv)(vi) 分别排除「成对极化」「单项」「规范对合」三类证书；(v) 把残余精确写成纤维和但未证明它；(i)(ii) 是门不是证明。$\\mathcal K$ 仍 `CONDITIONAL`，P1a 未达成，$(U)$ 未动。
"""
assert raw.count('\n## 6 严格下界机器\n') == 1
raw = raw.replace('\n## 6 严格下界机器\n', '\n' + R + '\n## 6 严格下界机器\n')

# ---------- 2. §0.0 in place ----------
lines = raw.split('\n')
assert lines[8].startswith('最新 R = R2332-A'), lines[8][:40]
assert lines[10].startswith('结论：单边基例'), lines[10][:30]
assert lines[12].startswith('下一步（唯一）'), lines[12][:30]
assert lines[14].startswith('文档统计'), lines[14][:20]
new00 = """最新 R = R2333-A（边级多元环：一般图多元门 $63\\,006$ 例零负、多元切片 (DC) $107\\,494$ 条边零负；双图极化与 $\\vert U\\vert=2$ 单项两条 no-go；$U$-展开的纤维恒等式 $T_{\\rm c}(H)=\\sum_{S,T}x^Sx^TB(v_S,v_T)$ 逐系数 $160/160$）。上一里程碑 R2332-A：所有阻碍统一归因于 $\\varepsilon$ 的边支撑坍缩，定理 E 与单边基例证书已证。

结论：$\\mathcal K$ 仍 `CONDITIONAL`。R2333-A 把一般 $H$ 的 $T_{\\rm c}$ 精确写成基类向量族上的二次型，并把残余从「成对极化」压成「$U$-边子集 Boolean 格上的 Möbius 非负」（纤维和）；成对/单项/规范对合三类证书已判否。P1a 未达成，$(U)$ 未动。

下一步（唯一）：① 证 $\\vert U\\vert$-纤维和 $\\succeq0$（等价 $\\beta\\mapsto T_{\\rm c}(H_\\beta)$ Möbius 非负），先攻 $\\vert U\\vert=2$ 的两项相消；② 若两轮无纸面推进，改攻 $(U)$ 的 $F_F\\le F_B$（因 $(U)\\Rightarrow(L)$，单点 $(L)$ 不减少 $(U)$ 义务）；③ 低优先：三阶交叉项 $A_\\Xi$ 的显式闭式、Cao 条件化 $\\theta$、$\\bar\\pi$ 与 $\\mathcal D$。

文档统计：唯一权威 `随机图去环数.md`；每轮按 §0.5 追加。禁止整篇重写；`doc_guard.py` 与指纹四查。"""
lines[8:15] = new00.split('\n')
raw = '\n'.join(lines)

# ---------- 3. §10.5 queue head ----------
oldq = '当前队首（2026-11-06，R2332-A 后）：① 把边级多元环上的定理 E 与单边基例证书推广到广义因子（含 $U$ 边），关键是合并块的负交叉项相消；'
newq = '当前队首（2026-11-06，R2333-A 后）：① 证 $U$-边子集 Boolean 格上的纤维和 $\\succeq0$（等价 Möbius 非负；成对极化/单项/规范对合三类证书已由 R2333-A 判否），先攻 $\\vert U\\vert=2$ 的两项相消 $P(\\varnothing,\\{12\\})+P(\\{1\\},\\{2\\})\\succeq0$；'
assert raw.count(oldq) == 1
raw = raw.replace(oldq, newq)

# ---------- 4. §11.6 review appended ----------
REV = """
R2333 弧审稿结论（顶刊审稿人对抗审查，增量）。档次：一般图多元门、多元切片门、两条精确 no-go 与 $U$-展开的纤维恒等式，属结构性负结果加坐标重写级增量，不含 P1a 定理，期刊档次不变（二区）。硬伤清单：① (i)(ii) 是门，$n\\le8$ 与 $107\\,494$ 条边的规模不改变 `CONDITIONAL`；② (iii)(iv)(vi) 只否定三类证书族，不得写成「$\\mathcal K$ 不可证」；③ (v) 是 $v(H)=v(H-h)+x_hv(H/h)$ 的迭代重写，独有性须再定向检索；④ $B$ 非对称（$Q(v)=B(v,v)$），引用时须写清与 R2164-A 的对称极化 $\\tfrac12[Q(v+w)-Q(v)-Q(w)]$ 的口径差，混用会给因子 $2$ 假象；⑤ 纤维和与「每图每单项」的等价只在 $\\vert U\\vert$ 有限时逐项成立。升档路径：① 给出 $\\vert U\\vert=2$ 两项相消的显式证书，再推到 $\\vert U\\vert=3$；② 把 (v) 的 Möbius 形式与 R2326-A 的系列归约合并，看能否消去 $\\vert U\\vert\\ge3$ 的纤维；③ 用 (v) 的 $B$-形式重查 R2164-A 的 (DC) 门，确认多元切片非负是否可化为 $B(v_S,v_T)$ 在删缩配对上的下界。改进以通过本审查为准。
"""
raw = raw.rstrip('\n') + '\n' + REV

io.open(DOC, 'w', encoding='utf-8', newline='\n').write(raw)
new = io.open(DOC, encoding='utf-8', newline='').read()
n1, b1 = new.count('\n') + 1, len(new.encode('utf-8'))
print('lines', n0, '->', n1, '(d', n1 - n0, ') bytes', b0, '->', b1, '(d', b1 - b0, ')')
print('pipes', new.count('|'), 'CR', new.count('\r'), 'tabs', new.count('\t'))
print('dollar parity', new.count('$') % 2)
