# -*- coding: utf-8 -*-
import io, os, shutil, time
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DOC = os.path.join(ROOT, '随机图去环数.md'); AG = os.path.join(ROOT, 'AGENT.md')
RM = os.path.join(ROOT, 'research', 'README.md'); BAK = os.path.join(ROOT, 'logs', 'backups')
s = io.open(DOC, encoding='utf-8').read()
anchor = '**R1789 对抗审查（顶刊审稿人视角，只写增量）**'
assert s.count(anchor) == 1
b = r'''**R1883-A（$\Delta$ 的 $2$-连通 $n=5$ 表格与路线判决：转到乙）；`COMPUTATIONAL` $+$ 判决**：把 R1880-A 的同一批 $2$-连通 $n=5$ 图换成**统计 $\Delta$**（不需弦，覆盖**全部** $10$ 个终端三元组）：$2380$ 例，$\Delta\succeq_{\rm coeff}0$ 违例 **$0$**，不同因式 **$31$** 个（对照：$\Phi$ 在 $518$ 例上 $59$ 个）。四个高频形态（按重数）：
$$t^2(1+t)^2(2t+1)^2\ (200);\qquad t(1+t)(5t^2+4t+1)^2\ (160);$$
$$t(2t+1)^2\big(16t^3+19t^2+8t+1\big)\ (160);\qquad t^2(1+t)\big(16t^3+19t^2+8t+1\big)\ (160),$$
其中 $16t^3+19t^2+8t+1$ 正是 $\Delta(K_4)/t$（R1845-A）——**$K_4$ 的 $\Delta$ 作为不可约因子出现在 $320/2380$ 例中**，说明 $2$-连通层的 $\Delta$ 由「$K_4$ 型因子」$+$ 单幂/平方因子组装。
**判决（路线乙优于甲）**：三条可比证据——(i) **形态数**：$\Delta$ 在 $2380$ 例上 $31$ 种、$\Phi$ 在 $518$ 例上 $59$ 种；(ii) **结构**：$\Delta$ 的高频形态大量是「单幂 $\times$ 完全平方」（前四名三个含平方），而 $\Phi$ 的正规层已被 D-307 判定**无平方结构**；(iii) **约束**：R1862-A 的终端对边跳变在 $\Delta$ 侧给出「三对中两对**精确不变**」的强约束，$\Phi$ 侧无此物。故 R1881-R 的**甲路径（$\Phi$ 的有限不变量）降级为备选**，主攻改为**乙**：在 $2$-连通层上直接攻 $\Delta\succeq0$，靶 $=$ 证明 $2$-连通 $H$ 的 $\Delta$ 是「$K_4$ 型因子与 $(t,1+t)$ 单幂的乘积之和」。
**下一步（具体）**：把 $31$ 个形态按「终端图型」分类（终端是割点否、两两距离、是否共圈），检验 $\Delta$ 是否只依赖该型 $+$ 单幂——若成立，$2$-连通层的 $\Delta\succeq0$ 化为**有限张表**（与 $\Phi$ 侧不同，$\Delta$ 侧的表**可能**封口，因为它不含弦的自由度）。
**门脚本**：$2$-连通判定 $+$ 全三元组枚举 $+$ 因式分解（$2380$ 例零违例）。

'''
s = s.replace(anchor, b + anchor, 1)
stamp = time.strftime('%Y%m%d_%H%M%S')
shutil.copyfile(DOC, os.path.join(BAK, '随机图去环数_%s_pre_r1883.md' % stamp))
io.open(DOC, 'w', encoding='utf-8', newline='\n').write(s)
diff = ('\n\n**R1883 本轮差分**：%d 行 / %d B（相对 R1882 后基线 3348 行 / 719380 B）；增量 $=$ §9.8 的 R1883-A（$\Delta$ 的 $2$-连通 $n=5$ 表格：$2380$ 例、$31$ 因式、零违例 $+$ 路线判决转乙）；无删减。\n'
        % (s.count('\n') + 1, len(s.encode('utf-8'))))
s = s.rstrip('\n') + diff
io.open(DOC, 'w', encoding='utf-8', newline='\n').write(s)
a = io.open(AG, encoding='utf-8').read(); lines = a.split('\n')
k = [i for i,l in enumerate(lines) if l.startswith('12. ')][0]
add = (r"""**(R1883-A)** $\Delta$ 的 $2$-连通 $n=5$ 表格（全 $10$ 个终端三元组）：$2380$ 例、$\succeq0$ 违例 $0$、**$31$ 种因式**（$\Phi$ 为 $59$ 种）；高频形态多为「单幂 $\times$ 平方」，$16t^3+19t^2+8t+1=\Delta(K_4)/t$ 出现在 $320$ 例。**判决：主攻转乙（$2$-连通层直攻 $\Delta\succeq0$），甲降级为备选**。""")
if 'R1883-A' not in lines[k]:
    lines[k] = lines[k].rstrip() + add
    io.open(AG, 'w', encoding='utf-8', newline='\n').write('\n'.join(lines))
r = io.open(RM, encoding='utf-8').read()
ent = r"""\n**R1883（$\Delta$ 的 $2$-连通表）**：$2380$ 例、$31$ 因式、零违例；路线判决转乙。"""
if 'R1883（' not in r:
    r = r.rstrip('\n') + ent
    io.open(RM, 'w', encoding='utf-8', newline='\n').write(r)
d = 'C:/Users/15272/.qoder-cn/projects/D--Users-15272-Desktop-AI4MATH/memory/workbuddy-daily-2026-10-29.md'
m = io.open(d, encoding='utf-8').read()
addm = ('\n- **R1883-A**：$\Delta$ 的 $2$-连通 $n=5$ 表格（全部 $10$ 个终端三元组）：$2380$ 例、$\succeq0$ 违例 $0$、$31$ 种因式（$\Phi$ 为 $59$ 种）；高频形态「单幂 $\times$ 平方」，$16t^3+19t^2+8t+1=\Delta(K_4)/t$ 出现在 $320$ 例。**路线判决：主攻转乙（$2$-连通层直攻 $\Delta\succeq0$）**，甲（$\Phi$ 的有限不变量）降级。\n')
if 'R1883-A' not in m:
    m = m.rstrip('\n') + addm + '\n'
    io.open(d, 'w', encoding='utf-8').write(m)
print('done; lines', s.count('\n') + 1, 'bytes', len(s.encode('utf-8')), 'pipes', s.count('|'), 'VT', s.count(chr(11)), 'CR', s.count(chr(13)))
