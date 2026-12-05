# -*- coding: utf-8 -*-
import io, os, shutil, time
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DOC = os.path.join(ROOT, '随机图去环数.md'); AG = os.path.join(ROOT, 'AGENT.md')
RM = os.path.join(ROOT, 'research', 'README.md'); BAK = os.path.join(ROOT, 'logs', 'backups')
s = io.open(DOC, encoding='utf-8').read()
anchor = '**R1789 对抗审查（顶刊审稿人视角，只写增量）**'
assert s.count(anchor) == 1
b = r'''**R1881-R（对抗审查：$(BL)$ 路线当前状态；顶刊审稿人视角，只写增量）**：**已证清单**（可写进论文的部分）：(1) 收缩递推 $n_\tau(G+g)=n_\tau(G)+t\,n_\tau(G/g)$（R1861-A，门 $229/229$）与精确分解 $\Delta(G+g)-\Delta(G)=t\Phi+t^2\Delta(G/g)$；(2) $\Phi$ 的五项形 $\Phi=eZ+C_{uv}b'+C_{vw}b-(D-E)(e+a)-Ad$（R1865-A，sympy 恒等式）；(3) **割点乘性** $\Phi(H,g)=\Phi(H_1,g)Z(H_2)^2$（R1879-A，`PROVED`），故 $(BL)$ **归约到 $2$-连通核**；(4) 路族两切片的闭式（R1874-A `PROVED`：$\Phi=[t(1+t)]^{n-1-j}Z(C_{j-1})^2$；R1876-A `PROVED`：弦避开终端邻域时 $\Phi\equiv0$）；(5) 成比例分裂引理 $\Phi=2\lambda\Delta(H)$（R1877-A）；(6) 顶壳恒等式 $[t^{3n-5}]N=0$（R1857-A，Schur 余）。
**硬伤清单**（若投顶刊会被打回的点）：(a) **归约不封口**：$2$-连通核的大小无界，故「有限张表」的路线**不成立**——这是 R1880-A 之后最容易被误判的一条；(b) **形态爆炸**：$n=5$ 的 $2$-连通层已有 $59$ 个不同的 $\Phi$，任何「单一闭式」的写法都会被 $n=6$ 立刻推翻（D-307 的教训）；(c) **零集未刻画**：$30/518$ 的零例既含弦避终端邻域的（R1876-A 已证），也含碰终端邻域的（如 $C_5+$弦 $(1,3)$），**没有统一判据**；(d) **路族不可外推**：R1874-A 的平方律依赖「型只由两条边决定」，$2$-连通核一般不满足；(e) **$(BL)$ 只是充分**：$(BL)\Rightarrow(M1)\Rightarrow\Delta\succeq0$，但它比 $\Delta\succeq0$ **更强**（R1864-A 的 $\mathrm{polar}(\delta,c')\succeq-2\Delta(H/g)$ 是被 $2\Delta(H/g)$ 吸收的定量形式），所以攻下 $(BL)$ 是「超交付」，攻不下也不代表路线错。
**三条升档路径（按可判性与期望收益排序）**：
**甲（推荐）**：**放弃「逐图论证」，改证「$\Phi$ 是核的某个有限不变量」**——具体靶：证明 $\Phi(H,g)$ 只依赖 $(\{u,v,w\}$ 在 $H$ 中的「终端图」$,$ $g$ 相对于该终端图的「圈位置」$)$ 加上一个**整体的 $Z$-因子**；R1879-A 已给出该断言在「割点尾」上的精确版本，剩下的工作是证明它在**$2$-连通核内部**也成立（即：在核内做「顶点分裂」时 $\Phi$ 只按 $Z$-因子变化）。若成立，$(BL)$ 化为**有限个终端图型**上的核验——这是唯一可能「封口」的路线。
**乙**：**回到 $\Delta$ 侧直攻**：$2$-连通层上 $\Delta\succeq0$ 与 $(BL)$ 同难度的说法**没有证据**；R1862-A 的终端对边不变性在 $\Delta$ 侧给出「三对中两对精确不变」的强约束，$\Delta$ 侧的 $2$-连通核门槛可能**低于** $\Phi$ 侧。
**丙（保底）**：把已有结果写成**「系数级 Kahn 在 $n\le10$ 全验证 $+$ 两个无穷族 $+$ 归约到 $2$-连通」**的完整报告——即使 P1a 未合拢，这也是可发表的部分结果。
**审查结论**：$(BL)$ 路线的**结构**已经清楚（乘性 $+$ 归约 $+$ 有限族闭式），但**封口机制缺失**；下一轮应做**甲**的第一个实验：在 $2$-连通核内取一对「顶点分裂」前后的图，测 $\Phi$ 之比是否为某个 $Z$-因子的平方。

'''
s = s.replace(anchor, b + anchor, 1)
stamp = time.strftime('%Y%m%d_%H%M%S')
shutil.copyfile(DOC, os.path.join(BAK, '随机图去环数_%s_pre_r1881.md' % stamp))
io.open(DOC, 'w', encoding='utf-8', newline='\n').write(s)
diff = ('\n\n**R1881 本轮差分**：%d 行 / %d B（相对 R1880 后基线 3330 行 / 714063 B）；增量 $=$ §9.8 的 R1881-R（$(BL)$ 路线的对抗审查：已证清单 $6$ 条、硬伤 $5$ 条、升档路径 $3$ 条与结论）；无删减。\n'
        % (s.count('\n') + 1, len(s.encode('utf-8'))))
s = s.rstrip('\n') + diff
io.open(DOC, 'w', encoding='utf-8', newline='\n').write(s)
a = io.open(AG, encoding='utf-8').read(); lines = a.split('\n')
k = [i for i,l in enumerate(lines) if l.startswith('12. ')][0]
add = (r"""**(R1881-R)** $(BL)$ 路线对抗审查：已证 $6$ 条（递推/五项形/割点乘性/路族两切片/成比例引理/顶壳恒等式）；硬伤 $5$ 条（归约不封口、$n=5$ 已 $59$ 种形态、零集无统一判据、路族不可外推、$(BL)$ 仅为充分且强于 $\Delta$）；升档：甲 $=$ 证 $\Phi$ 只依赖终端图型$+Z$-因子（唯一可能封口）、乙 $=$ 回 $\Delta$ 侧、丙 $=$ 部分结果成文。""")
if 'R1881-R' not in lines[k]:
    lines[k] = lines[k].rstrip() + add
    io.open(AG, 'w', encoding='utf-8', newline='\n').write('\n'.join(lines))
r = io.open(RM, encoding='utf-8').read()
ent = r"""\n**R1881（$(BL)$ 对抗审查）**：已证 $6$、硬伤 $5$、升档 $3$；甲路径 $=$ $\Phi$ 的有限不变量。"""
if 'R1881（' not in r:
    r = r.rstrip('\n') + ent
    io.open(RM, 'w', encoding='utf-8', newline='\n').write(r)
d = 'C:/Users/15272/.qoder-cn/projects/D--Users-15272-Desktop-AI4MATH/memory/workbuddy-daily-2026-10-29.md'
m = io.open(d, encoding='utf-8').read()
addm = ('\n- **R1881-R**：$(BL)$ 路线对抗审查——已证 $6$ 条（收缩递推/五项形/割点乘性/路族两切片/成比例引理/顶壳恒等式）；硬伤 $5$ 条（$2$-连通归约**不封口**故有限表路线不成立、$n=5$ 已 $59$ 种形态、零集无统一判据、路族不可外推、$(BL)$ 仅充分）；路径：甲 $=$ 证 $\Phi$ 只依赖「终端图型 $+$ 整体 $Z$-因子」（唯一可能封口）、乙 $=$ 回 $\Delta$ 侧、丙 $=$ 部分结果成文。\n')
if 'R1881-R' not in m:
    m = m.rstrip('\n') + addm + '\n'
    io.open(d, 'w', encoding='utf-8').write(m)
print('done; lines', s.count('\n') + 1, 'bytes', len(s.encode('utf-8')), 'pipes', s.count('|'), 'VT', s.count(chr(11)), 'CR', s.count(chr(13)))
