# -*- coding: utf-8 -*-
import io, os, shutil, time
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DOC = os.path.join(ROOT, '随机图去环数.md'); AG = os.path.join(ROOT, 'AGENT.md')
RM = os.path.join(ROOT, 'research', 'README.md'); BAK = os.path.join(ROOT, 'logs', 'backups')
s = io.open(DOC, encoding='utf-8').read()
anchor = '**R1789 对抗审查（顶刊审稿人视角，只写增量）**'
assert s.count(anchor) == 1
b = r'''**R1880-A（$2$-连通核的 $\Phi$ 完全表格（$n=5$）；`COMPUTATIONAL`）**：由 R1879-A，$(BL)$ 归约到 $2$-连通 $H$。本轮把 $n=5$ 的**全部** $2$-连通图、终端 $(0,1,2)$、全部非终端对的非边弦完全枚举：**$518$ 个 $(H,g)$ 对、$59$ 个不同的 $\Phi$ 因式、$\Phi\succeq_{\rm coeff}0$ 违例 $0$**。三条统计与若干条目：
**(a) 零集非空**：$30/518$ 例 $\Phi\equiv0$，且**含 $2$-连通例**——最小者 $H=C_5$（边 $03,04,12,14,23$）、$g=(1,3)$、终端 $(0,1,2)$。故 R1876-A 的「弦避开终端邻域」不是零集的必要条件；$2$-连通层上「碰终端邻域」也**可以**为零。
**(b) 最小正值**：$3t$（来自 $t(2t+1)^2(8t^2+9t+3)$，出现 $24$ 次，为最高频非零因式）；次为 $2t$、$t^2$ 等。$3$ 与 $K_4$ 的极大秩 $3$-森林数一致（R1879-A 的核首例常数项也是 $3$）。
**(c) 高频形态**：$t(2t+1)^2(8t^2+9t+3)$（$24$ 次）、$t^2(1+t)(8t^2+9t+3)$（$24$ 次）——两者共享三次因子 $8t^2+9t+3$，说明 $2t+1$ 与 $t(1+t)$ 之间可互换（对应「一个二边核 vs 一条二边路」的差别，仍属 R1879-A 的乘性）。
**(d) 全部 $59$ 个因式的系数均非负**（含 $112t^4+169t^3+103t^2+29t+3$ 等大系数者），与本轮及其他门的 $\succeq_{\rm coeff}0$ 一致。
**读法**：（i）$2$-连通层的困难**不是**「找反例」而是「造统一论证」——$59$ 个不同因式说明 $\Phi$ 在 $2$-连通层上**形态极多**，不能指望单一闭式（对照路族只有 $1$ 个形态）；（ii）但零集与最小正值都很小，说明**低阶系数**受强约束，可作归纳的锚点；（iii）下一步：把 $518$ 个核按「终端邻域的局部型」分类（终端度、终端间距离、是否共圈），检验 $\Phi$ 是否只依赖该局部型 $+$ 全局 $Z$-因子——若成立即得**有限分类定理**。
**门脚本**：$(2$-连通性判定 $+$ 全枚举 $+$ 因式分解，$518$ 例零违例）。

'''
s = s.replace(anchor, b + anchor, 1)
stamp = time.strftime('%Y%m%d_%H%M%S')
shutil.copyfile(DOC, os.path.join(BAK, '随机图去环数_%s_pre_r1880.md' % stamp))
io.open(DOC, 'w', encoding='utf-8', newline='\n').write(s)
diff = ('\n\n**R1880 本轮差分**：%d 行 / %d B（相对 R1879 后基线 3320 行 / 711820 B）；增量 $=$ §9.8 的 R1880-A（$2$-连通核 $n=5$ 完全表格：$518$ 例、$59$ 因式、零违例、零集非空）；无删减。\n'
        % (s.count('\n') + 1, len(s.encode('utf-8'))))
s = s.rstrip('\n') + diff
io.open(DOC, 'w', encoding='utf-8', newline='\n').write(s)
a = io.open(AG, encoding='utf-8').read(); lines = a.split('\n')
k = [i for i,l in enumerate(lines) if l.startswith('12. ')][0]
add = (r"""**(R1880-A)** $2$-连通核 $n=5$ 完全表格：$518$ 例、$59$ 个 $\Phi$ 因式、$\succeq0$ 违例 $0$；**零集非空**（$30/518$，含 $C_5+$弦 $(1,3)$）；最小正值 $3t$（最高频 $t(2t+1)^2(8t^2+9t+3)$，$24$ 次）。$2$-连通层形态极多，需「按终端局部型分类」而非单一闭式。""")
if 'R1880-A' not in lines[k]:
    lines[k] = lines[k].rstrip() + add
    io.open(AG, 'w', encoding='utf-8', newline='\n').write('\n'.join(lines))
r = io.open(RM, encoding='utf-8').read()
ent = r"""\n**R1880（$2$-连通核表格）**：$n=5$ 全 $2$-连通图 $518$ 例、$59$ 因式、零违例；零 $30$；最小正值 $3t$。"""
if 'R1880（' not in r:
    r = r.rstrip('\n') + ent
    io.open(RM, 'w', encoding='utf-8', newline='\n').write(r)
d = 'C:/Users/15272/.qoder-cn/projects/D--Users-15272-Desktop-AI4MATH/memory/workbuddy-daily-2026-10-29.md'
m = io.open(d, encoding='utf-8').read()
addm = ('\n- **R1880-A**：$2$-连通核 $n=5$ 完全表格：$518$ 例、$59$ 个 $\Phi$ 因式、$\succeq0$ 违例 $0$；零 $30/518$（含 $C_5$ $+$ 弦 $(1,3)$，故零集不限「弦避开终端邻域」）；最小正值 $3t$，最高频 $t(2t+1)^2(8t^2+9t+3)$（$24$ 次）。\n')
if 'R1880-A' not in m:
    m = m.rstrip('\n') + addm + '\n'
    io.open(d, 'w', encoding='utf-8').write(m)
print('done; lines', s.count('\n') + 1, 'bytes', len(s.encode('utf-8')), 'pipes', s.count('|'), 'VT', s.count(chr(11)), 'CR', s.count(chr(13)))
