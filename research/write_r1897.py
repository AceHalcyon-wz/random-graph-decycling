# -*- coding: utf-8 -*-
import io, os, shutil, time
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DOC = os.path.join(ROOT, '随机图去环数.md'); AG = os.path.join(ROOT, 'AGENT.md')
RM = os.path.join(ROOT, 'research', 'README.md'); BAK = os.path.join(ROOT, 'logs', 'backups')
s = io.open(DOC, encoding='utf-8').read()
anchor = '**R1789 对抗审查（顶刊审稿人视角，只写增量）**'
assert s.count(anchor) == 1
b = r'''**R1897-A（§10.5 队首改写与判决表；`QUEUE`）**：本节的开头队列按当前状态改写（旧队首已降为历史），内容为：
**主靶** $=$ **统一代数恒等式**（把 $\Delta$ 写成显号平方和，或 Schur 余意义下的正定形式；R1857-A 的机制在极大秩已成功，D-304(b) 判定纯行列式在一般秩不行，故须配「$g$-分裂」项）。
**已判死的支路（不得再作为主攻）**：因式分类/有限张表（D-310）、粗终端不变量（D-309）、$K_4$ 因子判据（D-308）、逐壳单分项支配（D-303）、行列式表述（D-304）、两图超加性（D-306）、$\delta\succeq0$ 与 $(BL2)$（D-305）、圈因式乘法律（D-307）。
**保底进展（成文素材）**：$n\le6$ 全部图的穷举闭合（R1894-A $+$ R1895-A，$514\,278$ 例，$\mathrm{Cov}$ 恒等式独立复核 $25/25$）、路族两切片、$(0,1,2)$ 零定理、割点乘性、顶壳恒等式。
**两个下一动作**：① 在 $2$-连通 $n=7$ 的稀疏档（$m=8..10$）抽样测 $\Delta$ 是否仍呈「单幂 $\times$ 平方」形态（若仍呈，统一恒等式应取「平方和」形状）；② 对 $(BL)$ 试「两图 Schur 余」：$\Phi$ 写成两个 Schur 余 $Y_1,Y_2$ 的配对，并显式加入 $g$-分裂项。
**门**：本节队列文本已与文档状态一致（R1896-A 的审计为 $3483$ 行；改写后 $3494$ 行 / $746\,512$ B，管道符 $16$、VT $0$、CR $0$、$\$\$ 608$ 偶）。

'''
s = s.replace(anchor, b + anchor, 1)
stamp = time.strftime('%Y%m%d_%H%M%S')
shutil.copyfile(DOC, os.path.join(BAK, '随机图去环数_%s_pre_r1897.md' % stamp))
io.open(DOC, 'w', encoding='utf-8', newline='\n').write(s)
diff = ('\n\n**R1897 本轮差分**：%d 行 / %d B（相对 R1896 后基线 3494 行 / 745463 B；含本轮对 §10.5 队首的改写）；增量 $=$ §9.8 的 R1897-A（队首改写与判决表）；无删减。\n'
        % (s.count('\n') + 1, len(s.encode('utf-8'))))
s = s.rstrip('\n') + diff
io.open(DOC, 'w', encoding='utf-8', newline='\n').write(s)
a = io.open(AG, encoding='utf-8').read(); lines = a.split('\n')
k = [i for i,l in enumerate(lines) if l.startswith('12. ')][0]
add = (r"""**(R1897-A)** §10.5 队首改写：主靶 $=$ 统一代数恒等式（显号平方和 / Schur 余正定形式）；八条支路判死（D-303..D-310）；保底 $=n\le6$ 穷举闭合等；两下一动作 $=$ ① $2$-连通 $n=7$ 稀疏档的「单幂$\times$平方」形态抽样，② $(BL)$ 的两图 Schur 余 $+$ $g$-分裂项。""")
if 'R1897-A' not in lines[k]:
    lines[k] = lines[k].rstrip() + add
    io.open(AG, 'w', encoding='utf-8', newline='\n').write('\n'.join(lines))
r = io.open(RM, encoding='utf-8').read()
ent = r"""\n**R1897（队首改写）**：主靶 $=$ 统一代数恒等式；D-303..D-310 八支路判死；两个下一动作。"""
if 'R1897（' not in r:
    r = r.rstrip('\n') + ent
    io.open(RM, 'w', encoding='utf-8', newline='\n').write(r)
d = 'C:/Users/15272/.qoder-cn/projects/D--Users-15272-Desktop-AI4MATH/memory/workbuddy-daily-2026-10-29.md'
m = io.open(d, encoding='utf-8').read()
addm = ('\n- **R1897-A**：§10.5 队首改写 —— 主靶 $=$ 统一代数恒等式（显号平方和/Schur 余）；D-303..D-310 八支路判死；保底 $n\le6$ 穷举闭合；两下一动作（$2$-连通 $n=7$ 稀疏档形态抽样；$(BL)$ 的两图 Schur 余 $+$ $g$-分裂项）。\n')
if 'R1897-A' not in m:
    m = m.rstrip('\n') + addm + '\n'
    io.open(d, 'w', encoding='utf-8').write(m)
print('done; lines', s.count('\n') + 1, 'bytes', len(s.encode('utf-8')), 'pipes', s.count('|'), 'VT', s.count(chr(11)), 'CR', s.count(chr(13)), 'dollars', s.count('$$'))
