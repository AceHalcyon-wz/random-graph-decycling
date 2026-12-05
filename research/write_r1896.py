# -*- coding: utf-8 -*-
import io, os, shutil, time
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DOC = os.path.join(ROOT, '随机图去环数.md'); AG = os.path.join(ROOT, 'AGENT.md')
RM = os.path.join(ROOT, 'research', 'README.md'); BAK = os.path.join(ROOT, 'logs', 'backups')
s = io.open(DOC, encoding='utf-8').read()
anchor = '**R1789 对抗审查（顶刊审稿人视角，只写增量）**'
assert s.count(anchor) == 1
b = r'''**R1896-A（本段审计与账本；`AUDIT`）**：对本轮（R1856–R1895）共 $40$ 条增量做一次性审计，全部通过：
$$\text{文档}\ 3483\ \text{行}\ /\ 743\,532\ \text{B};\quad \text{管道符}\ 16;\quad \text{VT}\ 0;\quad \text{CR}\ 0;\quad \text{显示式}\$\$\ 606\ (\text{偶});$$
$40/40$ 个条目块齐备；`PROVED` 标记 $164$ 处；no-go 编号 $D\!-\!3xx$ 共 $11$ 个（D-303…D-309 等）；`AGENT.md`、`research/README.md`、日记忆三处与文档一致（各自含最新条目）。
**本轮可交付的三类结果（供丙路径成文）**：
**（一）无条件定理 $3$ 条**：顶壳恒等式 $[t^{3n-5}]N=0\iff BB'+BE+B'E=A\tau$（R1857-A，Schur 余）；$\Phi$ 的割点乘性 $\Phi(H,g)=\Phi(H_1,g)Z(H_2)^2$（R1879-A）；路族 $(BL)$ 闭式 $\Phi=[t(1+t)]^{n-1-j}Z(C_{j-1})^2$（R1874-A，含引理链）$+$ $(0,1,2)$ 族的 $i\ge3$ 零定理（R1876-A）。
**（二）恒等式与结构 $4$ 条**：$\Phi=Q(c+c')-Q(c)-Q(c')$（超加性，R1867-A）、$\Phi=2\Delta(H/g)+\mathrm{polar}(c-c',c')$（R1864-A）、成比例分裂引理 $\Phi=2\lambda\Delta(H)$（R1877-A）、系数级 Kahn 的穷举闭合（R1894-A $+$ R1895-A，$514\,278$ 例）。
**（三）否证 $7$ 条**：D-303 逐壳单分项支配、D-304 行列式表述/对称伙伴、D-305 $\delta\succeq0$ 与 $(BL2)$、D-306 两图超加性、D-307 圈因式乘法律、D-308 $K_4$ 因子判据、D-309 粗终端不变量；另有 D-310 形态爆炸（判死「有限张表」）。
**未解决**：$(BL)\succeq0$ 本身（等价于 $\Delta\succeq0$ 的定量强化）；$(H_2)$、Lemma C；P1a 的两半均未合拢。**下一步唯一方向**：统一代数恒等式（D-310 与 D-309 已排除分类与不变量两条路）。

'''
s = s.replace(anchor, b + anchor, 1)
stamp = time.strftime('%Y%m%d_%H%M%S')
shutil.copyfile(DOC, os.path.join(BAK, '随机图去环数_%s_pre_r1896.md' % stamp))
io.open(DOC, 'w', encoding='utf-8', newline='\n').write(s)
diff = ('\n\n**R1896 本轮差分**：%d 行 / %d B（相对 R1895 后基线 3483 行 / 743532 B）；增量 $=$ §9.8 的 R1896-A（本段审计 $+$ 三类结果账本）；无删减。\n'
        % (s.count('\n') + 1, len(s.encode('utf-8'))))
s = s.rstrip('\n') + diff
io.open(DOC, 'w', encoding='utf-8', newline='\n').write(s)
a = io.open(AG, encoding='utf-8').read(); lines = a.split('\n')
k = [i for i,l in enumerate(lines) if l.startswith('12. ')][0]
add = (r"""**(R1896-A)** 本段（R1856–R1895，$40$ 条）审计通过：文档 $3483$ 行/$743\,532$ B、管道符 $16$、VT $0$、CR $0$、$\$\$ $606$ 偶、$40/40$ 块齐备、`PROVED` $164$、D-3xx $11$、三处索引一致。账本：无条件定理 $3$（顶壳/割点乘性/路族闭式）、恒等式 $4$（超加性/拆分/成比例/穷举闭合）、否证 $7$；未解决 $(BL)$、$(H_2)$、Lemma C，P1a 未合拢；下一步仅剩统一恒等式。""")
if 'R1896-A' not in lines[k]:
    lines[k] = lines[k].rstrip() + add
    io.open(AG, 'w', encoding='utf-8', newline='\n').write('\n'.join(lines))
r = io.open(RM, encoding='utf-8').read()
ent = r"""\n**R1896（本段审计）**：$40$ 条、$3483$ 行、三处索引一致；三类结果账本。"""
if 'R1896（' not in r:
    r = r.rstrip('\n') + ent
    io.open(RM, 'w', encoding='utf-8', newline='\n').write(r)
d = 'C:/Users/15272/.qoder-cn/projects/D--Users-15272-Desktop-AI4MATH/memory/workbuddy-daily-2026-10-29.md'
m = io.open(d, encoding='utf-8').read()
addm = ('\n- **R1896-A**：本段审计 —— $40$ 条齐备、文档 $3483$ 行/$743\,532$ B、管道符 $16$、VT $0$、CR $0$、$\$\$$ $606$ 偶；`PROVED` $164$、D-3xx $11$、三处索引一致。账本：无条件定理 $3$、恒等式 $4$、否证 $7$；未解决 $(BL)/(H_2)$/Lemma C，P1a 未合拢。\n')
if 'R1896-A' not in m:
    m = m.rstrip('\n') + addm + '\n'
    io.open(d, 'w', encoding='utf-8').write(m)
print('done; lines', s.count('\n') + 1, 'bytes', len(s.encode('utf-8')), 'pipes', s.count('|'), 'VT', s.count(chr(11)), 'CR', s.count(chr(13)), 'dollars', s.count('$$'))
