# -*- coding: utf-8 -*-
import io, os, shutil, time
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DOC = os.path.join(ROOT, '随机图去环数.md'); AG = os.path.join(ROOT, 'AGENT.md')
RM = os.path.join(ROOT, 'research', 'README.md'); BAK = os.path.join(ROOT, 'logs', 'backups')
s = io.open(DOC, encoding='utf-8').read()
anchor = '**R1789 对抗审查（顶刊审稿人视角，只写增量）**'
assert s.count(anchor) == 1
b = r'''**R1877-A（「成比例分裂」引理与其不适用性；`PROVED`-引理 $+$ no-go）**：**引理**：若 $c(H/g)=\lambda\,c(H)$ 对某个多项式 $\lambda$ 成立（五个分量同时），则
$$\Phi=\mathrm{polar}(c,\lambda c)=\lambda\,\mathrm{polar}(c,c)=2\lambda\,\Delta(H).$$
故在该情形 $(BL)$ **等价于**归纳假设 $\Delta(H)\succeq0$（$\lambda\succeq0$ 时），且 $\Delta(H)\equiv0\Rightarrow\Phi\equiv0$——**成比例情形下 $(BL)$ 没有新内容**。（证明一行：$\mathrm{polar}(x,x)=2Q(x)$。）**门**：随机 $143$ 例中 $9$ 例成比例，$9/9$ 满足 $\Phi=2\lambda\Delta(H)$，且 $9/9$ 的 $\lambda$ 系数非负。
**no-go（防止错误外推）**：R1876-A 的零集**不是**成比例造成的——在 $(0,1,2)$ 族、$i\ge3$ 的 $34$ 个 $(n,i,j)$ 上成比例**$0/34$**（因为 $c'$ 的 $A$ 分量为 $Z'>0$ 而 $c$ 的 $A$ 分量为 $S^{n-3}$，比值为 $\lambda=0$ 与事实矛盾）。实际的零机制是**另一样**：$c'$ 的 $A$ 分量与 $b,b',d$ 的 $t$-比例恰好使五项形中 $-W(e+a)$ 的 $-W a$ 项被抵消——即
$$\Phi=tS^{n-3}(b+b')-t^2S^{n-3}a-S^{n-3}d,\qquad b=b'=ta,\ d=t^2a\ \Longrightarrow\ \Phi=t^2S^{n-3}a\,(2-1-1)=0,$$
这里用到的是「$b=b'=ta$ 且 $d=t^2a$」这组**四分量比例**（而非五分量），且负部 $-W a$ 与正部 $+Xb'+Yb$ 各占一半。故一般 $(BL)$ 的零机制是**加权比例**（正部两两匹配、负部由 $A$ 分量承接），不是全向量成比例。**结论**：$(BL)$ 的困难只可能在「$b,b',d$ 对 $a$ 的 $t$-比例被破坏」的图上；对路族它们恰好成立（引理 2 的 $R$ 因子），故路族全部为零或平方。**门脚本**：`r1877_proportional.py`。

'''
s = s.replace(anchor, b + anchor, 1)
stamp = time.strftime('%Y%m%d_%H%M%S')
shutil.copyfile(DOC, os.path.join(BAK, '随机图去环数_%s_pre_r1877.md' % stamp))
io.open(DOC, 'w', encoding='utf-8', newline='\n').write(s)
diff = ('\n\n**R1877 本轮差分**：%d 行 / %d B（相对 R1876 后基线 3293 行 / 706969 B）；增量 $=$ §9.8 的 R1877-A（成比例分裂引理 $+$ 零机制的 no-go 与精确定位）；无删减。\n'
        % (s.count('\n') + 1, len(s.encode('utf-8'))))
s = s.rstrip('\n') + diff
io.open(DOC, 'w', encoding='utf-8', newline='\n').write(s)
a = io.open(AG, encoding='utf-8').read(); lines = a.split('\n')
k = [i for i,l in enumerate(lines) if l.startswith('12. ')][0]
add = (r"""**(R1877-A)** 成比例分裂引理 `PROVED`：$c(H/g)=\lambda c(H)\Rightarrow\Phi=2\lambda\Delta(H)$（门 $9/9$），故该情形 $(BL)\iff\Delta(H)\succeq0$。**no-go**：R1876-A 的零集**非**成比例（$0/34$），实际机制是四分量比例 $b=b'=ta$、$d=t^2a$ 使 $+Xb'+Yb$ 与 $-Wa$ 两两抵消。""")
if 'R1877-A' not in lines[k]:
    lines[k] = lines[k].rstrip() + add
    io.open(AG, 'w', encoding='utf-8', newline='\n').write('\n'.join(lines))
r = io.open(RM, encoding='utf-8').read()
ent = r"""\n**R1877（成比例分裂）**：`r1877_proportional.py`（$9/143$ 成比例、$9/9$ 恒等式；$(0,1,2)$ 族 $0/34$）。"""
if 'R1877（' not in r:
    r = r.rstrip('\n') + ent
    io.open(RM, 'w', encoding='utf-8', newline='\n').write(r)
d = 'C:/Users/15272/.qoder-cn/projects/D--Users-15272-Desktop-AI4MATH/memory/workbuddy-daily-2026-10-29.md'
m = io.open(d, encoding='utf-8').read()
addm = ('\n- **R1877-A**：成比例分裂引理 `PROVED`：$c(H/g)=\lambda c(H)\Rightarrow\Phi=2\lambda\Delta(H)$（$9/143$ 例成比例，身份 $9/9$，$\lambda\succeq0$）⟹ 该情形 $(BL)\iff\Delta(H)\succeq0$。**no-go**：R1876-A 零集非成比例（$0/34$），真机制为四分量比例 $b=b\'=ta$、$d=t^2a$ 的互补抵消。\n')
if 'R1877-A' not in m:
    m = m.rstrip('\n') + addm + '\n'
    io.open(d, 'w', encoding='utf-8').write(m)
print('done; lines', s.count('\n') + 1, 'bytes', len(s.encode('utf-8')), 'pipes', s.count('|'), 'VT', s.count(chr(11)), 'CR', s.count(chr(13)))
