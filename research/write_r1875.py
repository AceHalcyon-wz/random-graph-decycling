# -*- coding: utf-8 -*-
import io, os, shutil, time
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DOC = os.path.join(ROOT, '随机图去环数.md'); AG = os.path.join(ROOT, 'AGENT.md')
RM = os.path.join(ROOT, 'research', 'README.md'); BAK = os.path.join(ROOT, 'logs', 'backups')
s = io.open(DOC, encoding='utf-8').read()
anchor = '**R1789 对抗审查（顶刊审稿人视角，只写增量）**'
assert s.count(anchor) == 1
b = r'''**R1875-A（路族第二切片：终端 $(0,1,2)$ 的 $(BL)$ 闭式与巨大零集；`CONJECTURE`-门 $210/210$）**：设 $H=P_n$、$(u,v,w)=(0,1,2)$、弦 $g=(i,j)$（$i<j$）。则
$$\Phi=0\quad\text{若 }i\ge1;\qquad \Phi\big((0,j)\big)=t^{\,j-2}\,(1+t)^{\,2n-4-j}\quad(j\ge3).$$
**门**：$n=4,\dots,12$ 与全部合法弦（共 $210$ 组）：$(0,j)$ 型 **$45/45$** 与闭式逐项相等；其余 **$165/165$** 恒为 $0$。**四条读法**：（i）与 R1874-A 的族（终端 $(0,1,n-1)$，零集仅 $j=n-1$ 一条弦）相比，本族零集**极大**——$(i,j)$ 只要 $i\ge1$ 就恒零，故 $(BL)$ 的「紧性模式」强烈依赖**终端位置**；（ii）非零值全是**单幂** $t^{j-2}(1+t)^{2n-4-j}$，**不出现** $Z(C_k)$ 因子（与 R1874-A 的平方形态互补），说明「路的平方律」只在终端跨越弦时出现；（iii）本族与 R1874-A 合起来给出 $(BL)$ 在**两条完整路族切片**上的闭式（一条 `PROVED`、一条 $210/210$ 门）；（iv）零情形 $i\ge1$ 的**证明**应是：$i\ge1$ 时弦不改动「$(0,1)\in F$ 与 $(1,2)\in F$」这两个决定型别的指示，五型中只有 $D$（及 $E$ 的某一支）受影响，代入五项形后**逐项对消**；这是下一轮的首动作（只需重做 R1874-A 的引理 2 于 $i\ge1$）。
**与 D-307 的关系**：本族的非零值是纯单幂而非圈因式之积，**再次印证** R1872-A 的「乘法律不可外推」；但它**不**否定「加法–乘法锥」猜想——单幂本身就在锥内。
**门脚本**：`r1875_path_012.py`。

'''
s = s.replace(anchor, b + anchor, 1)
stamp = time.strftime('%Y%m%d_%H%M%S')
shutil.copyfile(DOC, os.path.join(BAK, '随机图去环数_%s_pre_r1875.md' % stamp))
io.open(DOC, 'w', encoding='utf-8', newline='\n').write(s)
diff = ('\n\n**R1875 本轮差分**：%d 行 / %d B（相对 R1874 后基线 3274 行 / 702805 B）；增量 $=$ §9.8 的 R1875-A（路族第二切片：$(0,1,2)$ 终端、$210/210$ 门 $+$ 巨大零集）；无删减。\n'
        % (s.count('\n') + 1, len(s.encode('utf-8'))))
s = s.rstrip('\n') + diff
io.open(DOC, 'w', encoding='utf-8', newline='\n').write(s)
a = io.open(AG, encoding='utf-8').read(); lines = a.split('\n')
k = [i for i,l in enumerate(lines) if l.startswith('12. ')][0]
add = (r"""**(R1875-A)** 路族第二切片（终端 $(0,1,2)$）：$\Phi=0$ 若弦 $(i,j)$ 有 $i\ge1$（$165/165$）；$\Phi(0,j)=t^{j-2}(1+t)^{2n-4-j}$（$45/45$，$n\le12$）。零集远大于 R1874-A 族 ⟹ 紧性模式依赖终端位置。""")
if 'R1875-A' not in lines[k]:
    lines[k] = lines[k].rstrip() + add
    io.open(AG, 'w', encoding='utf-8', newline='\n').write('\n'.join(lines))
r = io.open(RM, encoding='utf-8').read()
ent = r"""\n**R1875（路族 $(0,1,2)$）**：`r1875_path_012.py`（$45/45$ 闭式 $+$ $165/165$ 零）。"""
if 'R1875（' not in r:
    r = r.rstrip('\n') + ent
    io.open(RM, 'w', encoding='utf-8', newline='\n').write(r)
d = 'C:/Users/15272/.qoder-cn/projects/D--Users-15272-Desktop-AI4MATH/memory/workbuddy-daily-2026-10-29.md'
m = io.open(d, encoding='utf-8').read()
addm = ('\n- **R1875-A**：路族 $(0,1,2)$ 切片：弦 $(i,j)$ 有 $i\ge1$ 时 $\Phi=0$（$165/165$）；$\Phi(0,j)=t^{j-2}(1+t)^{2n-4-j}$（$45/45$，$n\le12$）。零集远大于 R1874-A 族 ⟹ 紧性模式依赖终端位置。\n')
if 'R1875-A' not in m:
    m = m.rstrip('\n') + addm + '\n'
    io.open(d, 'w', encoding='utf-8').write(m)
print('done; lines', s.count('\n') + 1, 'bytes', len(s.encode('utf-8')), 'pipes', s.count('|'), 'VT', s.count(chr(11)), 'CR', s.count(chr(13)))
