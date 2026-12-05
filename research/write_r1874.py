# -*- coding: utf-8 -*-
import io, os, shutil, time
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DOC = os.path.join(ROOT, '随机图去环数.md'); AG = os.path.join(ROOT, 'AGENT.md')
RM = os.path.join(ROOT, 'research', 'README.md'); BAK = os.path.join(ROOT, 'logs', 'backups')
s = io.open(DOC, encoding='utf-8').read()
anchor = '**R1789 对抗审查（顶刊审稿人视角，只写增量）**'
assert s.count(anchor) == 1
old_hdr = r'''**R1871-A（路族的 $(BL)$ 闭式：圈的森林多项式之平方；`CONJECTURE`-门 $35/35$）**：'''
new_hdr = r'''**R1871-A（路族的 $(BL)$ 闭式：圈的森林多项式之平方；已由 R1874-A 升级为 `PROVED`，原门 $35/35$）**：'''
assert s.count(old_hdr) == 1
s = s.replace(old_hdr, new_hdr, 1)
b = r'''**R1874-A（R1871-A 的证明：路族 $(BL)$ 闭式；`PROVED`）**：记 $S=1+t$，$m_1=j-1$、$m_2=n-1-j$（故 $m_1+m_2=n-2$），
$$P=S^{m_1}-t^{m_1}=Z(C_{m_1}),\qquad Q=S^{m_2}-t^{m_2}=Z(C_{m_2}),\qquad R=tP+t^{m_1}.$$
**引理 1（$H=P_n$ 的计数，R1873-A）**：$A_H=P'=S^{n-2}-t^{n-2}$，$B_H=tP'$，$B'_H=t^{n-2}$，$E_H=0$，$D_H=t^{n-1}$，$Z_H=SB_H\cdot?$——精确地 $Z_H=SA_H+t^{n-2}+t^{n-1}=S^{\,n-1}$。
**引理 2（$H/g=P_n/(0,j)$ 的计数）**：$H/g$ 的边集分割为 $\{e_1=(0,1)\}\sqcup L\sqcup T$，其中 $L$ 是「长弧」$(1,2),\dots,(j-1,0)$ 共 $m_1$ 条、$T$ 是尾 $(0,j+1),\dots,(n-2,n-1)$ 共 $m_2$ 条；唯一圈是 $e_1\cup L$，故森林 $\iff$ 不同时取 $e_1$ 与全 $L$。型由两件事决定：$u\sim v\iff(e_1\in F$ 或 $L\subseteq F)$、$u\sim w\iff T\subseteq F$；又 $v\sim w\Rightarrow u\sim w$，故 $B'=0$。逐情形计数得
$$a=PQ,\qquad b=RQ,\qquad b'=0,\qquad e=t^{m_2}P,\qquad d=t^{m_2}R .$$
（核对：$P_6$ 的 $j=2,3,4,5$ 四组与穷举逐一相符。）
**证明**：由 R1865-A 的五项形，用大写 $=$ 引理 1、小写 $=$ 引理 2，
$$\Phi=eZ_H+Xb'+Yb-W(e+a)-A_Hd=t^{m_2}P\,S^{n-1}+t^{n-2}RQ-t^{n-1}\big(t^{m_2}P+PQ\big)-t^{m_2}R\big(S^{n-2}-t^{n-2}\big).$$
按 $R$ 重新分组，并用 $n-1=m_1+m_2+1$：
$$\Phi=t^{m_2}P\big(S^{n-1}-t^{n-1}\big)-t^{n-1}PQ+R\Big[t^{n-2}Q-t^{m_2}S^{n-2}+t^{m_2}t^{n-2}\Big],$$
而方括号 $=t^{m_2}\big[t^{m_1}Q-S^{n-2}+t^{n-2}\big]=t^{m_2}\big[t^{m_1}S^{m_2}-S^{m_1}S^{m_2}\big]=-t^{m_2}S^{m_2}P$。代入并用 $t^{n-1}=t^{m_1+1}t^{m_2}$ 提出 $t^{m_2}P$：
$$\Phi=t^{m_2}P\Big[\big(S^{n-1}-t^{n-1}\big)-t^{m_1+1}Q-RS^{m_2}\Big].$$
再用 $S^{n-1}-S^{n-2}=tS^{n-2}$、$S^{n-2}=S^{m_1}S^{m_2}$、$t^{m_1}-R=-tP$ 化简括号 $=S^{m_2}P$（三步抵消 $tS^{m_2}(S^{m_1}-P)=t^{m_1+1}S^{m_2}$ 与 $t^{m_1+1}(t^{m_2}+Q)=t^{m_1+1}S^{m_2}$），最终
$$\Phi=t^{m_2}S^{m_2}P^{2}=\big[t(1+t)\big]^{n-1-j}\,Z(C_{j-1})^{2}. \qquad\square$$
**门**：$m_1\in[1,15]$、$m_2\in[0,15]$、$m_1+m_2\le30$ 共 $240$ 组全部逐项相等（纯代数代入，不用穷举）；另有 $n\le10$ 的 $35$ 组穷举核对（R1871-A 原门）。
**结论与局限**：$(BL)$ 在**路族的全部弦**上为**精确平方**（故 $\succeq0$ 平凡），且 $\Phi=0\iff m_2=0$ 或 $P=0$（$P=Z(C_{m_1})>0$ 于 $t>0$），故零集为 $j=n-1$（弦接终点，此时 $H+g=C_n$）。这是 $(BL)$ 的第一条**完整证明的无穷族**；R1872-A 的 D-307 说明该平方结构**不可**外推。

'''
s = s.replace(anchor, b + anchor, 1)
stamp = time.strftime('%Y%m%d_%H%M%S')
shutil.copyfile(DOC, os.path.join(BAK, '随机图去环数_%s_pre_r1874.md' % stamp))
io.open(DOC, 'w', encoding='utf-8', newline='\n').write(s)
diff = ('\n\n**R1874 本轮差分**：%d 行 / %d B（相对 R1873 后基线 3255 行 / 700049 B）；增量 $=$ §9.8 的 R1874-A（R1871-A 升级为 `PROVED`：路族 $(BL)$ 闭式的完整证明）$+$ R1871-A 标签改写；无删减。\n'
        % (s.count('\n') + 1, len(s.encode('utf-8'))))
s = s.rstrip('\n') + diff
io.open(DOC, 'w', encoding='utf-8', newline='\n').write(s)
a = io.open(AG, encoding='utf-8').read(); lines = a.split('\n')
k = [i for i,l in enumerate(lines) if l.startswith('12. ')][0]
add = (r"""**(R1874-A)** R1871-A 升级为 `PROVED`：引理 1（$H=P_n$ 五型闭式）$+$ 引理 2（$H/g$：$a=PQ$, $b=RQ$, $b'=0$, $e=t^{m_2}P$, $d=t^{m_2}R$，$P=Z(C_{m_1})$, $Q=Z(C_{m_2})$, $R=tP+t^{m_1}$）$+$ 三步代数抵消 $\Rightarrow$ $\Phi=[t(1+t)]^{n-1-j}Z(C_{j-1})^2$；门 $240/240$（$m_1+m_2\le30$）$+$ $35/35$ 穷举。零集 $=\{$弦接终点$\}$。""")
if 'R1874-A' not in lines[k]:
    lines[k] = lines[k].rstrip() + add
    io.open(AG, 'w', encoding='utf-8', newline='\n').write('\n'.join(lines))
r = io.open(RM, encoding='utf-8').read()
ent = r"""\n**R1874（路族 $(BL)$ 闭式证明）**：引理 1/2 $+$ 代数；门 $240/240$；R1871-A 升级 `PROVED`。"""
if 'R1874（' not in r:
    r = r.rstrip('\n') + ent
    io.open(RM, 'w', encoding='utf-8', newline='\n').write(r)
d = 'C:/Users/15272/.qoder-cn/projects/D--Users-15272-Desktop-AI4MATH/memory/workbuddy-daily-2026-10-29.md'
m = io.open(d, encoding='utf-8').read()
addm = ('\n- **R1874-A**：**R1871-A 升级为 `PROVED`**：$P=Z(C_{m_1})$、$Q=Z(C_{m_2})$、$R=tP+t^{m_1}$；$H/g$ 计数 $a=PQ$、$b=RQ$、$b\'=0$、$e=t^{m_2}P$、$d=t^{m_2}R$；三步抵消给出 $\Phi=[t(1+t)]^{n-1-j}Z(C_{j-1})^2$。门 $240/240$（$m_1+m_2\le30$）。零集 $=$ 弦接终点。\n')
if 'R1874-A' not in m:
    m = m.rstrip('\n') + addm + '\n'
    io.open(d, 'w', encoding='utf-8').write(m)
print('done; lines', s.count('\n') + 1, 'bytes', len(s.encode('utf-8')), 'pipes', s.count('|'), 'VT', s.count(chr(11)), 'CR', s.count(chr(13)))
