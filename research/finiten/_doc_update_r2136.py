# -*- coding: utf-8 -*-
"""One-shot atomic doc update for R2136 (audit / class-form correction / Hall findings).

Edits:
 1. 0.0 header R number
 2. 0.0 T_c formula (correct class form)
 3. 0.0 formula explanation + errata
 4. 0.0 queue (15th rewrite)
 5. R2116-A in-place errata
 6. append R2136-A/B/C at end of 5.18 (before '## 6')
 7. 11.2 withdrawal line
 8. 10.5 queue head
 9. 12.10 statistics line
"""
import io, os, shutil, sys

P = r'd:\Users\15272\Desktop\AI4MATH\随机图去环数.md'
BK = r'd:\Users\15272\Desktop\AI4MATH\logs\backups'

with io.open(P, encoding='utf-8', newline='') as f:
    s = f.read()
n0 = s.count('\n')
b0 = len(s.encode('utf-8'))

shutil.copy2(P, os.path.join(BK, '随机图去环数_before_R2136.md'))

def rep(old, new, tag):
    global s
    c = s.count(old)
    assert c == 1, f'anchor {tag}: count={c}'
    s = s.replace(old, new)

# 1. header R number
rep('最新 R = R2135-A。', '最新 R = R2136-C。', 'hdr')

# 2. formula
old_f = r'$$T_{\rm c}=R^{uv}R^{vw}+Z R^{uw}-2Z D=Z_{u\nsim v}Z_{v\nsim w}-Z_5Z=ab+ac+bc+c^2+ce-ne,$$'
new_f = r'$$T_{\rm c}=R^{uv}R^{vw}+Z R^{uw}-2Z Z_5=Z_{u\nsim v}Z_{v\nsim w}-Z_1Z=ab+ac+bc+c^2+cn-ne,$$'
rep(old_f, new_f, 'formula')

# 3. explanation + errata
old_e = r'其中 $a=Z_{uv}$、$b=Z_{vw}$、$c=Z_{uw}$、$e=Z_5$、$n=Z_1$、$Z=n+a+b+c+e$；第一式为 R2034-A(ii) 的连接形，第二式为 R2116-A 的分离事件形，第三式为 R2116-A 的类形。更早的 $T_{\rm s}=ab+ac+bc+nc-ne$（R2069-A）因 D-349 的类标号倒置被判假，不再使用；D-350（四形与连接形差 $Zc$）已由 R2116-A 撤回，四形与连接形恒等。'
new_e = r'其中 $a=Z_{uv}$、$b=Z_{vw}$、$c=Z_{uw}$、$e=Z_5$、$n=Z_1$、$Z=n+a+b+c+e$；第一式为 R2034-A(ii) 的连接形，后两式由 R2136-A 的审计钉死。勘误（R2136-A）：本节旧写“$Z_{u\nsim v}Z_{v\nsim w}-Z_5Z$”与“$+ce$”均非 $\Delta$，正确为 $-Z_1Z$ 与 $+cn$，根源是 $z_{11}=Z_1$（$F+\{e,f\}$ 无圈当且仅当三终端落在三个 $F$-分量）；D-349 判 $T_{\rm s}=ab+ac+bc+nc-ne$ 为假只因缺 $c^2$ 项，补 $c^2$ 即本式。D-350 的撤回与四形恒等仍有效。'
rep(old_e, new_e, 'explain')

# 4. queue
old_q = r'当前队列（2026-11-02 第十四次改写）：① 对 $13$ 个碰撞桶与 $K_{3,3}$ 型 $\vert A\vert=2$ 对做结构分类，给出可证的次选规则；② 把臂切三型写成 Hall 条件的“按臂分派”，$m=v$ 支用 $u/w$-臂对称处理；③ 若两轮内不闭合，收束为独立性陈述与已证族清单，并把 $T_{\rm c}\succeq0$ 作为独立开问题陈述。'
new_q = r'当前队列（2026-11-02 第十五次改写）：① 桶级 Hall 的纸面证明——先证“每个坏对存在宽 $\le2$ 的合法搬移”，再证“同桶内不存在两坏对皆唯一搬移”（该规则无关障碍在六图上 $0$ 例，R2136-C）；② 若 ① 不闭合，转攻 $\vert A\vert=2$ 的搬移类型学（$K_{3,3}$ 的 $28/40$ 与三棱柱的 $52/65$ 为共顶点 2-星，其余为“两条各触一终端”），并给出可证的 2-星归约；③ 若两轮内不闭合，收束为独立性陈述与已证族清单，并把 $T_{\rm c}\succeq0$ 作为独立开问题陈述。'
rep(old_q, new_q, 'queue')

# 5. R2116-A in-place errata
old_2116 = r'据此 $\Delta_{ef}=Z_{u\nsim v}(H)Z_{v\nsim w}(H)-Z_5(H)Z(H)=ab+ac+bc+c^2+ce-ne=T_{\rm c}$，即四形与连接形恒等（随机边权 $12/12$ 核对）。故 R2106-A(iii) 的“两者差 $Zc$”与“$C_5$ 定义域反例”作废，D-350 撤回。新读法：$T_{\rm c}=Z[ZP(u\nsim v)P(v\nsim w)-Z_5]$，即 MTP 等价于 $Z_{u\nsim v}Z_{v\nsim w}\succeq Z_5Z$（逐单项）。'
new_2116 = r'据此四形与连接形恒等（随机边权 $12/12$ 核对）。故 R2106-A(iii) 的“两者差 $Zc$”与“$C_5$ 定义域反例”作废，D-350 撤回。勘误（R2136-A）：本条原写的 $Z_{u\nsim v}Z_{v\nsim w}-Z_5Z=ab+ac+bc+c^2+ce-ne$ 与“$u\sim v$ 类读法”均非 $\Delta$；正确为 $Z_{u\nsim v}Z_{v\nsim w}-Z_1Z=ab+ac+bc+c^2+cn-ne$（$z_{11}=Z_1$），即 MTP 等价于 $Z_{u\nsim v}Z_{v\nsim w}\succeq Z_1Z$（逐单项）。'
rep(old_2116, new_2116, 'r2116')

# 6. R2136 block appended at end of 5.18
anchor6 = '\n## 6 严格下界机器\n'
block = (
r'''
R2136-A（类形的正确形态与三形恒等；PROVED-恒等式加穷举门）：$\Delta_{ef}$ 的类形为 $\Delta_{ef}=Z_{u\nsim v}Z_{v\sim w}-Z_1Z=ab+ac+bc+c^2+cn-ne=R^{uv}R^{vw}+ZR^{uw}-2ZZ_5$。一行机制：$z_{11}=Z_1$（$F+\{e,f\}$ 无圈当且仅当 $u,v,w$ 落在三个不同 $F$-分量），故 $\Delta=z_{10}z_{01}-z_{00}z_{11}=(n+b+c)(n+a+c)-Zn$。门：$n\le4$ 全部图与三元组 $396$ 例，本式 $396/396$、连接形 $396/396$、$+ce$ 版 $150/396$、$-Z_5Z$ 版 $0/396$、无 $c^2$ 的旧 $T_{\rm s}$ $150/396$；$n=5$ 全部图 $15\,360$ 例，本式与连接形均 $15\,360/15\,360$，$+ce$ 版 $3\,840$；多元重数口径（$x^Fx^G$ 记作重数并 $F+G$）$17$ 例含 $Q_3$ 的 $27\,305$ 单项全等。勘误：§0.0 与 R2116-A 的“$+ce$”应为“$+cn$”、“$-Z_5Z$”应为“$-Z_1Z$”；R2117-A 的 GOOD''/BAD'' 及其读数（$C_5$ 的“$90$ 坏对/59 桶”）系该错式产物，不再作为 $\Delta$ 的证据（其 $v3$ 移动族 Hall 读数需在真式下重算）。

R2136-B（桶级记账恒等式与单坏格再确认；PROVED-组合加门）：对每个边重集 $\mu$，$[x^\mu]\Delta=P(\mu)-N(\mu)$；$N$ 为 $(1,5)$ 类对数（$F$ 全分离、$G$ 全连通），$P$ 为五好格带权计数（$\{1,uw\}$、$\{uv,vw\}$、$\{uv,uw\}$、$\{vw,uw\}$ 权 $1$；$\{uw,uw\}$ 相异权 $2$、对角权 $1$）。门：$C_3$ $5$ 桶、$C_5$ $45$、$W_4$ $670$、$K_{3,3}$ $3\,505$、三棱柱 $3\,254$ 桶零失配；五图 $\Delta$ 的负系数恒 $0$（三棱柱为新增覆盖）。读法：单坏格结论在真式下重新成立，且 $P-N$ 的等式形态给出逐桶判据的精确口径。

R2136-C（规则注入 no-go、碰撞解剖与桶级 Hall 证书；PROVED-一行加计算）：碰撞解剖（PROVED）：同一桶内两条坏对若映到同一像，则 $F_2=F_1-e_2+e_1$、$G_2=G_1+e_2-e_1$（互换一条边），由 $F'=F_i+e_i$、$G'=G_i-e_i$ 一行得。规则读数（宽 $\le2$ 回退，min-lex）：溢出桶 $C_5,C_6,C_7,W_4,K_{3,3,}$ 三棱柱 $=0,0,0,1,12,64$；max-lex $=14,66,273,180,1\,450,1\,283$；端点锚定 $=0,0,0,27,198,71$。故 R2133-A 的“$13$ 桶”是九图电池读数（缺三棱柱），规则选择路线不可行。桶级 Hall：宽 $1$ 在 $K_{3,3}$ 失败 $17$ 桶、三棱柱失败 $20$ 桶；宽 $2$ 全通过（含坏桶数 $C_5$ $37$、$C_6$ $106$、$W_4$ $538$、$K_{3,3}$ $2\,375$、三棱柱 $2\,198$）。$\\vert A\\vert=2$ 的类型：$K_{3,3}$ $28/40$、三棱柱 $52/65$ 为共顶点 2-星，其余为“两条各触一终端”的非星型。诚实项：Hall 只在五图电池上核验，非证明；“同桶无两坏对皆唯一搬移”在 $C_5,C_6,C_7,W_4,K_{3,3},$ 三棱柱六图上 $0$ 例，与宽 $2$ 闭合一致但不等价。脚本 `r2136_audit.py`、`r2136_mtp.py`、`r2136_verify2.py`、`r2136_rule.py`、`r2136_hall.py`、`r2136_buckets.py`（research/finiten）。
''')
rep(anchor6, '\n' + block + '\n## 6 严格下界机器\n', 'append')

# 7. 11.2 withdrawal
anchor11 = '### 11.3 口径与实现踩坑（D 表精简）'
add11 = (r'勘误（R2136-A）：R2116-A 的分离事件形 $-Z_5Z$ 与类形 $+ce$ → 替代 $-Z_1Z$ 与 $+cn$；'
         r'R2117-A 的 GOOD-BAD 类对读法及“$C_5$ $90$ 坏对/59 桶”等读数系错式产物，作废。' + '\n\n')
rep(anchor11, add11 + anchor11, '112')

# 8. 10.5 queue head
old_105 = r'队首（2026-11-02 第十四次改写）：靶 $=$ MTP $=$ $T_{\rm c}$ 的多元系数非负。'
new_105 = r'队首（2026-11-02 第十五次改写）：靶 $=$ MTP $=$ $T_{\rm c}$ 的多元系数非负。'
rep(old_105, new_105, '105a')
old_105q = r'队列：① 对 $13$ 个碰撞桶与 $K_{3,3}$ 型 $\vert A\vert=2$ 对做结构分类，给出可证的次选规则；② 把臂切三型写成 Hall 条件的“按臂分派”，$m=v$ 支用 $u/w$-臂对称处理；③ 若两轮内不闭合，收束为独立性陈述与已证族清单，并把 $T_{\rm c}\succeq0$ 作为独立开问题陈述。'
new_105q = r'队列（R2136-C 改写）：① 桶级 Hall 的纸面证明（宽 $\le2$ 已在五图上闭合；规则注入整族判为电池假象，三棱柱单图即溢出 $64$ 桶）；② 若 ① 不闭合，转攻 $\\vert A\\vert=2$ 的类型学（2-星与非星两型）与可证的 2-星归约；③ 收束条款不变。'
rep(old_105q, new_105q, '105b')

# 9. statistics
with io.open(P, encoding='utf-8', newline='') as f:
    pass
n1 = s.count('\n')
b1 = len(s.encode('utf-8'))
old_st = r'本文统计：约 1 966 行'
new_st = f'本文统计：约 {n1} 行'
rep(old_st, new_st, 'stat')

with io.open(P, 'w', encoding='utf-8', newline='') as f:
    f.write(s)

n2 = s.count('\n')
b2 = len(s.encode('utf-8'))
print('lines', n0, '->', n2, 'delta', n2 - n0)
print('bytes', b0, '->', b2, 'delta', b2 - b0)
