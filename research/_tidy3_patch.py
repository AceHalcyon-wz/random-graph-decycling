
# -*- coding: utf-8 -*-
import io, re, shutil, time
P='随机图去环数.md'
BK='logs/backups/随机图去环数.md_pre_tidy3_%s.md'%time.strftime('%Y%m%d_%H%M%S')
shutil.copy2(P,BK)
s=io.open(P,'r',encoding='utf-8',newline='').read()
L=s.split('\n')
i0=next(i for i,l in enumerate(L) if l.startswith('**审稿结论（R1582 里程碑）'))
i1=next(i for i,l in enumerate(L) if l.startswith('**审稿结论（R1502 里程碑'))
rows=[
"**逐里程碑审稿结论（压缩表；增量 $=$ 公式/数字，缺口见 §12.3 硬伤表与对应 GAP 行）**",
"",
"| 里程碑 | 增量（公式 / 数字） | 缺口 |",
"| --- | --- | --- |",
"| R1502 | 窗口收窄到核（$\\min\\deg\\ge3$）且 $1.5n\\le m\\le2n-5$；$m\\ge2n-3$ 由 R1500-A（$S=0$）、$m=2n-4$ 由 R1502-A（$S=-(c_{PS}+c_{PP})$）覆盖（$670$ 判决，无纸面证明） | 恒等式 (I) 纸面；桶级 L1/L2 未纸面化；三角形商图非局部双射未构造 |",
"| R1509 | 残余 $=$ 两条精确陈述：(i) $m=2n-4$ 恒等式（GAP-60，已排除三条局部架构）；(ii) 爬升引理（GAP-61）；无余量紧性（R1509-F）$\\Longrightarrow$ 只能精确证 | (i)$+$(ii) 闭合 $\\Longrightarrow$ 相邻对 Kahn 全 fugacity（RSA/CPC 级） |",
"| R1513 | $(\\mathrm{CS})\\iff(\\mathrm{CS}\\text{-}\\mathrm R)$（任意多重图 $\\to$ 独立终端 $+$ 非终端 3-核；GPL 染色分解 $+$ trim）；$147816$ 判决审计 | (CS-R) 无纸面骨架且不消耗 GAP-59；终端叶不可消 |",
"| R1515 | $S=\\Delta-c_{PS}-c_{PP}$；$\\Delta\\ge0$、$\\Delta\\le c_{PS}$ 在 $444765$ 判决零违例，终端边图上为定理；死枝乘法引理消去「终端全在一侧」块 | (CS′) 无纸面证明；(CS-R) 仅 $n\\le14$；紧例存在 $\\Longrightarrow$ 无余量 |",
"| R1518 | 分支边分类引理（$4$ 种负类像 $=$ 跨 $(ab)$ 对 $\\times$ Steiner 分支）；单边翻转完美匹配 $102/240$ 失败；度 2 消去；翻转分量 $\\tau$-不变 $3447/3447$，但双层平衡 $L_2=2L_3$ 假 | 分量律全为计算级；不得把双层平衡写为定理 |",
"| R1520 | 撤销 $\\tau$-不变表述（多重集 $\\tau$-对称 $7915/7915$；真不变性反例 $79/7915$）；孤立染色定理（无合法翻转 $\\iff$ 分块双生成树）；$(S,I)\\to$ 负类距离 $\\le3$ | 多重集对称无纸面；距离 $\\le3$ 纯计算 |",
"| R1521 | 分层引理：全局层和常数 $\\to$ 分量级层窗/二分 | 初等；否证只清理表述 |",
"| R1522 | $\\tau$ 是翻转图自同构 $\\Longrightarrow$ 分量 $\\tau$-二分（取消混合 $\\tau$ 表述）；二步配对 / 桶三对称 / 层局部化 / 朴素删缩递归四条 no-go | GAP-63 压到「1、2 步均死 $+$ 必须跨层/非局部」 |",
"| R1562/1563 | R1517-A 像表在 $Q_3$（$58176$ 翻转边）零反例 $\\Longrightarrow$ $6$ 允许类可判定判据；$\\Gamma^{\\rm sw}$ Euler 二部（度全偶）且源/靶度数谱逐项相等；$\\Delta$ 的 GPL 引理（$h=2$ $400/400$、$h=3$ $382/382$）；核归约 $\\Delta(U)=2^j\\Delta(\\mathrm{core})$；$5$ 条规则失败 $144/336$ | 度谱对称无机制；核族 $\\Delta\\equiv0$ 未证；GPL 未逐情况列表 |",
"| R1569 | 对称化/无序化恒等式（$16/16$）；$D=4$ 紧染色 $11$ 型对；$Q_3$ 型矩阵；no-go：不换色单边匹配 $64/84$、$\\Gamma^{\\rm sw}$ 完美匹配 $6/20$ 失败；证据窗 $n\\le10$ | 对称化只是改写，不产生不等式 |",
"| R1570 | 加权 $\\Delta$ 判死（sympy 精确，关闭一切保权双射格式）；4 终端 level-4 关系空间 $=$ $78$ 空缺 $+$ $6$ 维 $S_4$-不变（$=$ 一条主关系轨道；$k=3$ 对应 $11$ 坐标 / $1$ 关系 $=\\Delta$）；证据窗 $n\\le12$ | 关系空间形状未联系到 $\\Delta$；$S_4$ 结论是堆叠观测 |",
"| R1571 | level-4 关系空间 $S_4$-分解 $1\\oplus3\\oplus2$，不变部分 $4$ 项显式（$10$ 图零残差）；$k=3,4,5$ 轨道级不变关系各唯一（$k=6$ 样本 $2$ 条） | 一般 $k$ 无干净系数模式 |",
"| R1573 | 单边转移精确判据（$984$ 染色全量门）；度数律 $(2,1)$ / $P_3$ 分解 / Steiner-路径律在显式 $n=7$ 例全失效；「至多跨割一次」假 | $\\Delta=0$ 主体未证 |",
"| R1574 | $\\Gamma$ 无完美匹配且存在 $\\mathrm{outdeg}=0$ 的 $L$ $\\Longrightarrow$ 匹配/单射/规范三格式全死；紧 $\\iff$ 双森林；$k$ 步度数平衡无效 | 剩余格式仅三类：矩阵树/外代数（须非线性）、Möbius 双重划分、值级 |",
"| R1576 | graded 终端装饰双重划分恒等式（任意 $k$；门 $k=3,4,5$）：$V(\\alpha,\\beta;x,y)=\\sum_{\\rho\\ge\\alpha,\\sigma\\ge\\beta}\\mu_k\\mu_k W_{x,y}$；$\\Delta=[z^{2n-m}]T=U(0)$（双森林带符号计数），仅 $m=2n-4$ 有内容 | 相消机制未给出；$T(z)$ 高阶系数无解释 |",
"| R1578 | 独立审计 P1–P4 全 A；$S$ 的非终端叶律 $S(G)=\\frac{x+y}{xy}S(G-e)$（$9/9$）；$S_{\\rm cyc}$ 不整体相消（显式反例）$\\Longrightarrow$ 分级塌缩路线不存在 | 缺 $S$ 的度 2 律 $\\Longrightarrow$ 叶律归纳不闭合 |",
"| R1579–R1581 | 度 2 精确律 $S_{\\rm both}(G)=2S_{\\rm both}(G-z)$；分裂恒等式（$d$ 全域）与化简阶梯（$d=0,1$ 归零；$d=3$ 三光滑图和）$\\Longrightarrow$ GAP-60 归约到非终端 4-核；基例 $n=3,4$ 穷尽；形状定理 $S_{\\rm both}=c\\,x^2y(x-y)$；R1581-A 引理 G $+$ $4$ 类塌缩 | 残差类缺纸面证明；形状定理仅水平 4 验证 |",
"| R1582 | 有序 sgn 口径穷尽门（$15/15+210/210$；对称口径给出 $12/15$、$148/210$ 非零假象）；互补对重组 $d=2,3$ 恒等、$d\\ge4$ 假 $\\Longrightarrow$ 缺口 $=\\mathrm{corr}$（两虚拟树同色的多余和） | $\\mathrm{corr}$ 无闭式；残差类未系统枚举 $n\\ge9$；未排除带权重组 |",
]
new=L[:i0]+rows+L[i1+1:]
s2='\n'.join(new)
# GAP-60 progress digest
L2=s2.split('\n')
j0=next(i for i,l in enumerate(L2) if l.startswith('**GAP-60 进展登记'))
j1=j0
while j1+1<len(L2) and not L2[j1+1].startswith('---'):
    j1+=1
dig=["**GAP-60 进展（R1569–R1583 增量，压缩摘要）**：$\\ell=|A|$ 分级（R1569-F/G）：源 $\\ell=n-3$、紧靶 $\\ell=n-2$ $\\Longrightarrow$ 路径奇数步、二步 walk 空（$1466$ 源），$\\le3$ 步满额（$1$ 步 $32/34,\\dots,619/636$）；终端边/平行边稳健（$210+924+1500$，R1569-H）。R1576：$V(\\alpha,\\beta;x,y)=\\sum_{\\rho\\ge\\alpha,\\sigma\\ge\\beta}\\mu_k(\\alpha,\\rho)\\mu_k(\\beta,\\sigma)W_{x,y}(\\rho,\\sigma)$。R1579–R1581：$d=2$ 律 $2S_{\\rm both}(G-z)$、分裂恒等式（$d$ 全域）、$d=0,1$ 归零 $\\Longrightarrow$ 非终端 4-核。R1582：$d=2,3$ $\\mathrm{TOT}=S_{\\rm both}$、$d\\ge4$ 假。R1583：残差族 $n\\le11$ 形状。"]
L3=L2[:j0]+dig+L2[j1+1:]
s3='\n'.join(L3)
io.open(P,'w',encoding='utf-8',newline='').write(s3)
print('backup',BK)
print('before bytes',len(s.encode('utf-8')),'after',len(s3.encode('utf-8')))
print('before split',len(L),'after',len(L3))
