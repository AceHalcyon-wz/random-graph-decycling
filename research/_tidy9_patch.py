
# -*- coding: utf-8 -*-
import io, shutil, time
P='随机图去环数.md'
s0=io.open(P,'r',encoding='utf-8',newline='').read()
print('PRE bytes',len(s0.encode('utf-8')),'split',len(s0.split(chr(10))))
BK='logs/backups/随机图去环数.md_pre_tidy6_%s.md'%time.strftime('%Y%m%d_%H%M%S')
shutil.copy2(P,BK)
L=s0.split(chr(10))
def idx(pfx, after=0):
    hits=[i for i,l in enumerate(L) if i>=after and l.startswith(pfx)]
    assert len(hits)==1, (pfx,hits)
    return hits[0]
a=idx('## 11. 工程、验证与算力'); b=idx('## 12. 审稿结论', after=a)
sec11=[
"## 11. 工程、验证与算力","",
"**架构与算力**：五环节流水线 decycling/（graphthy / combinatorics / statphys / numerics，唯一实现源）→ pipelines/（数值计算）→ 求解 → 证书 → 归档。环境：Windows 11、Ryzen 7-H255（8C16T）、RTX 5060 Laptop 8 GB、24 GB DDR5；纯 CPU NumPy（随机访存主导，GPU 无收益）。","",
"**工程纪律**：① 碎片化落盘 $+$ 断点续跑（整表并行池曾在会话刷新时静默死亡）；② 同族独立计算逐条独立后台启动（$\\le8$ 并行），严禁单 bash 内 for 排队；③ 热循环向量化（§BT§np.cumsum§BT§ / §BT§np.maximum.reduceat§BT§），禁 dict/list 标量循环；④ $>10$ 分钟计算前过三查：适定性（失败模式已文档化）、效率（向量化/复杂度）、既有机器审计。","",
"**验证协议**：每台机器 $\\ge1$ 条独立路径（暴力枚举、Fraction 精确、配对 MC、sympy 符号）；重算同一机器输出**不算**独立验证；构造型证书三查（独立并查集、与严格下界 $\\ell$ 相容、显式 §BT§isdeleted§BT§ 计数）；外部结果入链前三查（量纲、量级可行、与已证界相容；否则标 §BT§UNVERIFIED§BT§）；数值判定：能精确者一律精确，浮点违例先精确复核，误差不随步长缩小视为结构性。","",
"**SA 与有限 $n$**：SA 证书（并查集保守激活 $+$ 剥叶 $+$ 几何降温；$d=3$、$n=8000$ 命中 $2001=\\lceil8002/4\\rceil$）；$n=10^6$ 的 2-核剖面与 BP 不动点常数吻合至 $10^{-3}$；迭代证书系统性高于 $u^*$ 约 $0.012$（方向正确）。","",
"---","",
]
L=L[:a]+sec11+L[b:]
a=idx('## 附录 F'); b=idx('## 附录 G', after=a)
appF=[
"## 附录 F 计算任务矩阵（机器 $\\vert$ 判据 $\\vert$ 落盘；未注者落盘 $=$ 脚本同名 JSON）","",
"| 假说 / 路线 | 机器 | 判据 |",
"| --- | --- | --- |",
"| R1036 负荷形式 $=$ LP | finiten/verify_loadform_duality.py | 相对误差 $\\le10^{-6}$；L1 $20/20$ 于 $1.3\\times10^{-16}$ |",
"| R1036-A 低度地板；R1041 $w$-恒等式；R1043 核泛函下界 | 同上 | 违例 $=0$；随机 $s$（每点 20 组）零违例；$\\mathcal K\\ge\\frac12\\sum(1+\\frac1{d_v-1})$ |",
"| L-U / L-U$'$ / L-U$'''$ 三量互校 | verify_nu_dual.py small | primal $=$ 完整双 $=$ 约化双（$\\le2\\times10^{-15}$） |",
"| R962 $C\\sqcup F$ 分解 | verify_decomp_R962.py | 零失配（$n\\le5$ 全枚举） |",
"| conj:ULC-pf；conj:Hqconcave | verify_ulc_pf.py | 反例搜索（$n\\le10$ $+$ 对抗族） |",
"| conj:gapone | verify_gapone.py（内建扩张器筛选） | $\\mathrm{gap}\\le1$，$n\\le40$ 逐规模分布 |",
"| conj:pfsmallgap | verify_conj_pfsmallgap.py | gap 不随 $n$ 增长（$n\\le400$） |",
"| $\\delta(11)/\\delta(12)$ 热指纹 | theta_rs_refine.py --d 11/12 | 落 R908-A 预注册区间，$N=262144$ 三 seed |",
"| M2 统一猜想 | e0_reg_d6swap.py 5/6/7 | 偏差 $=\\lceil\\cdot\\rceil$ 离散效应，$n\\le150$ |",
"| R1039-A LP 间隙相变 | verify_ownership_lp.py 放量 | 间隙 $o(n)\\to\\Theta(n)$ 转折点 |",
"| R1044-A/B/E、C/D | finiten/lp_load_field.py validate/_struct/scale | 相对误差 $\\le10^{-9}$；零违例；tax 无 $1/n$ 尾 |",
"| R1045 同图 LP vs $n-E_0$ | lp_vs_e0_gap.py | $g_n$ 标度；$\\mathrm{LP}=nd/(2(d-1))$ |",
"| R1046 二机互校 $\\theta_{RS}$ | statphys/theta_rs_c3_tail.py | 与 $1-\\lim\\mathrm{LP}/n=0.1330$ 对表，差 $<5\\times10^{-4}$ 即停（得 $0.1347\\pm0.0004$） |",
"| R1065–R1068 annealed 鞍点；R1066 规范形；R1069 斜率 | pf_anneal_saddle2.py、pf_quench_normalform.py（221 精确谱）、pf_contact_slope.py | $\\xi^*=1-\\frac1{2\\lambda}$；$E_0=n-k_{\\max}$ 全过、凹性违例 $0$；$a$ 的 $J$-窗（$J=3/5/8$）稳定 |",
"| R1138 阻断乘积式；R1159-GAP-35(c) $\\alpha$-标记率 | blocking_product_formula.py、pf_n0_egf $+$ 环部标记 | 两端逐位差 $=0$；判据差 $\\Theta(1)$ 即可否证（已执行：全层负判决） |",
"| R1179-A LP 升表外推 | lp_load_field.py scale、r1281c_lp_ipm.py | $n\\ge10^5$ 上漂移 $\\le0.005$ |",
"| R1219/R1220 Rayleigh 数值证书 | rayleigh_symbolic_proof.py、rayleigh_extended_verification.py | $K_5$ 对边 $\\Delta>1.2\\times10^4$、Petersen $>8.2\\times10^{12}$，零违例 |",
"| R1337 Level-3 五类；R1488 逐 $\\nu$ 桶 | r1337_level3_recursion.py、r1488_nu_bucket.py | sympy 零残差、删-缩 $200/200$、闭式 $7258/7258$；$n=6$ $804$ 实例、$n=7$ $450$ 实例违例桶 $0$ |",
"| R1221-A 独立读数 | true_limit_final.py | 报 $\\varphi/n\\approx\\theta_{RS}+0.125$，与已证上界不相容（$c{=}6$：$0.4593>u_\\infty=0.34731$）$\\Longrightarrow$ 判为口径/实现问题 |",
"",
"**执行纪律**：逐条独立后台启动（禁 for 排队）；每阶段 §BT§print(flush=True)§BT§；独立 JSON $+$ 断点续跑；§BT§try/except§BT§ 单点包裹；结果按成功/超时/未完成三类计数回写。**已归因失败**：L1 $6/9$、L2 $0/9$ 失败源于 L-BFGS-B 在非光滑 $\\max$ 处停滞与实例未按 $\\min d_v\\ge2$ 筛；改 epigraph-LP 后 L1 $20/20$、L2 $20/20$、L3/L4 零违例。","",
"---","",
]
L=L[:a]+appF+L[b:]
s='\n'.join(L).replace('§BT§', chr(96))
io.open(P,'w',encoding='utf-8',newline='').write(s)
print('backup',BK)
print('POST bytes',len(s.encode('utf-8')),'split',len(L))
chk=s.split(chr(10))
print('tabs',sum(1 for l in chk if chr(9) in l),'CR',sum(1 for l in chk if chr(13) in l))
print('odd-dollar',[i+1 for i,l in enumerate(chk) if l.count('$')%2==1])
