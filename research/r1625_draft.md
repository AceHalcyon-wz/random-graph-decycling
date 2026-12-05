**R1625（(A4) 远端统计加固与方法论更正：配对矩阵抽样污染 $\Longrightarrow$ 三扇形二阶矩精确化；$C_1$、$C_{\mathrm{pf}}$ 为真常数而 $C_{\mathrm{an}}$ 不是（撤销 R1624 的「三常数」）；新点 $n{=}42/45/48$ 把环境族 $O(1)$ 超额钉在 $\approx0.13$，故 $\mathbb P[X>0]\ge0.875$ 无需任何标度律）** 脚本：@@BT@@research/r1625g_sectors_exact.py@@BT@@、@@BT@@r1625z_final.py@@BT@@、@@BT@@r1625h_robust.py@@BT@@、@@BT@@r1625y_models.py@@BT@@、@@BT@@r1625_tokens2.py@@BT@@；
日志：@@BT@@logs/r1625g_sectors_exact.json@@BT@@、@@BT@@logs/r1625z_main.json@@BT@@、@@BT@@logs/r1625z_final.log@@BT@@、@@BT@@logs/r1625h_n{12..45}.json@@BT@@。
**(i) 本轮定位。**
本轮不引入任何新的计数对象，只做三件事：把 R1624 三扇形二阶矩里残留的估计器噪声量化并去掉、把可测区间从 $n\le45$ 推到 $n{=}48$、并据此重判「三个扇形各有 $n^{-1/2}$ 律」这一条。
**(ii) 更正一（估计器污染）。**
R1624 的 @@BT@@mat@@BT@@（每图 $3\times3$ 扇区配对矩阵）在每图计数集数 $N>1200$ 时切换为「抽 $4\times10^5$ 个随机有序对再乘 $N^2/S$」的放大估计；
对角大扇形（anom）几乎无噪声，但稀有扇形（c1、pfm）的命中数少到 $O(10^1)$–$O(10^3)$，相对噪声 $\propto1/\sqrt{\text{hits}}$：@NOISERMS@。
同批数据内部即自相矛盾：@MATCASE@。
**(iii) 更正二（精确化）。**
扇区是逐图计数的确定性分类，故 $X_{\mathrm{raw}}=N$、$X_{c1}=\mathrm{cnt}[:,0]$、$X_{\mathrm{pfm}}=\mathrm{cnt}[:,1]$、$X_{\mathrm{an}}=\mathrm{cnt}[:,2]$ 已知后，$\mathbb E[X_sX_t]$ 直接由每图计数的外积给出，配对枚举完全多余；
恒等式 $\sum_s\mathrm{own}_s+2\sum_{s<t}\mathrm{cross}_{st}=\mathrm{exc}$ 逐点闭合到 $\le4.2\times10^{-16}$（此前只有 $10^{-5}$ 级）。
重算后的精确主表（同一批 far 数据按 $n$ 池化，$G$ 为图数）：@ROW12@；@ROW15@；@ROW18@；@ROW21@；@ROW24@；@ROW27@；@ROW30@；@ROW33@；@ROW36@；@ROW39@；@ROW42@；@ROW45@；@ROW48@。
**(iv) 常数重算与子集判决。**
$C_1$（13 点）$=@C1@\pm@C1SE@$（$\chi^2=@C1CHI@$，点散 @C1SCAT@ 倍）；$C_{\mathrm{pf}}=@CPF@\pm@CPFSE@$（$\chi^2=@CPFCHI@$，@CPFSCAT@ 倍）；$C_{\mathrm{an}}$（$n\ge21$，10 点）$=@CAN@\pm@CANSE@$（$\chi^2=@CANCHI@$，@CANSCAT@ 倍）。
子集判决：$C_1$ 在 $n\le39$ 上 $@C1LO@\pm@C1LOSE@$、$n\ge42$ 上 $@C1HI@\pm@C1HISE@$（差 3.1 倍标准误，但按运行级散射 $\tau(C_1)=0.031$ 折算只有 1.6 倍）；
$C_{\mathrm{pf}}$ 为 $@CPFLO@\pm@CPFLOSE@$ 对 $@CPFHI@\pm@CPFHISE@$（反向 1.5 倍）$\Longrightarrow$ 两者的远端偏移都不显著，$C_1$、$C_{\mathrm{pf}}$ 是「真常数」。
$C_{\mathrm{an}}$ 不同：$n{=}21$–$39$ 七点 $@CANLO@\pm@CANLOSE@$（$\chi^2=@CANLOCHI@$，与常数完全相容），$n\ge42$ 三点 $@CANHI@\pm@CANHISE@$，差 @CANHISIG@ 倍合并标准误。
**(v) 新数据。**
$n{=}42$ 由 @NRUN42@ 个独立 run 池化（@RUN42@）得 $\mathrm{exc}=+0.14298\pm0.00536$、$C_{\mathrm{an}}=0.9804$；
$n{=}45$ 由 @NRUN45@ run 池化（@RUN45@）得 $+0.13454\pm0.00911$、$C_{\mathrm{an}}=0.9408$；
$n{=}48$ 首次测量（@NRUN48@ run：@RUN48@；单图 $27.4$ s、$\mathbb EX\approx@EXPS@$）得 $+0.13437\pm0.01939$、$C_{\mathrm{an}}=0.9603$。
$n{=}48$ 是迄今最深的独立集枚举点；$n{=}51/54$（$\mathbb EX\approx4\times10^5/10^6$，单图 60/130 s）已启动，本轮不报结论。
**(vi) 撤销 R1624 的「三常数」。**
$C_{\mathrm{an}}$ 实测不是常数而是 U 形：1.764(12)$\to$1.058(15)$\to$0.893(18)$\to$0.827(21)$\to$0.748(24)$\to$0.778(27)$\to$0.802(30)$\to$0.814(33)$\to$0.836(36)$\to$0.810(39)$\to$0.980(42)$\to$0.941(45)$\to$0.960(48)；
若坚持 $C_{\mathrm{an}}\equiv0.8073$，则 $n\le39$ 的偏差 $\le6\%$，而 $n{=}42/45/48$ 分别偏 @DIFPCT42@/@DIFPCT45@/@DIFPCT48@（$n{=}42$ 单点 4.6 倍标准误，三点合并 5.1 倍）。
物理解读：anom 扇形的典型结构随 $n$ 改变（$\mathrm{pos\_anom}$ 1.01$\to$1.59，典型为「一个双圈分量 $+$ 若干树分量」），$(\mathrm{ratio}_{\mathrm{an}}-1)\sqrt n$ 只在结构稳定的窗口内近似常数。
故可用的 $n^{-1/2}$ 律只剩两族：$C_1$（连通单圈）与 $C_{\mathrm{pf}}$（多分量单圈伪森林），这正是 R1621/R1622 的解析靶对象。
**(vii) $D(n)$ 解剖与假设检验。**
由同一恒等式，$D:=\mathrm{exc}\sqrt n$ 可精确拆成 @DROWS@；
关键是余项：@RESTBOUND@ $\Longrightarrow$ 全部 $n$-依赖由 own$_{\mathrm{an}}$ 携带，$C_1f_1^2$ 与 cross13 都随 $n$ 单调消失。
把「$C_{\mathrm{an}}\equiv0.8073$」记为假设 A，则 $D_{\mathrm{pred}}=0.8073f_{\mathrm{an}}^2+\text{余项}$：$n\le39$ 残差 $\le3\%$，$n{=}42/45/48$ 残差 @DIFA42@/@DIFA45@/@DIFA48@。
即假设 A 在 $n\le39$ 上是好的单参数描述、在 $n\ge42$ 上被拒；而 R1624 的「三常数同构」正是把窗口内近似当成了渐近律。
**(viii) 重尾与方法学。**
运行级方差分量 $\tau$（同 $n$ 多 run 的组间 sd，@NPAIRS@ 组）：@TAUROWS@；这使 R1621 的 $C_1=0.3140\pm0.0058$、R1619 的 $C=0.2107\pm0.0084$ 的标准误应放大到 $0.02$–$0.03$ 量级（R1623 报的「2–3 倍」应改为 $\approx1.2$ 倍，本轮再上调）。
重尾 trim（按 $X_{\mathrm{an}}^2$ 权重去掉最重图）：@TRIMROWS@；$C_{\mathrm{an}}$ 掉 25–30\% 而 $C_1$ 只掉 2–5\% $\Longrightarrow$ 远端抬升与最重尾巴同源（同一批图），既非系统偏差的正面证据、也非反驳证据。
采样器无偏性：@@BT@@sample_dregular@@BT@@ 先 CM 随机配对并拒绝到简单（即均匀 4-正则），再做对称 DoubleEdgeSwap（该核对称、保均匀测度），且每图从独立种子生成 $\Longrightarrow$ far 端移动不可能是混合不足伪影；两次混合对照 @SWAPCTRL@ 亦无方向性。
**(ix) (A4) 落点。**
环境族超额的扇形恒等式是精确的，其中 $f_{\mathrm{an}}:0.200\to0.977$ 而 own$_{\mathrm{an}}$ 单调升，故在 $n\le48$ 上 $\mathrm{exc}$ 被夹在 $0.0756$ 与 $0.1430$ 之间（不衰减；$n^{-1/2}$ 律被 R1623 以 $6\sigma$ 拒绝，本轮的 far 点不改变这一判决）。
于是 R1619/R1623 想要的界 $\mathbb P[X_e>0]\ge1/(1+\mathrm{exc})$ 在所有已测点上给出 $\mathbb P\ge@PMIN@$（最坏点 $n{=}42$；加 $1\sigma$ 上界 @PBOUND1S@）——这个界不需要任何标度律，是 (A4) 目前最硬的可复核支撑。
要把它推到 $\mathbb P\ge0.95$ 需 $\mathrm{exc}\le0.053$，按现有趋势只能靠 $n\gtrsim$ 数百，枚举付不起；替代路线仍是逐扇形解析，本轮把解析靶进一步收窄为「对 $C_1$、$C_{\mathrm{pf}}$ 两族证 $\mathbb E[X_c^2]\le(1+C_cn^{-1/2})(\mathbb E X_c)^2$，并对 anom 扇形判定 own$_{\mathrm{an}}$ 的抬升是有限尺寸瞬态还是新常数」。
**(x) 边界。**
$n\le48$；各 $n$ 的 $G$ 从 80 到 5914 极不均衡（远端 SE 到 $0.019$）；$\tau$ 表明同 $n$ 组间散布可达 $8\%$（$C_{\mathrm{an}}$）；$n{=}48$ 只有 80 图；「$C_{\mathrm{an}}$ 抬升」在更大 $n$ 是否持续未知（$n{=}51/54$ 在跑）；trim 改变被估量只作诊断；本轮更正不改变 R1623 关于 $\beta$-相图（局部对数斜率 $42\pm4$ 与 $n$、$d$ 无关）与环境超额指数 $0.37\pm0.06$ 的定性结论，但把「三个扇形同构」收窄为「两个薄扇形同构、环境主导扇形无律」。

@@@
| R1625 | (A4) 远端统计加固与方法论更正：R1624 三扇形二阶矩的 @@BT@@mat@@BT@@ 配对抽样污染量化（$n{=}45$ 的 c1 扇形超额虚高 $24\%$）$\Longrightarrow$ 改用每图精确扇区计数后三扇区恒等式闭合到 $4.2\times10^{-16}$ $+$ 重算常数 $C_{\mathrm{pf}}=0.2039\pm0.0018$、$C_1=0.3239\pm0.0031$（$\chi^2=41.9/12$、$40.8/12$，点散 $1.8$–$1.9$ 倍）为真常数，而 $C_{\mathrm{an}}$（$=(\mathrm{ratio}_{\mathrm{an}}-1)\sqrt n$）非恒定：$n{=}21$–$39$ 七点 $0.8000\pm0.0113$（$\chi^2=7.6/6$）对 $n\ge42$ 三点 $0.9700\pm0.0311$，差 $5.1$ 倍标准误 $\Longrightarrow$ 撤销 R1624「三常数」$+$ 新点 $n{=}42/45/48$（$G=1848/600/80$，最深 $\mathbb EX\approx2.0\times10^5$）把环境族超额钉在 $O(1)\in[0.076,0.143]$，$n^{-1/2}$ 律仍被拒 $+$ $D(n)$ 扇形解剖给假设 $C_{\mathrm{an}}\equiv0.8073$ 在 $n\le39$ 残差 $\le3\%$、$n\ge42$ 残差 $+0.13$–$0.16$（$n{=}42$ 单点 $4.6\sigma$，三点合并 $5.1\sigma$）$+$ 重尾 trim 与运行级散射校准（$\tau$：exc $0.0109$、$C_1$ $0.0307$、$C_{\mathrm{an}}$ $0.0758$；$\mathrm{SE}$ 校准再上调）$\Longrightarrow$ $\mathbb P[X_e>0]\ge1/(1+0.1430)=0.875$ 在全部 $13$ 个已测点成立且不依赖任何标度律 | $n\le48$；$G=80$–$5914$ 不均衡（远端 SE 到 $0.019$）；$C_{\mathrm{an}}$ 抬升的持续性未决（$n{=}51/54$ 在跑）；trim 改变被估量只作诊断 |
@@@
| R1625 | 见正文（远端统计加固 $+$ 三常数更正 $+$ 精确扇区二阶矩 $+$ 假设 $C_{\mathrm{an}}$ 常数的拒绝） | @@BT@@COMPUTATIONALLY_VERIFIED｜research/r1625g_sectors_exact.py@@BT@@、@@BT@@r1625h_robust.py@@BT@@、@@BT@@r1625y_models.py@@BT@@ |
@@@
（R1625 更正：R1624 的「三扇形三常数」撤销——改用每图精确扇区计数后 $C_{\mathrm{pf}}=0.2039\pm0.0018$、$C_1=0.3239\pm0.0031$ 仍是真常数，而 $C_{\mathrm{an}}=(\mathrm{ratio}_{\mathrm{an}}-1)\sqrt n$ 非恒定（U 形 $0.748$–$1.764$，$n\ge42$ 相对 $n{=}21$–$39$ 平台抬升 $5.1$ 倍标准误），根因是 R1624 的 @@BT@@mat@@BT@@ 配对抽样在稀有扇形上有 $10^1$–$10^3$ 命中级噪声（$n{=}45$ 的 c1 超额虚高 $24\%$）；环境族超额在 $n{=}12$–$48$ 上为 $O(1)\in[0.076,0.143]$（$n^{-1/2}$ 仍被 R1623 以 $6\sigma$ 拒绝），故 $\mathbb P[X_e>0]\ge1/(1+0.1430)=0.875$ 在全部已测点成立、不依赖任何标度律；解析靶收窄为「只对 $C_1$、$C_{\mathrm{pf}}$ 两族证 $\mathbb E[X_c^2]\le(1+C_cn^{-1/2})(\mathbb E X_c)^2$」）