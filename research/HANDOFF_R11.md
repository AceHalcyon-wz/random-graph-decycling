# 交接笔记（第 11 轮，2026-10-23，交给 Zcode/glm-5.3）

## 0. 目标与纪律
- 终极目标 **P1a**：ER 随机图 $\mathbb G(n,c/n)$ 的去环数 $\varphi/n$ 与伪森林去环数 $E_0/n$ 渐近常数完全合拢（文献：Kahn / Grimmett–Winkler / arboreal gas 负相关族）。P2/P1b 侧提供机制即推进。
- 主文档：`随机图去环数.md`（**2279 行 / 512343 B**，唯一 `$` 奇偶异常行是 pre-existing 的 R1513 审稿结论行）。每轮必须至少一条可独立复核新陈述并**即时入档**（§9 正文 + 附录 A 台账 + §10.2 GAP 表 + §12.3 硬伤 + 附录 B 坑表 + A.5 索引）。
- 数值底线：禁伪造/挑选数据；未核验数值不进证明链；随机采样 100% 通过常是假象（D-197/D-251）。

## 1. 当前主线：§9 相邻对 Kahn 边界恒等式（GAP-60）
- 对象：$m=2n-4$（水平 $2n-m=4$）、3 终端 $(g,a,b)=(0,1,2)$、**有序** sgn 口径
  $\mathrm{sgn}=+[(S,I)]-[(P,T_1)]-[(P,T_2)]-[(T_1,T_2)]$（$S=\bot$、$I=\top$、$T_1=\{g,a\}$、$T_2=\{g,b\}$、$P=\{a,b\}$）。
  $S_{\rm both}(G)=u\,x^3y+v\,x^2y^2$，$\Delta=u+v$（**不是** $u-v$，见 D-263）。
- 目标定理：**形状定理** $u=-v$，即 $S_{\rm both}(G)=c_G\,x^2y(x-y)$（严格强于 $\Delta\equiv0$）。

## 2. 已建立的化简阶梯（本轮核心产出）
| 非终端顶点 $z$ 的度 $d$ | 律 | 状态 |
|---|---|---|
| $d=0$（孤立非终端） | $S_{\rm both}\equiv0$（$c_A+c_B=2<4$ 真空） | PROVED + 门 120/120 |
| $d=1$（非终端叶） | $S_{\rm both}\equiv0$（同侧 $c_A+c_B=3$ 真空） | PROVED + 门 120/120 |
| $d=2$ | $S_{\rm both}(G)=2S_{\rm both}(G-z)$ | **R1579-A PROVED**，门 40/40；水平 5 反例 5/6 |
| $d=3$ | $S_{\rm both}(G)=\sum_{\{i,j\}}S_{\rm both}((G-z)+x_ix_j)$（三个"光滑"图和，无强制项） | R1580-A PROVED，门 40/40 |
| $d\ge4$ | 分裂恒等式 $S_{\rm both}(G)=\sum_{F\ \text{混合}}S_{\rm both}(\hat G_F;\text{强制色})$，$\hat G_F=(G-z)+T_F+T_{\bar F}$（虚拟边 $d-2$ 条 ⟹ 水平恒 4） | PROVED 骨架；$d=4$ 门 12/12 |
- 由此 **GAP-60 归约到「残差类」= 所有非终端度 $\ge4$**；残差类由度记账得**三终端度之和 $\le4$**（D-265）。
- **R1582-A（no-go）**：想用"互补对重组 + 归纳"闭合残差类不行：$\mathrm{TOT}(z):=\sum_{\{F,\bar F\}}S_{\rm both}(\hat G_F)$ 在 $d=2,3$ 恰等于 $S_{\rm both}(G)$（统一 R1579-A 与 R1580-A 的机制），但 $d\ge4$ 失败（比值不恒定；存在 $S_{\rm both}(G)\equiv0$ 而 $\mathrm{TOT}\ne0$ 的反例）。缺口精确化为 $\mathrm{corr}=\mathrm{TOT}-S_{\rm both}(G)$（"两虚拟树同色"多余项之和，恒形状）。
- 基例：$n=3$（全 3 图，$S_{\rm both}=x^3y-x^2y^2$）、$n=4$（全 15 图）、$n=5$（全 210 图）形状全成立。
- 第三方独立实现（graded-proof）：R1581-A 引理 G 闭式、K 表 rank 3、四类塌缩、$m\ge2n-3$ 自动。

## 3. 下一步（按优先级）
1. **残差类**：把 $\mathrm{corr}$ 按颜色（两树同 $A$ / 同 $B$）拆分，试与度 $d-1$ 点律或"终端删点律"对接；或用带权重组 $\sum_f w_f \mathrm{TOT}_f$ 抵消 $\mathrm{corr}$。
2. 试**终端叶律**（残差类必有终端 $\deg\le1$，孤立终端已可证 0；叶情形缺律）。
3. 用 R1581-A 的四类塌缩，把残差类 $N_{22}$ 块与矩阵树/电阻量对接（$pq-x^2=\tau b$ 型恒等式已在 §4.5 R1555-A 建立：Gram 行列式形态）。
4. 若残差类攻不动，转 (L) 侧：GAP-11/35/42 的构造—熵 / 剖面路线（值级、单一物理点 $t=e^{\beta^*}$，带 $e^{o(n)}$ 松弛）。

## 4. 工具与机制（务必遵守）
- **写入机制（唯一安全路径）**：JS 端 JSON.stringify(payload) → 写 `research/_rXXXX_payload.json` → Python 脚本 json.load 读入 → shutil.copy2 备份到 `logs/backups/` → io.open(...,newline='') 读写 → find(prefix) 断言 startswith 唯一 → 按索引插入 → 打印行数/字节/tabs/CR/$ 奇偶。
- **JS 的 String.raw 模板里绝不能出现裸反引号**（会终止模板）；文档里需要的反引号在 payload 里写占位符，Python 端 replace 成 chr(96)。
- 严禁用 read 工具的输出整体回写大文档（read 会截断到约 36K 字符，曾毁档；恢复靠 DSH 捕获库，见 D-196）。大文档一律 io.open。
- 独立脚本**自带 DSU**（research/r1531a_Rrec.py 无 forest/label）；run_code 内联有 120s 死线，长任务用 ops_bash(run_in_background:true) + job_output；中文打印加 PYTHONIOENCODING=utf-8。
- 最近脚本：research/r1580a_shape.py（shape/强制部分和/deg3 分解）、r1580b_core.py、r1580c_d4.py、r1582c_gate2.py（sgn 口径穷尽门）、r1582d_pair.py（补对重组）、r1582e_ratio.py（比值分布）、r1583a_residual.py（残差类构造测试）。

## 5. 文档锚点（当前 2279 行版）
- §9 标题 ~1071；§9.4 正文 R1579-A–R1582-A 在 **1350–1357**；审稿结论（R1582 里程碑）**1357**。
- §10.2 GAP 表：**GAP-60** 行 ~1398（行尾无竖线，追加用 rstrip()+text）。
- §12.3 硬伤表：H-bs 1703 附近。
- 附录 A 台账：R1579-A..R1582-A 在 **1919–1928**；附录 B 坑表 D-262..D-269 在 **2080–2092**；A.5 索引两处已改到 R1582。

## 6. 团队状态
- 全部 teammate 均已 inactive 且报告已收（lit-hunter、edge-char、verify-1551、boundary-solver、lit-1574、verify-1576、graded-proof）。笔记在 research/notes_r15*.md。无未完成共享 task。
