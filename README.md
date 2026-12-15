# AI4MATH — 随机图去环数（最小反馈顶点集）基态密度

**开工**：`AGENT.md`（行为合约 + 文档更新写入规范）、`随机图去环数.md`（数学权威，含 §0.0 当前前线）、`README.md`（运行与数据索引）、`research/README.md`（脚本索引）四份**全文载入**后再动手（不做抽样阅读）。

**核心纪律**：**唯一权威 = `AGENT.md` §1**（七条：不回避困难 / 深度穷尽 / 解题优先 / ≥50 轮自主持续 / 里程碑过"顶刊审稿人"对抗审查 / 交付物规范 / **简洁与去重优先**）；本文件不复制其内容，需要时直接读 `AGENT.md`。

**当前前线**：`随机图去环数.md` §0.0（≤12 行；最新 R、主靶、两条下一动作；每轮原位更新）。开工先读它；不要在本文件或 `AGENT.md` 重建 R 列表，也不要另设前线文件。

**工作流层（2026-11-04 起）**：`AGENT.md §10` 是唯一行为增补，移植 Hyra 2.0 的三层角色与 HyProver 的猜想—证明—独立复核链；研究循环为 T-1-2-3-R-1（问题转化、选路、符号、计算、新上下文复核、记录同步）。`logs/hyra/board.json` 是唯一持久化队列与协作台账，只存调度元数据与证据引用，不存数学结论、不构成第二前线文件。开工先跑 `python tools/hyra_board.py next` 与 `audit`；权威文档写入成功后跑 `python tools/doc_guard.py record`。

**课题单一权威文档**：`随机图去环数.md`（§1 常数与证据地图；§2 P1a 规范形；§3 工具库；§4 补偿不等式；§5 $\Delta$ 侧；§6–§7 下界与上界；§8 空腔；§9 正则图；§10 判死与 GAP；§11 文献/撤回/踩坑（附录 A–D）；§12 当前状态与下一步）。**手稿**：`LaTeX/decycling_ground_state.tex`；**文献包**：`reference/refs-decycling.bib`；**合约**：`AGENT.md`；**运行留档**：`logs/README.md`。

> 组织原则：正文按对象与证明依赖排序、**不按轮次**；历史（撤销值 / 失败路径 / 口径变更）只进附录 D；`R###` / `GAP-##` / `D-##` / `E-##` / `F##` / `H-*` 为不可变锚点（逐条原文见 `logs/backups/decycling_chronological_2026-10-17.md`）；数值唯一权威为 §1 锁定常数表；**不设独立提示词档案目录**（agent 私有目录只放一行指针）。

- 复现：`python run_all.py`（快速档 ~7 分钟，实测 428 s）/ `python run_all.py --full`（完整档 ~35–45 分钟）
- 自检：`python tests/test_decycling.py`（51 项，~6 分钟）
- 可运行性总检：`python tools/verify_r18.py`（语法/导入/产物三层）
- 工作流闸门：`python tools/hyra_board.py selftest`（判别性实例加反例）/ `python tools/hyra_board.py audit`（依赖环、证据包、复核闸门）/ `python tools/hyra_board.py next`（队首任务）
- 总检护栏：`python tools/verify_r18.py --quick` 前后对权威文档取 sha256，模块级写盘脚本跳过导入层执行；总检后仍须 `python tools/doc_guard.py check`（详见 `AGENT.md §10.8`）
- 数值计算须用系统 Python：
  `C:\Users\15272\AppData\Local\Programs\Python\Python313\python.exe`（numpy 2.4 + scipy 1.17 + sympy + mpmath + python-flint）

## 目录结构（按"数据输入 → 建模求解 → 数值计算 → 结果输出 → 可视化"流程组织）

```
AI4MATH/
├── AGENT.md                研究合约（行为 + 文档更新写入规范；≤300 行）
├── 随机图去环数.md         课题单一权威（§0.0 当前前线 + §0–§12 + 附录 A–D）
├── run_all.py              一键复现（流水线阶段调度器）
├── .gitignore              仓库忽略规则（缓存 / 编辑器状态 / 临时抓取）
│
├── decycling/              【建模求解 + 数值计算】核心库 —— 唯一实现来源
│   ├── paths.py              输出目录约定（decycling_results/ 主题子目录）
│   ├── graphthy/             图论与随机图结构
│   │   ├── graphs.py           系综抽样（ER/配置模型/双边交换 MCMC）、CSR、
│   │   │                       剥叶、无圈性验证、有限 n 删除算法
│   │   │                       ⚠ 正则图抽样 d≥6 须用 swap 版（拒绝版接受概率
│   │   │                       ~e^{−(d²−1)/4}，d=10 约 1e−11，见附录 B 的 D-20）
│   │   └── mathcore.py         解析常数：2-核不动点、Ψ(c)、α*(c)、r(c)、
│   │                           定理 D/D* 度阈值删除、流体 u_∞
│   ├── combinatorics/        组合计数与生成函数
│   │   ├── egf.py              森林计数 EGF（对数域精确递推）
│   │   ├── forestcount.py      f_{k,j} 精确对数域 DP（定理 F 独立验证路径）
│   │   ├── condmoment.py       定理 F：m 条件化一阶矩（fk/φ̂/g_m/g_p）
│   │   ├── degcond.py          定理 G：度序列条件化一阶矩（块 EGF 恒等式
│   │   │                       + 尘埃鞍点显式解 + 巨树支 → 1−α_d(c)）
│   │   ├── secondmoment.py     退火二阶矩 W 机器（(z,y)-EGF，禁核-核边）
│   │   └── quenchmoment.py     淬火二阶矩 R₂ 机器（双集残差匹配 + 双森林求和）
│   ├── statphys/             统计物理
│   │   ├── cavity.py           Zhou-2013 模型 BP / min-sum / SP(y) /
│   │   │                       popdyn_rs（分布级阻尼 + 环探测）/ 实例 BP
│   │   └── sa.py               贪心 + 硬约束模拟退火基态证书
│   └── numerics/             数值验证与实验
│       ├── theoremB.py         定理 B 一阶矩验证（V1–V5）
│       ├── theoremE.py         定理 E 伪森林一阶矩验证（V1–V4）
│       ├── tables.py           解析常数表
│       ├── experiments.py      有限 n 实验（SA 管线、判据、标度）
│       └── plots.py            可视化
│
├── pipelines/              【数值计算驱动】阶段脚本（文件名前缀 = 阶段号）
│   ├── 10  数据输入            系综结构自校验 E1–E5（度分布/2-核剖面/
│   │                           ν_core 恒等式/MCMC 均匀性/正则图结构）
│   ├── 20–23 解析常数          上界阶梯 / 小 c / 剥叶对照 / 流体 u_∞
│   ├── 30–33 一阶矩校验        定理 B / E / F 验证 + 常数表；
│   │                           33 = 定理 G 边界 KKT 认证守门（第 21 轮）
│   ├── 40  mpmath 认证         dps=70 高精度独立管线（刻意不入包）
│   ├── 50  SA 基态             常数表 + 2-核经验 + SA 证书（--full 18 点）
│   ├── 60–61 有限 n            判据检验 / 有限尺寸标度
│   └── 70  可视化              summary.png / gap.png
│
├── research/               【探索留档】阶段二持续求解脚本（机制命名，非轮次）
│   ├── README.md             学科索引（机制归类 + 作废标注 + 轮次对照表）
│   ├── statphys/             空腔法与统计物理（模型→实例 BP→稳定性→θ_RS→1RSB）
│   ├── bounds/               严格界与矩方法（上界调度 + 一阶矩条件化阶梯）
│   ├── secondmoment/         二阶矩（退火族 + 淬火族，F2 主线）
│   └── finiten/              有限 n 与流体实验
│
├── tests/                  核心库不变量 + 常数回归自检（51 项）
├── tools/                  工程工具（refscan 引用扫描 / verify_r18 可运行性总检 /
│                             doc_guard 写前指纹护栏 / hyra_board 队列与复核闸门 /
│                             auto_loop.sh 无人值守续跑器：CLI 非交互循环）
├── decycling_results/      【结果输出 + 可视化】全部 JSON/图形输出
│   （analytic/ firstmoment/ secondmoment/ cavity/ groundstate/ finiten/ figures/）
├── LaTeX/                  手稿（graphicspath 指向 ../decycling_results/figures/）
├── reference/              外部参考（Problem20_SA.m 移植源、qzz2016 论文源码）
├── openai_math_survey/     openai/math 全家族遍历材料（清单 + MP 公式页 + 参考 PDF）
└── logs/                   runs/ 运行日志 · backups/ 文档存档 · manifests/ 删除清单 · notes/ 会话归档 ·
                            hyra/ 工作流台账（board.json、selftest.json、seed_evidence.json）
```

## 分层约定

- `pipelines/`（数值计算）**只允许**依赖 `decycling/`（建模求解），不得反向
  依赖 `research/`（探索留档）；`research/` 可依赖 `decycling/`。
- **单一实现源**：探索中验证有效的机制一律下沉 `decycling/`，留档脚本改为
  薄封装转发（如 `research/secondmoment/annealed_entry.py` → 核心库
  `secondmoment`）。
- 兼容层：`decycling/__init__.py` 全量再导出 + sys.modules 别名，
  `from decycling import X` 与 `from decycling.X import Y` 均可用。
- `decycling_results/` 目录名被手稿引用，保持不变。

## 关键科学现状（详见权威文档 §1–§2、§5–§6；此处仅结论）

- **P3（ER 双侧改进界）达成并多次强化**：ℓ = max{Ψ, 1−α_m, 1−α_d, ℓ(2核), **ℓ_LP**}，
  u = min{r, u₁, u\*, u_∞}；窗口 c ≥ 3 为 **1.046–1.102**（R1179-A：LP 对偶
  证书 E_0 ≥ n − LP\* 升表，c=3/4 严格优于 ℓ(2核)：0.1324/0.2125 vs
  0.126757/0.200448），u(c) < 1 对一切
  c > 1。P1a/P1b/P2 未达成；**目标量词已校正**（R2468-A）：P1a 要求 $K/n\to\kappa_q$（即 $E_0/n\to\theta_{RS}$），不是 $N_K=e^{o(n)}$；$gap=0$／$(L)$ 是自由能值与顶层熵的独立条件。直接缺口为 $K/n$ 的接触、集中与匹配构造；桶级 $\tau$、Kahn／MTP、$(U)$ 与 $\delta_{\rm H}$ 作为提供层控制或自由能值工具的并行弧，公开猜想不作停工理由。**M2-P1a 路线图成形**（R806-A 归约定理：
  ⟺ CM(d) 诱导伪森林二阶矩存在性）。
- **θ_RS 定表**：权威脚本 `research/statphys/theta_rs_authoritative.py`
  （碎片模式 `--c`），结果 `decycling_results/cavity/theta_rs*.json`；
  c=10 精测 0.48370 复现论文锚点 0.483，且与严格窗口相容。
- **采样器**：`graphs.sample_er_edges` 的 slot 截断偏差已修复，并固化回归测试
  `test_sample_er_edges_block_uniform`；SA 证书与 2-核经验对照均用修复后采样器。
  正则图抽样 d ≥ 6 须用 swap 版（拒绝版接受概率 ~e^{−(d²−1)/4}，d=10 约 1e−11，
  见附录 B 的 D-20）。
- **空腔预测一律标注非严格**，证明中不得循环引用；定理 E 提供审计空腔支的
  严格裁决依据（任何 Bethe/RS 估计 < ℓ(c) − δ 即被证伪）。
- 一切证书（去环集）都经**独立**并查集无圈性验证，不使用算法自身簿记。
- 全部常数由本项目脚本自算；唯一外部数值是 d=3 的 a.a.s. 精确值
  ⌈(n+2)/4⌉，仅作校准基准，不进入证明链。

## 变更索引

> 2026-09-07–2026-10-17 的逐会话结果摘要（R434–R1490）已归档至 `logs/notes/README_changelog_2026-09-07_2026-10-17.md`；现行结论见 `随机图去环数.md` §9–§10 与附录 A。

## 硬件与长任务约定

纯 CPU numpy 向量化图算法（随机访存主导，GPU 无收益，**不使用 CUDA**）。
最大对象 n = 10⁶ ER CSR（< 300 MB）、种群动力学 N ≤ 2¹⁹（< 50 MB），
远低于 24 GB RAM；并行 `ProcessPoolExecutor` ≤ 8 进程。

**实现效率纪律（AGENT.md §6.3，强制）**：新建/改造机器必须选最优实现——
热循环一律 NumPy 向量化（段式归约，参照 `cavity.py` 槽式机制与
`research/finiten/loopy_vectorized.py`），禁止标量 dict/list 内层循环；
SciPy（sparse/csgraph/optimize）优先复用；迭代类机器（BP/loopy/种群）必须
预估最坏 seed 收敛性（发散/极限环）并配早停；符号推导走 sympy、高精度走 mpmath、精确组合走 python-flint/gmpy2，证书化
证明走 Lean4/Mathlib，换工具前先做小规模等价性对照（R338/R339 教训：
标量 dict 版 loopy 被极限环 seed 拖至 ~30 min/seed，向量化后 10³–10⁴×）。

**算力按需使用，不限量**：全链复现、全量自检、大 n 模拟、常数全表重算均可直接跑，
可同时开多个后台任务。唯一工程要求：**逐 c / 逐点碎片 + 落盘 JSON + 可断点续跑**
（整表并行池曾在会话刷新时静默死亡——碎片化是为了不丢工作，不是为了省机时）。
