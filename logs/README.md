# logs/ — 运行留档、合并历史与备份谱系

> **定位**：`logs/` 只放**证据与溯源**，不放结论。数学结论 → `随机图去环数.md`；流程与写入规范 → `AGENT.md` §6.4；脚本索引 → `research/README.md`。
> **本文件（2026-09-15 合并）**：吸收原 13 份一次性报告/清单与 1 份已并入 `research/README.md` 的残留片段（见"合并登记"），原文全文保留于下，不再散落。**无行数上限，但只留证据、不留冗余。**

## 目录约定

| 类别 | 内容 | 保留策略 |
| --- | --- | --- |
| `runs/*.txt` | 单轮计算的**原始 stdout**（round6–round17、`cavity_rs_energy_*`、`upper_fluid_ode`、`fluid_finiten_verify` 等） | 保留（原始证据，只增不改） |
| `reorg_runall_20260902.txt` · `reorg_stages_40_50_70_20260902.txt` | 2026-09-02 架构革新期的 `run_all.py` 全量输出 | 保留（原始证据） |
| `*.md` 快照（`_bak_*` / `pre_*` / `backup_*` / `qianzhui_*` / `corrupt_copy_*`） | 权威文档与合约的**历史快照** | 保留；谱系见下表；**严格重复项已去重** |
| 本文件 | logs 索引 + 合并档 | **单一权威** |

## 备份谱系（权威文档 / 合约快照，按时间）

| 文件 | 字节 | 对应状态 / 说明 |
| --- | --- | --- |
| `reorg_backup_20260913_1659.md` | 121010 | 2026-09-02 架构革新期的文档快照（文件名含 reorg，实为文档副本） |
| `随机图去环数.backup_preA33_1859.md` | 539869 | **A33 之前的完整原版**；2026-09-15 头部修复时逐字恢复表头数据的来源，**必须保留** |
| `qianzhui_preCompact_1906.md` | 547040 | 缓存压缩前的完整副本（最大快照） |
| `corrupt_copy_1907.md` | 342697 | **非 UTF-8 损坏副本**（仅存作取证，不可直接读） |
| `pre_7.2_1911.md` | 246508 | §7.2 路线表重写前 |
| `pre_1234_1914.md` | 232820 | R1234 轮次改写前 |
| `pre_blank_collapse_1916.md` | 218468 | 空行折叠（无损失版）前 |
| `backup_随机图去环数_R1044.md` | 228056 | R1044（LP 负荷形式入档）前 |
| `_bak_R1060_随机图去环数.md` | 241639 | R1060 前 |
| `_bak_prehead_1915.md` | 244325 | **头部修复前**（含损坏头部 1–17 行，修复断言用） |
| `_bak_prestruct_1918.md` | 246040 | 附录 G 结构清理前（与 1919 严格重复） |
| `_bak_prestruct2_1919.md` | 246040 | 同上（重复项，保留 1 份即可） |
| `_bak_preS9_1920.md` | 246047 | §9 子节重编号前 |
| `_bak_preR1069.md` | 246256 | R1069 入档前 |
| `_bak_precompress_2113.md` | 259643 | 最近一次压缩前（当前主体状态） |
| `AGENT_pre_v8_1922.md` | 28817 | v8 变更记录合并进正文前的合约 |
| `_bak_agent_1917.md` | 35145 | 合约去变更记录化前（含 §9/§10 变更记录） |
| `_bak_mem_20260915_corrupt.md` | 7675 | 记忆文件损坏副本（D-79 事故取证） |

## 合并登记（原文件 → 原文已并入本文件 / 已确认冗余）

| 原文件 | 字节 | 处理 |
| --- | --- | --- |
| `reorg_report_20260902.md` | 8413 | 并入本文件 |
| `reorg_report_20260902_r19.md` | 8996 | 并入本文件 |
| `reorg_manifest_20260902_r18.txt` | 10503 | 并入本文件 |
| `reorg_tests_20260902.txt` | 1860 | 并入本文件 |
| `delete_manifest_20260831.txt` | 7493 | 并入本文件 |
| `delete_manifest_20260831_r6.txt` | 2777 | 并入本文件 |
| `delete_manifest_20260831_r9.txt` | 1904 | 并入本文件 |
| `delete_manifest_20260902.txt` | 1191 | 并入本文件 |
| `delete_manifest_20260902_r26.txt` | 4040 | 并入本文件 |
| `delete_manifest_20260903_diag.txt` | 398 | 并入本文件 |
| `delete_manifest_R1048.txt` | 286 | 并入本文件 |
| `move_manifest_20260902_r22.txt` | 3399 | 并入本文件 |
| `move_manifest_20260902_r25.txt` | 3346 | 并入本文件 |
| `readme_add.txt` | 1382 | **已并入 `research/README.md`（L223–225 逐字一致）** ⟹ 冗余，删 |
| `logs/r789_*.txt` · `logs/r790_*.txt` · `logs/d55.txt` | 小 | 行片段暂存（内容已在权威文档） ⟹ 并入本文件 |

## 2026-09-15 目录整理（logs/ 根目录清空）

清单先行（D-7/D-23），逐项核验后执行：

| 类别 | 处理 | 明细 |
| --- | --- | --- |
| 零字节运行日志 | **删** | 6 份：`dsh_update.log` · `e0_er_c810.log` · `refine_d11.log` · `refine_d12.log` · `robust_M200.log` · `verify_nu_dual_big.log` |
| LaTeX 编译中间日志 | **删** | `tex1.log`–`tex8.log`（8 份 / 140 KB；2026-09-06 一次性编译诊断，`LaTeX/` 自带当前日志） |
| 上轮遗留临时脚本 | **删** | `_fix_agent.py` · `_fix_agent2.py` · `_fix_head.py` · `_mem_append.py` · `_led2.tmp` · `bak`（用完即删类） |
| 脚本 stdout `.log` · 核验 `.json` | **未迁移** | 仍留 `logs/` 根（脚本 stdout 原始留档，按名可检索） |
| 文档/合约快照 | **迁 `backups/`** | 17 份，谱系见上"备份谱系"表 |
| 严格重复快照 | **删** | `_bak_prestruct_1918.md`（与 `_bak_prestruct2_1919.md` 逐字节相同） |

**现状**：`logs/` 根 = `README.md`（本索引） + `backups/`（17 份快照谱系） + `runs/`（54 份轮次留档） + 脚本 stdout `.log`。

---

# 以下为合并原文（保号保留，不再单独存在）


---

## `reorg_report_20260902.md`  (8413 B)

# 架构革新整理报告（2026-09-02，收尾轮）

> 目标：全项目扫描 → 识别重复/冗余/废弃 → 合并为统一模块 → 按
> "数据输入→建模求解→数值计算→结果输出→可视化" 流程重组 → 删除
> 落后文件/临时文件/中间产物（先清单后删除）→ 验证可运行性与可复现性。
> 本报告覆盖两个阶段：**甲** = 2026-09-02 凌晨的架构革新主体（学科子包
> 重组 + 三文档合并，见 `delete_manifest_20260902.txt`）；**乙** = 随后的
> 收尾轮（残留引用修复 + 文档同步 + 被中断计算补完 + 全链验证）。

---

## 一、目录结构对比（整理前 → 整理后）

### 整理前（2026-08-31 第九轮后的状态）

```
AI4MATH/
├── 课题陈述.md / 求解记录.md / 重构说明.md   三文档分立（内容大量互抄）
├── decycling/            16 个模块平铺一层 + __init__.py
│   ├── graphs.py mathcore.py egf.py forestcount.py condmoment.py
│   ├── degcond.py secondmoment.py quenchmoment.py cavity.py sa.py
│   └── theoremB.py theoremE.py tables.py experiments.py plots.py
├── pipelines/            阶段 20–70 薄封装（13 脚本）
├── solve/                55 脚本按轮次平铺（round1…round17_*.py）
│                         + 11 个输出 txt 混在脚本中间
├── tests/                46 项回归
├── decycling_results/    46 个输出文件
├── LaTeX/  reference/  logs/
└── README.md             【过时】41 项自检、平铺结构、round1–14、
                          已撤销的"θ_RS 被证伪"结论、失效引用
```

### 整理后（本报告定稿时）

```
AI4MATH/
├── 随机图去环数.md       课题单一权威文档（三文档合并，学科结构：图论→
│                         组合计数→统计物理→数值体系→工程，不以轮次划分；
│                         轮次可追溯性保留在附录 A 编年 + solve/ + logs/）
├── README.md             运行指南（本收尾轮重写，与实际结构一致）
├── run_all.py            一键复现调度器（阶段号 = 流程号）
├── decycling/            【建模求解+数值计算】唯一实现源，学科子包：
│   ├── paths.py            输出目录约定
│   ├── graphthy/           图论: graphs, mathcore
│   ├── combinatorics/      组合计数: egf, forestcount, condmoment,
│   │                       degcond, secondmoment, quenchmoment
│   ├── statphys/           统计物理: cavity, sa
│   └── numerics/           数值: theoremB, theoremE, tables, experiments, plots
│                         （__init__.py 兼容层：旧式两种导入均可用）
├── pipelines/            【数值计算驱动】阶段 20–70（13 脚本，未变动）
├── solve/                【探索留档】按学科重组（55 脚本 + 11 输出）：
│   ├── README.md           学科索引 + 作废标注 + 运行约定
│   ├── statphys/           空腔与统计物理（round4–9/11/16/17）
│   ├── bounds/             严格界与矩方法（round1–3/6/10–15）
│   └── finiten/            有限 n 与流体（round2–4）
├── tests/                46 项回归（未变动）
├── decycling_results/    【结果输出+可视化】含新落盘 round17_theta_c*.json
├── LaTeX/                手稿（graphicspath → ../decycling_results/，未变动）
├── reference/            外部参考（未变动）
└── logs/                 运行日志、删除清单序列、本报告
```

流程映射：**数据输入** = `decycling/graphthy/graphs.py`（阶段 10，无独立
脚本）→ **建模求解** = `decycling/`（解析常数 + 空腔模型）+ `pipelines/20–23`
→ **数值计算** = `pipelines/30–61` + `tests/` → **结果输出** =
`decycling_results/*.json` → **可视化** = `pipelines/70` + `decycling_results/*.png`。

## 二、逐项变更说明

### 甲 · 架构革新主体（2026-09-02 凌晨会话）

| # | 变更 | 说明 | 验证 |
| --- | --- | --- | --- |
| A1 | `decycling/` 16 模块平铺 → 4 学科子包 | 纯移动重组；`__init__.py` 全量再导出 + sys.modules 别名保证旧导入不破 | 46/46 自检过；本收尾轮再次全过 |
| A2 | `solve/` 55 脚本平铺 → statphys/bounds/finiten 三学科子目录 | 纯移动；round 编号保留在文件名；`research/README.md` 学科索引 | 各脚本路径引导核对（见 B3） |
| A3 | 课题陈述/求解记录/重构说明 三文档合并 → `随机图去环数.md` | 按学科结构组织，编年附录保留轮次对照 | 引用清零（见 B1） |
| A4 | 删除 `decycling/__pycache__/`（11 .pyc）、`solve/__pycache__/`（2 .pyc） | 中间产物，先清单后删除 | `logs/delete_manifest_20260902.txt` |

### 乙 · 收尾轮（本报告，2026-09-02 日间会话）

| # | 变更 | 理由 | 残留引用确认 |
| --- | --- | --- | --- |
| B1 | `decycling/__init__.py:25` 注释 `pipelines/certified_constants.py` → `pipelines/40_certify_mpmath.py` | 该文件在第五轮整理已更名，注释未跟上 | grep 全库无 certified_constants 残留 |
| B2 | `decycling/combinatorics/condmoment.py:49` 文档路径 → `research/bounds/firstmoment_cond_m_verify.py` | solve 子目录化后旧路径失效 | 同上 |
| B3 | `research/statphys/{round4_rsscan,round4_cavity}.py` 的 `sys.path.insert(0,".")` → 按 `__file__` 三级 dirname 引导；两脚本 + `round8_scalar_map.py` 用法注释改新路径 | 子目录化后 cwd≠solve/ 时 import 失败（移动重组遗漏项）；冒烟测试通过（round4_rsscan --coarse 与 round8_scalar_map 3,16 均复现历史输出） | 从项目根任意 cwd 验证可运行 |
| B4 | `research/statphys/theta_rs_authoritative.py` 用法注释补碎片模式 `--c` 并更新路径 | 文档化既有能力 | — |
| B5 | `README.md` 全文重写 | 停留在第 14 轮：41 项自检、平铺模块树、round1–14、已撤销的"θ_RS 被证伪"、失效的 certified_constants 引用 | 与实际目录逐项核对 |
| B6 | `.workbuddy/memory/MEMORY.md` 重写为指针（不再复制内容） | 停留在第 13 轮且引用已删除的 求解记录.md/重构说明.md；上轮清单误记"已同步" | 指向 随机图去环数.md/README.md/research/README.md |
| B7 | 4 个 0 字节日志 `logs/round17_theta_c{4,6,8,10}.txt` | 为第 17 轮整表运行被目录移动杀死后的空壳；本收尾轮以碎片模式重算并**覆盖**为真实日志（无文件删除，故无删除清单条目） | — |
| B8 | run_all 阶段 32 被并发任务争用杀死（exit 0x40010004）→ 单独重跑 PASS；阶段 40/50/70 补跑 | 后台多任务资源争用，非代码问题 | 全链 20→70 每阶段 exit 0 |

## 三、验证结果（可运行性与可复现性）

| 项 | 结果 |
| --- | --- |
| `tests/test_decycling.py`（46 项回归） | **46/46 PASS**（`logs/reorg_tests_20260902.txt`） |
| `run_all.py` 快速档 20→23、30、31 | PASS（`logs/reorg_runall_20260902.txt`） |
| 阶段 32（重跑）/ 40 / 50 / 70（补跑） | PASS（`logs/reorg_stage32_retry_20260902.txt`、`logs/reorg_stages_40_50_70_20260902.txt`） |
| solve 脚本冒烟（round4_rsscan / round8_scalar_map） | 复现历史输出 |
| θ_RS 碎片 c=4/6/8/10 补算 | 见下节与权威文档 16 节 |

## 四、θ_RS 权威定表补完（第 17 轮遗留，被甲阶段目录移动中断）

整表运行当时已打印全部 7 行并双交叉验证 PASS（`logs/runs/round17_theta_rs_out.txt`），
但实例 BP 阶段因脚本被移至 `research/statphys/` 而进程池 spawn 失败
（BrokenProcessPool），JSON 未落盘。本收尾轮按文档规定的碎片模式逐 c 重算：

（数值由碎片 JSON 落盘后填入，见 `decycling_results/round17_theta_c{4,6,8,10}.json`
与 `logs/round17_theta_c{4,6,8,10}.txt`。）

## 五、资源与硬件约束执行情况

纯 CPU numpy 图算法，未使用 CUDA（GPU 0 显存占用）；峰值内存对象
n=10⁶ CSR < 300 MB、种群 N=2¹⁸ < 50 MB，4 碎片 + 流水线并行时
总驻留 < 1 GB ≪ 24 GB；并行度 ≤ 8 进程 ≪ 16 线程，未超限。
后台任务需可断点续跑的教训再次确认（B7、B8），碎片模式为标准解。

---

## `reorg_report_20260902_r19.md`  (8996 B)

# 架构定稿报告（2026-09-02，第 19 轮 · r18 收尾 + 守门重建）

> 目标：完成 r18（solve/ → research/ 机制命名重组）遗留的文档同步；
> 全项目可运行性与可复现性验证；清理与合并残留。
> 基线：46/46 自检 + verify 三层总检。

---

## 一、目录结构对比（r18 中断态 → r19 定稿态）

### r18 中断态（本会话开工时）

```
AI4MATH/
├── 随机图去环数.md       权威文档，但残留 solve/ 引用 ×6、round17_* 旧名 ×3、
│                         13/16 节 θ_RS c=4/6/8/10 仍标"待补完"（实际已落盘）
├── README.md             残留 solve/ 目录树与分层约定、round12_verify_fm /
│                         round17_theta_rs 旧名、"阶段 10 无独立脚本"与实际矛盾
├── decycling/            4 学科子包（完好）；__init__.py docstring 残留 solve/
├── pipelines/            10_ensemble.py 从未跑通（语法错误 + 臆造 API），
│                         未纳入 run_all；32 阶段存在 out 变量遮蔽（r18 改写引入）
├── research/             机制命名已就位；11 个脚本残留旧式 OUTDIR 平铺落盘
│                         （再运行会写错位置）；8 处 docstring 失效旧名
├── tools/                refscan.py + verify_r18.py + migrate_r18.py +
│                         rewrite_r18.py（后两个为一次性迁移工具）
├── decycling_results/    主题子目录已就位（theta_rs 碎片 7 个 c 已齐）
├── LaTeX/                graphicspath 仍指向 ../decycling_results/（图已移入 figures/）
└── .pyc ×19 残留
```

### r19 定稿态（本报告）

```
AI4MATH/
├── 随机图去环数.md       r19 定稿版（引用清零、θ_RS 全表定表、r18/r19 编年入档）
├── README.md             与实际结构逐项一致（research/ 机制命名、阶段 10、
│                         tools/、47 项自检、采样 bug 修复记录）
├── run_all.py            阶段 10（数据输入自校验）纳入快速档首位
├── decycling/            唯一实现源；sample_er_edges 采样 bug 已修复 + 回归钉
├── pipelines/            10–70 全链可跑；32 遮蔽修复；E1–E5 守门生效
├── research/             落盘路径全部统一 decycling.paths.out()；docstring
│                         失效旧名清零（历史叙述保留并注明"已删"）
├── tools/                refscan.py + verify_r18.py（一次性迁移工具已删）
├── decycling_results/    全部数值用修复后采样器重算（groundstate/、figures/）
├── LaTeX/                graphicspath → ../decycling_results/figures/
└── logs/                 本报告 + runall_{quick,full}_20260902_r19.log
```

## 二、逐项变更说明

### A. 代码修复（可运行性）

| # | 文件 | 问题 | 修复 | 验证 |
| --- | --- | --- | --- | --- |
| A1 | pipelines/10_ensemble.py | 从未跑通的半成品：f-string 跨字面量语法错误；臆造 API（gr.er_graph/gr.peel/mc.core_fixed_point 均不存在）；E3 恒等式公式错误（多乘 (1−2/λ)）；E2 分母用 2m₂ 而非核顶点数；np.math.lgamma 已废弃 | 按真实 API 重写（gen_er/two_core_np/analytic_core）；E3 改 λ/(1−e^{−λ})=c；E2 按核内顶点归一；math.lgamma | --quick 与全量均 PASS（E1–E5） |
| A2 | decycling/graphthy/graphs.py::sample_er_edges | **科学级采样偏差**：unique 候选池排序后取前 m 个 = 系统性排除尾部 ~6% slot 空间。n=2×10⁵,c=3 分块平均度 3.17–3.22（前 70%）/ 2.42–2.88（后 30%），应全为 3.0 | 候选池 permutation 均匀无放回抽取 | 修复后分块最大偏差 0.03；E1 χ²/dof=0.96；**回归测试 test_sample_er_edges_block_uniform 固化（第 47 项）** |
| A3 | research/statphys/onersb_spy.py | r18 改写错插：`from decycling.paths import out as _out` 无缩进插入 `__main__` 块中（IndentationError），顶部 `_out` 未导入 | import 移至顶部，`__main__` 恢复缩进 | 语法/导入层通过 |
| A4 | pipelines/32_check_theoremF.py | r18 改写引入 `out = dict(...)` 遮蔽导入的 out 函数（TypeError） | 局部 dict 改名 res | 快速档阶段 32 PASS（163s） |
| A5 | research/ 11 个脚本 | 旧式 `os.path.join(OUTDIR, "x.json")` 平铺落盘（r18 改写漏网），再运行会写错目录；cavity_audit.part_c 读取的 results.json 因平铺路径不存在而静默空转 | 全部统一 `from decycling.paths import out as _out` + 主题子目录 | grep OUTDIR 清零；cavity_audit 复跑读到了重算 SA 数据 |
| A6 | decycling/statphys/cavity.py:474、decycling/__init__.py docstring | round4_instance_bp、solve/ 旧名 | 新名 + 轮次括注 | grep 清零 |
| A7 | research/statphys/cavity_audit.py part_c | SA 字段名漂移：results.json 的 SA 行字段为 `sa`，part_c 只找 `sa_deleted_frac/deleted_frac/frac` → 三方对照表静默空转"字段缺失" | or-链补读 `sa` 字段 | 复跑后对照表读出 SA 0.1391（c=3），cavity_audit.json 更新落盘 |

### B. 文档同步（r18 欠账清偿）

| # | 文件 | 变更 |
| --- | --- | --- |
| B1 | README.md | 全文重写：research/ 机制命名目录树、阶段 10 描述、tools/、47 项自检、θ_RS 定表状态、采样 bug 修复记录 |
| B2 | 随机图去环数.md | 头部版本号；13 节窗口总表 θ_RS 列更新为第 17 轮权威精测（7 个 c 全部落盘）；16 节 β* 精测值（23.14/15.97/16.53/12.97）与锚点 0.48370；17 节 rs_local_stability.py 新名；19 节验证协议（12 处 bug + 47 项）；21 节架构图 r19 定稿 + 流程映射；23 节整理史补乙/r18/r19；24 节 θ_RS 定表完成；25 节优先级重排（第 1 项完成标记删除线）；附录 A 补 18/19 轮；附录 D-13 新增教训；文档历史 |
| B3 | .workbuddy/goal-command-v2.md | 用户自定义指令（goal command）优化版 v2 + 与原版差异对照表 |

### C. 清理（先引用检查后删除）

| 路径 | 理由 | 残留引用确认 |
| --- | --- | --- |
| tools/migrate_r18.py、tools/rewrite_r18.py | 一次性迁移工具，r18 已完成；映射历史由 research/README.md 对照表 + reorg_manifest_20260902_r18.txt 保留 | grep 全库仅互引，删除后无引用 |
| decycling/**/__pycache__/（19 .pyc） | 字节码缓存 | .gitignore 已覆盖 |
| research/ 内 docstring 失效旧名 ×8 | round16_rs_audit、round8_scalar_map、round7_stationarity、round15_alpha_d_table.json 等 | 逐一替换为新名；纯历史叙述保留并注明"已删" |

## 三、验证结果（可运行性与可复现性）

| 项 | 结果 |
| --- | --- |
| tests/test_decycling.py | **47/47 PASS**（含新增采样器回归钉） |
| tools/verify_r18.py（语法/导入/产物三层） | **PASS**（89/89；修复前 FAIL 3 项） |
| run_all.py 快速档（含新阶段 10） | **10→20→21→22→23→30→31→32→40→50→70 全链 [ok]**（374s，logs/runall_quick_20260902_r19.log） |
| run_all.py --full 完整档 | **17 阶段全链 [ok]**（1922s，logs/runall_full_20260902_r19.log）；SA 点集补入 ("ER",10.0) 后 50 --full 再跑（20 点 × 2 种子，942s） |
| core_emp 修复前后对照（c=3, n=10⁶） | n2 偏差 4.8e-3 → 2.4e-4；Ψ 经验偏差 8.0e-3 → 6e-5（均入 10⁻³ 口径） |
| d=3 校准 | SA = 0.25012/0.25008 = ⌈8002/4⌉/8000，精确命中（正则图不受采样 bug 影响，Δ≤3e-4 交叉印证） |
| θ_RS 权威表 | 7 个 c 碎片齐（theta_rs_c*.json + theta_rs.json 合并表），c=10 = 0.48370 复现论文锚点 0.483 |
| cavity_audit 复跑 | A/B/C 三方对照恢复（part_c 字段名漂移修复后读出 SA 0.1391），cavity_audit.json 落盘 |
| SA 证书全表（修复后，n=5e4 双种子） | ER: 0.0136/0.0515/0.1404/0.2223/0.3472/0.4359/0.5020（c=1.5…10）；c≥4 与 u_∞ 几乎重合（c=8 差 6e-5），已同步权威文档 13 节 |

## 四、采样 bug 的影响评估与重算

- **污染源**：sample_er_edges（r18 前即存在，因 10_ensemble.py 从未跑通而潜伏）。
- **受影响结果**：groundstate/results.json（SA 证书 + core_emp）、figures/、
  rs_audit/rs_branch/theta_rs_authoritative 的**实例 BP 对照**（stdout 对照，
  未落盘 θ 主值）。
- **不受影响**：θ_RS 主值（种群动力学不采图）、全部解析常数（数学推导）、
  严格窗口 [ℓ,u]（不依赖实例采样）、d-正则图结果（regular 采样器无此 bug）。
- **处置**：groundstate 与 figures 全部重算；rs_audit 复跑确认三方对照结论
  不翻转；θ_RS 实例 BP 对照为宽松容差（<0.01）且主径不动，无需重跑整表。

## 五、资源约束执行

纯 CPU、未用 CUDA；单进程峰值 < 300 MB；快速档 374 s、完整档 ~35 min
后台运行；并行度 ≤ 8 进程。碎片模式（θ_RS --c）继续作为长任务标准解。

---

## `reorg_manifest_20260902_r18.txt`  (10503 B)

重构清单（2026-09-02 第十八轮 · 全面审计与架构重构，先落盘后执行）
================================================================

审计基线：46/46 自检通过（logs/reorg_tests_20260902.txt 复现）。
本轮在 2026-09-02 第十七轮「学科分层」基础上做深度审计，修正其遗留缺陷。

--- 一、审计发现（本轮要修正的问题） ---

D1  分层移动遗留 6 处断链（致命）：第十七轮把 solve/*.py 移入 research/{bounds,secondmoment,statphys,finiten}/ 子目录，但未同步更新点式导入 `from solve.roundN_x ...`。
    实测 ModuleNotFoundError：
      bounds/round3_run.py            ← solve.round3_ode, solve.round3_finiten
      finiten/c15_recheck.py   ← solve.round3_finiten
      bounds/annealed_alpha2m.py       ← solve.round11_sm_scan
      bounds/annealed_r0_verify.py     ← solve.round11_sm_scan
      bounds/gd_kkt_verify.py    ← solve.round15_kkt_solver
      statphys/instance_bp_er_scan.py ← solve.round4_instance_bp
    另有 statphys/onersb_spy.py 第 219 行函数内延迟导入同样断链（未触发故未报错）。
    → 第十七轮「46/46 自检通过」只覆盖 decycling/ 核心库，未覆盖 research/ 脚本
      的可运行性，故缺陷潜伏。本轮补上脚本级可运行性验证。

D2  OUTDIR 路径构造重复 40+ 处：每个留档脚本各自
    `os.path.join(dirname³(__file__), "decycling_results")`。

D3  命名仍按轮次：solve/ 下 55 个脚本、decycling_results/ 下 30 个 JSON 均带
    roundN_ 前缀 —— 与「按思维结构与知识体系组织」的要求不符。

D4  代码目录混入输出：solve/{bounds,finiten,statphys}/ 下 11 个 .txt 是运行
    输出而非代码。

D5  文档状态陈旧：随机图去环数.md 称第 17 轮 θ_RS「c=4/6/8/10 因整理暂停、
    待补完」，但 decycling_results/round17_theta_c{4,6,8,10}.json 均已完整落盘
    （含 beta_star 与 crisis 标记）。该项实为已完成，文档未同步。

D6  孤儿产物 2 个：decycling_results/round7_instance_bp_scan.json、
    round8_rr_instance_bp.json —— 无任何代码引用，且分别被 round9 的槽位定向
    修正版与 instance_bp_rr.py 自身的 round9_ 输出取代。

D7  完全重复文件 2 组：logs/round13_tests_final.txt == logs/runs/round13_tests.txt；
    logs/reorg_stage32_retry_20260902.txt == logs/runs/round13_theoremF_out.txt。

--- 二、目录重组（solve/ → research/，文件名由轮次改为机制）---

语义更正：solve 意为「求解」，实为阶段二探索留档，更名为 research/。

research/bounds/      严格界：上界删除调度 + 一阶矩条件化阶梯
  upper_schedule_oneshot.py             → upper_schedule_oneshot.py
  upper_schedule_adaptive.py             → upper_schedule_adaptive.py
  upper_fluid_ode.py               → upper_fluid_ode.py
  firstmoment_pseudoforest_egf.py  → firstmoment_pseudoforest_egf.py
  firstmoment_cond_m_table.py            → firstmoment_cond_m_table.py
  firstmoment_cond_m_verify.py        → firstmoment_cond_m_verify.py
  firstmoment_rigour.py            → firstmoment_rigour.py
  firstmoment_degcond_probe.py          → firstmoment_degcond_probe.py
  firstmoment_theoremG.py          → firstmoment_theoremG.py
  firstmoment_alpha_table.py      → firstmoment_alpha_table.py
  gd_sup_robust.py          → gd_sup_robust.py
  gd_alpha_table.py    → gd_alpha_table.py
  gd_kkt_solver.py       → gd_kkt_solver.py
  gd_kkt_check.py        → gd_kkt_check.py
  gd_kkt_verify.py       → gd_kkt_verify.py
  treesum_identity.py          → treesum_identity.py

research/secondmoment/  二阶矩（F2 主线）：退火族 + 淬火族
  annealed_entry.py    → annealed_entry.py
  annealed_landscape.py          → annealed_landscape.py
  annealed_r0_verify.py        → annealed_r0_verify.py
  annealed_alpha2m.py          → annealed_alpha2m.py
  annealed_w_machine.py        → annealed_w_machine.py
  t_identity.py       → t_identity.py
  quench_probe.py         → quench_probe.py
  quench_exact.py     → quench_exact.py

research/statphys/      统计物理：模型 → 实例 BP → 稳定性 → 权威口径 → 1RSB
  cavity_rs_energy.py            → cavity_rs_energy.py
  cavity_rs_entropy_scan.py            → cavity_rs_entropy_scan.py
  cavity_audit.py      → cavity_audit.py
  instance_bp_er.py       → instance_bp_er.py
  instance_bp_er_scan.py  → instance_bp_er_scan.py
  instance_bp_rr.py    → instance_bp_rr.py
  instance_bp_rr_dampcheck.py     → instance_bp_rr_dampcheck.py
  instance_bp_minsum.py   → instance_bp_minsum.py
  stab_stationarity.py      → stab_stationarity.py
  stab_conv_probe.py        → stab_conv_probe.py
  stab_tworeplica.py      → stab_tworeplica.py
  stab_rr_beta_d.py            → stab_rr_beta_d.py
  stab_rr_beta_d_curve.py      → stab_rr_beta_d_curve.py
  rs_audit.py         → rs_audit.py
  rs_branch.py        → rs_branch.py
  theta_rs_table.py         → theta_rs_table.py
  theta_rs_authoritative.py         → theta_rs_authoritative.py
  rs_local_stability.py     → rs_local_stability.py
  onersb_spy.py             → onersb_spy.py
  gw_boundary_insensitivity.py         → gw_boundary_insensitivity.py

research/finiten/       有限 n 与流体对照
  fluid_vs_finiten.py           → fluid_vs_finiten.py
  fluid_finiten_verify.py           → fluid_finiten_verify.py
  c15_recheck.py       → c15_recheck.py

tools/（新建，工程工具，与科研脚本分离）
  refscan.py          → tools/refscan.py

--- 三、decycling_results/ 按主题分组（去 roundN_ 前缀）---

  analytic/      upper_bound_v2.json, fluid_bound.json
  firstmoment/   theoremB_verification.json, pseudoforest_first_moment.json,
                 cond_m_table.json, theoremF.json, theoremG_degcond.json,
                 alpha_d_v1.json, gd_sup.json, alpha_d_table.json,
                 kkt_compare.json, kkt_verify.json
  secondmoment/  annealed_landscape.json, r0_verify.json, alpha2m.json,
                 w_machine.json, t_identity.json, quench_probe.json,
                 quench_exact.json
  cavity/        cavity_audit.json, cavity_theta.json, rs_entropy_scan.json,
                 rr_beta_d.json, rr_beta_d_curve.json, rs_stability_rr.json,
                 instance_bp_er_scan.json, instance_bp_rr.json,
                 instance_bp_minsum.json, gw_boundary.json, rs_audit.json,
                 rs_branch.json, theta_rs_v1.json, theta_rs.json,
                 theta_rs_c{1.5,2,3,4,6,8,10}.json, onersb_spy.json,
                 rs_local_stability.json
  groundstate/   results.json
  finiten/       verify_upper_bound.json, verify_nopeel.json,
                 scaling_multiround.json
  figures/       summary.png, gap.png

--- 四、删除清单（含残留引用确认）---

| 路径 | 理由 | 残留引用确认 |
| --- | --- | --- |
| research/bounds/round3_run.py | 断链(D1)；part A 由 pipelines/23 覆盖、part B 由 finiten/fluid_finiten_verify 覆盖 | 无外部引用 |
| research/bounds/round12_cond_fm.py | 自标作废（实现已下沉 decycling.condmoment）；唯一调用方 round12_table 改为直接依赖核心库 | 仅 firstmoment_cond_m_table.py:16 |
| research/statphys/round8_scalar_map.py | 自标作废：稳定性判据误用 λ_相干<1，K≥6 全判错，与论文 β_d(16)=3.64 矛盾；正确版为 stab_rr_beta_d*.py | 无引用 |
| research/statphys/round8_er_stability.py | 第 16 轮口径审计作废（逐指标阻尼 bug 污染双副本输入） | 仅被同作废的 round9_theta_table.py 读取 |
| research/statphys/round9_er_converge.py | 同上作废 | 无引用 |
| research/statphys/round9_rs_branch.py | 同上作废（阻尼退火支） | 无引用 |
| research/statphys/round9_theta_table.py | 同上作废（第 14 轮「θ_RS 全面证伪」结论已于第 16 轮撤销） | 无引用 |
| decycling_results/round9_mech.json | 作废脚本 round9_er_converge 的产物（79 KB 最大文件） | 无引用 |
| decycling_results/round9_rs_branch.json | 作废 | 仅被同作废的 round9_theta_table.py 读取 |
| decycling_results/round9_theta_rs.json | 作废 | 仅 firstmoment_cond_m_table.py 的 os.path.exists 保护性读取，本轮一并移除该死读取 |
| decycling_results/round8_er_stability.json | 作废 | 仅被同作废的 round9_theta_table.py 读取 |
| decycling_results/round7_instance_bp_scan.json | 孤儿(D6)；被 round9 槽位定向修正版取代 | 无引用 |
| decycling_results/round8_rr_instance_bp.json | 孤儿(D6)；被同脚本的 round9_ 输出取代 | 无引用 |
| logs/round13_tests_final.txt | 与 logs/runs/round13_tests.txt 字节完全相同(D7) | 无引用 |
| logs/reorg_stage32_retry_20260902.txt | 与 logs/runs/round13_theoremF_out.txt 字节完全相同(D7) | 无引用 |
| decycling/__pycache__/, solve/__pycache__/ | 字节码缓存，Python 自动重建 | 无引用 |

保留说明：以下虽小但结论有效且未被取代，予以保留 ——
  instance_bp_rr_dampcheck.py（RR K=16 阻尼闭环检验，结论已入文档 15 节）、
  stab_tworeplica.py（第 7 轮双副本协议，ER 数值被作废但协议形态被第 17 轮继承）、
  instance_bp_rr.py（RR 实例 BP，未受阻尼 bug 影响）。

--- 五、输出文件迁移（代码目录 → logs/runs/）---

  research/bounds/round2_out.txt          → logs/runs/upper_schedule_adaptive.txt
  research/bounds/round3_out.txt          → logs/runs/upper_fluid_ode.txt
  research/finiten/round3_finiten_out.txt → logs/runs/fluid_finiten_verify.txt
  research/finiten/round4_c15_out.txt     → logs/runs/c15_recheck.txt
  research/statphys/round4_cav_er{1.5,2.0,3.0,4.0,6.0,8.0}.txt
                                       → logs/runs/cavity_rs_energy_c{...}.txt
  research/statphys/round4_cav_rr3.txt    → logs/runs/cavity_rs_energy_rr3.txt

--- 六、文档同步 ---
  README.md                 目录结构、运行指南、分层约定全面重写
  随机图去环数.md           第六篇 21 节架构、13 节窗口总表（补完 θ_RS 权威列）、
                            25 节下一步优先级（第 1 项标记完成）、
                            附录 A 增补第 18 轮编年、23 节整理史
  research/README.md        取代 research/README.md，含 roundN → 机制名 对照表
  logs/                     本清单 + reorg_report_20260902_r18.md

---

## `reorg_tests_20260902.txt`  (1812 B)

  PASS  test_bounds_ordering
  PASS  test_cavity_bp_popdyn_reports_consistent_e
  PASS  test_cavity_energy_estimator_exact_on_trees
  PASS  test_cavity_instance_bp_on_trees
  PASS  test_constant_regression
  PASS  test_core_excess_identity
  PASS  test_core_profile_matches_n2
  PASS  test_core_zeta_residual
  PASS  test_csr_roundtrip
  PASS  test_cubic_calibration
  PASS  test_degcond_T2_variational_constrained
  PASS  test_degcond_block_egf_identity
  PASS  test_degcond_dust_matching_exact
  PASS  test_degcond_giant_feasibility
  PASS  test_degcond_rr_stirling_vs_exact
  PASS  test_degcond_split_entropy_identity
  PASS  test_edge_cases
  PASS  test_egf_against_brute_force
  PASS  test_greedy_certificate_valid
  PASS  test_one_shot_bang_bang
  PASS  test_peel_core_matches_round_peeling
  PASS  test_peel_idempotent
  PASS  test_peel_subcritical_is_empty
  PASS  test_peel_supercritical_positive
  PASS  test_popdyn_rs_distribution_damping
  PASS  test_pseudoforest_egf_vs_bruteforce
  PASS  test_pseudoforest_same_exponent_rate
  PASS  test_quenchmoment_P_both_diagonal
  PASS  test_quenchmoment_R2_reduces_to_R1
  PASS  test_quenchmoment_forest_counts
  PASS  test_quenchmoment_overlap_layer_identity
  PASS  test_r_identity
  PASS  test_regular_swap_valid_and_uniform
  PASS  test_secondmoment_Bjk_reduction_vs_brute
  PASS  test_secondmoment_R0_endpoint_and_assembly
  PASS  test_secondmoment_W_vs_brute
  PASS  test_theoremF_finite_n_monotone
  PASS  test_theoremF_forest_totals_dp
  PASS  test_theoremF_gm_le_gp
  PASS  test_theoremF_legendre_duality
  PASS  test_theoremF_lower_bound_regression
  PASS  test_theoremF_reduces_to_theoremB
  PASS  test_u_fluid_beats_multi_round
  PASS  test_u_fluid_convergence
  PASS  test_u_fluid_policy_top_is_best
  PASS  test_u_fluid_regression

46/46 passed

---

## `delete_manifest_20260831.txt`  (7493 B)

=== 待删除清单生成 Mon, Aug 31, 2026  6:20:09 AM ===
TOOL_ARTIFACT  .mimosa/finding-ledger/v1/events/batch-pretooluse-a4b5a6e2de62177047bb5f230142a561.json
TOOL_ARTIFACT  .mimosa/finding-ledger/v1/events/batch-pretooluse-b062d56d8f3f4c9d1c1d29159b701c6b.json
TOOL_ARTIFACT  .mimosa/hook-state/sess_1f46c576-66fd-4770-af75-8c75016987b5.continue.json
TOOL_ARTIFACT  .mimosa/hook-state/sess_1f46c576-66fd-4770-af75-8c75016987b5.json
TOOL_ARTIFACT  .mimosa/hook-state/sess_1f46c576-66fd-4770-af75-8c75016987b5.mtfhaq8l-26204-a20b2bc771.baseline/1876820b0f35500dc506cdfa39ee2025aa2d2725191e0589b8f0e942b090f5ab.source
TOOL_ARTIFACT  .mimosa/hook-state/sess_1f46c576-66fd-4770-af75-8c75016987b5.mtfhaq8l-26204-a20b2bc771.baseline/1a9f0553ded9786b1c7cbf04ead7af65080f53e3a6451c6ac0799c318a8427e6.source
TOOL_ARTIFACT  .mimosa/hook-state/sess_1f46c576-66fd-4770-af75-8c75016987b5.mtfhaq8l-26204-a20b2bc771.baseline/23f74f73b4ccfb53babe89c8091a9c159fb5e5e029e1dba2043352bae8422e3d.source
TOOL_ARTIFACT  .mimosa/hook-state/sess_1f46c576-66fd-4770-af75-8c75016987b5.mtfhaq8l-26204-a20b2bc771.baseline/27b49373946c7f86ee1157b5abdb4e61c9b5f50c3893ee7cf31837a1fb31eaa1.source
TOOL_ARTIFACT  .mimosa/hook-state/sess_1f46c576-66fd-4770-af75-8c75016987b5.mtfhaq8l-26204-a20b2bc771.baseline/41077fb11295dcbb10f74909dfe1c824dd708e4da002009a8b299d7f427fcced.source
TOOL_ARTIFACT  .mimosa/hook-state/sess_1f46c576-66fd-4770-af75-8c75016987b5.mtfhaq8l-26204-a20b2bc771.baseline/432fc9a22d4ba08d1b02334cd740fdc5ff625bd221f6fa2d2ce47080be96c39e.source
TOOL_ARTIFACT  .mimosa/hook-state/sess_1f46c576-66fd-4770-af75-8c75016987b5.mtfhaq8l-26204-a20b2bc771.baseline/4c6775be8383b38431ece1c4f33bfb7d1b0e8be4d7651862bf11782c0a366276.source
TOOL_ARTIFACT  .mimosa/hook-state/sess_1f46c576-66fd-4770-af75-8c75016987b5.mtfhaq8l-26204-a20b2bc771.baseline/5295773f2a91558f5ebb1a421ab7fc5557a735cda2b01503858b9a0e751222f1.source
TOOL_ARTIFACT  .mimosa/hook-state/sess_1f46c576-66fd-4770-af75-8c75016987b5.mtfhaq8l-26204-a20b2bc771.baseline/5c63b64fb076ba9831742f5aeacdbb058121a0cc168cd6c982126879f2a8d988.source
TOOL_ARTIFACT  .mimosa/hook-state/sess_1f46c576-66fd-4770-af75-8c75016987b5.mtfhaq8l-26204-a20b2bc771.baseline/5fd61f1ca876560feb41af51867f2710da80fe895e98080ad0c8882c733ab97f.source
TOOL_ARTIFACT  .mimosa/hook-state/sess_1f46c576-66fd-4770-af75-8c75016987b5.mtfhaq8l-26204-a20b2bc771.baseline/65a56bb09b9d4e6c84983a6c1aac4cbe6c8979e7c62ef4e7df238fe2f493d0a8.source
TOOL_ARTIFACT  .mimosa/hook-state/sess_1f46c576-66fd-4770-af75-8c75016987b5.mtfhaq8l-26204-a20b2bc771.baseline/6840c7a4bb5d9f160ac434b2638af79350d7bb35a3b6fb4d7e1f39d0d7ef2574.source
TOOL_ARTIFACT  .mimosa/hook-state/sess_1f46c576-66fd-4770-af75-8c75016987b5.mtfhaq8l-26204-a20b2bc771.baseline/75bedf6ea210552290a35227d228d0c4d7d2f024a105c573f4972760763270bc.source
TOOL_ARTIFACT  .mimosa/hook-state/sess_1f46c576-66fd-4770-af75-8c75016987b5.mtfhaq8l-26204-a20b2bc771.baseline/8059c0be90007bb94fde778ecccb120ea519aad29e8ec266a18bb63eb629156f.source
TOOL_ARTIFACT  .mimosa/hook-state/sess_1f46c576-66fd-4770-af75-8c75016987b5.mtfhaq8l-26204-a20b2bc771.baseline/811a105c3c990f3cf928af65ec139c4b79e4895350b0e54a139f3e86dbd2c7bc.source
TOOL_ARTIFACT  .mimosa/hook-state/sess_1f46c576-66fd-4770-af75-8c75016987b5.mtfhaq8l-26204-a20b2bc771.baseline/85de34a76b1c215207261eaa7fc75dd48a966e8a59f77b518cca4a862351af30.source
TOOL_ARTIFACT  .mimosa/hook-state/sess_1f46c576-66fd-4770-af75-8c75016987b5.mtfhaq8l-26204-a20b2bc771.baseline/97fdc64c6a64ef37cbc2e3f677756a21a90b137cae4d99ae2783963fb85371d8.source
TOOL_ARTIFACT  .mimosa/hook-state/sess_1f46c576-66fd-4770-af75-8c75016987b5.mtfhaq8l-26204-a20b2bc771.baseline/9fce974ed7693993fec28d65fecf53343a5419d76cbc14879b6c8c4774d67c75.source
TOOL_ARTIFACT  .mimosa/hook-state/sess_1f46c576-66fd-4770-af75-8c75016987b5.mtfhaq8l-26204-a20b2bc771.baseline/a24202ca2fb8759004b54b36ec45c6374868bd3b5dc4c93949aed5750ef53b0b.source
TOOL_ARTIFACT  .mimosa/hook-state/sess_1f46c576-66fd-4770-af75-8c75016987b5.mtfhaq8l-26204-a20b2bc771.baseline/ad86159f64bc090c40ad43bea04583e2b8b909bc7b9fa54810e5629b50781b37.source
TOOL_ARTIFACT  .mimosa/hook-state/sess_1f46c576-66fd-4770-af75-8c75016987b5.mtfhaq8l-26204-a20b2bc771.baseline/b5d945e16f3954a6b3799a295e6aef2a60c85a6cb5be4ec305a7f7c3c17b67c5.source
TOOL_ARTIFACT  .mimosa/hook-state/sess_1f46c576-66fd-4770-af75-8c75016987b5.mtfhaq8l-26204-a20b2bc771.baseline/c4997ac385ea2040588d71312c393d3fdb4711c69817596567d52a1ea2b9c5a5.source
TOOL_ARTIFACT  .mimosa/hook-state/sess_1f46c576-66fd-4770-af75-8c75016987b5.mtfhaq8l-26204-a20b2bc771.baseline/d011dcadedcef124335d1040a584574b781a83de80c888b1e211b174b274ed3f.source
TOOL_ARTIFACT  .mimosa/hook-state/sess_1f46c576-66fd-4770-af75-8c75016987b5.mtfhaq8l-26204-a20b2bc771.baseline/d13d8f09bb7c46363b31a5119b9076a701ec77aa32c1bc2d4c1ca6f7b3909fb1.source
TOOL_ARTIFACT  .mimosa/hook-state/sess_1f46c576-66fd-4770-af75-8c75016987b5.mtfhaq8l-26204-a20b2bc771.baseline/e4981a9e937e92eed6b76d4fd12489291acc315f98f28267b0b6d81b7ea6bc99.source
TOOL_ARTIFACT  .mimosa/hook-state/sess_1f46c576-66fd-4770-af75-8c75016987b5.mtfhaq8l-26204-a20b2bc771.baseline/eb516793ba89db24395b1f3677a571a44399737b9cb1c5841fbd5bde189f85d8.source
TOOL_ARTIFACT  .mimosa/hook-state/sess_1f46c576-66fd-4770-af75-8c75016987b5.mtfhaq8l-26204-a20b2bc771.baseline/edba85a30ecc906b1a5b0bf01bf629f9dbee78c498b6340453ad7cf1b46a5ddd.source
TOOL_ARTIFACT  .mimosa/hook-state/sess_1f46c576-66fd-4770-af75-8c75016987b5.mtfhaq8l-26204-a20b2bc771.baseline/f1b4bf5b511027efc234a19c0c54359fcc8d834f58fcf211c41f3ce62b65a1c2.source
TOOL_ARTIFACT  .mimosa/hook-state/sess_1f46c576-66fd-4770-af75-8c75016987b5.mtfhaq8l-26204-a20b2bc771.baseline/f53e042307644c1af76e4606e96744b4cf056113ebcce694ef781b6af4576b71.source
TOOL_ARTIFACT  .mimosa/hook-state/sess_1f46c576-66fd-4770-af75-8c75016987b5.mtfhaq8l-26204-a20b2bc771.baseline/fb388e4ff7ad6558fb3156fa73300a81d0cd7974e82d31307948973062fe176c.source
TOOL_ARTIFACT  .mimosa/hook-state/sess_8744b446-cfce-4e7d-8072-b2a75975d6ae.continue.json
TOOL_ARTIFACT  .mimosa/hook-state/sess_8744b446-cfce-4e7d-8072-b2a75975d6ae.json
TOOL_ARTIFACT  .mimosa/hook-status/sess_1f46c576-66fd-4770-af75-8c75016987b5-b97787a6ce.json
TOOL_ARTIFACT  .mimosa/hook-status/sess_8744b446-cfce-4e7d-8072-b2a75975d6ae-602f849710.json
TOOL_ARTIFACT  reference/qzz2016/zhou2013/.mimosa/hook-state/sess_1f46c576-66fd-4770-af75-8c75016987b5.continue.json
TOOL_ARTIFACT  reference/qzz2016/zhou2013/.mimosa/hook-state/sess_1f46c576-66fd-4770-af75-8c75016987b5.json
STALE_TEMP     db091823219488eb08852876cca089b0 *decycling_results/rerun_20260829_0106.log
STALE_TEMP     708af2dff8983695d387034a4c7c2b14 *LaTeX/decycling_ground_state.aux
STALE_TEMP     fcbc723902c08c5f084f50c402eb0f6b *LaTeX/decycling_ground_state.fdb_latexmk
STALE_TEMP     db1288768cd75d51efecd6d0d6ed9bf4 *LaTeX/decycling_ground_state.fls
STALE_TEMP     e3d383e3096d8a4e453e47e146e2f0c3 *LaTeX/decycling_ground_state.log
STALE_TEMP     2857a61f872c4c63f0542c157dfbf49c *LaTeX/summary.png
STALE_TEMP     b1c18c89b9d1b06ad6c4fd14bd3e8e59 *LaTeX/gap.png
STALE_SNAPSHOT  reference/baseline/gap.png
STALE_SNAPSHOT  reference/baseline/results.json
STALE_SNAPSHOT  reference/baseline/scaling_multiround.json
STALE_SNAPSHOT  reference/baseline/summary.png
STALE_SNAPSHOT  reference/baseline/theoremB_verification.json
STALE_SNAPSHOT  reference/baseline/upper_bound_v2.json
STALE_SNAPSHOT  reference/baseline/verify_nopeel.json
STALE_SNAPSHOT  reference/baseline/verify_upper_bound.json

---

## `delete_manifest_20260831_r6.txt`  (2777 B)

# 删除清单（第六轮会话，2026-08-31 09:0x）
# 制度：先落盘清单，再执行删除（第三轮教训：曾删 25 份而未留清单）
# 执行人：本会话；执行前已确认：全盘 grep 无任何 .py/.tex/.md/.json 引用这些文件

## 1. LaTeX 编译中间产物（4 项）
LaTeX/decycling_ground_state.aux
LaTeX/decycling_ground_state.fdb_latexmk
LaTeX/decycling_ground_state.fls
LaTeX/decycling_ground_state.log
理由：latexmk 每次编译自动重建，属中间产物（第五轮已删过一次，06:29 的编译
      验证又重新生成）。产物 PDF 保留。同时新增 .gitignore 防止再次入库。
残留引用确认：grep -rn "\.aux|\.fdb_latexmk|\.fls" --include=*.py 无命中。

## 2. 一次性迁移脚本（2 项）
logs/_fix_refs.py
logs/_move_pipelines.py
理由：第五轮整理时用的一次性脚本（批量改路径引用 / 批量搬迁 pipelines/），
      任务已完成、结果已固化在文件内容里，脚本本身不再可执行第二次
      （重跑会重复追加路径引导前缀）。功能描述已写入 重构说明.md 3.1/3.2。
残留引用确认：grep -rn "_fix_refs|_move_pipelines" 全项目无命中。

## 3. 删除后保留的对照物
logs/_baseline_pre_merge.json  →  改名为 logs/merge_verify_20260831.json
理由：不是删除项。它记录 u_fluid / ode / ode_policy 合并前的 18 个基线数值，
      用于证明"合并后逐位一致（最大偏差 0.0）"。属可追溯性留档，常驻 logs/。

## 执行结果
[2026-08-31 第七轮会话补记 —— 第六轮删后未回填，此处核实并结案]

逐项核实（2026-08-31 09:4x，`ls`/`find` 确认）：
  1. LaTeX/decycling_ground_state.{aux,fdb_latexmk,fls,log} —— 4 项均已不存在 ✓
     同时 .gitignore 已新增 LaTeX/*.{aux,bbl,blg,fdb_latexmk,fls,log,out,
     synctex.gz,toc} 规则，防止再次入库。产物 LaTeX/decycling_ground_state.pdf 保留。
  2. logs/_fix_refs.py、logs/_move_pipelines.py —— 均已不存在 ✓
     功能描述已固化在 重构说明.md 3.1/3.2 节。
  3. logs/_baseline_pre_merge.json —— 已按清单改名为 logs/merge_verify_20260831.json ✓
     内容为 u_fluid / ode / ode_policy 合并前的 18 个基线数值，用于证明
     "合并后逐位一致（最大偏差 0.0）"。

残留引用复核（全项目 grep）：`_fix_refs`、`_move_pipelines`、`_baseline_pre_merge`
三处关键字均无命中；LaTeX 中间产物无 .py/.tex 引用。

制度性结论：本清单证明"先落盘清单、再执行删除"已生效——第六轮虽未回填执行结果，
但清单本身足以在第七轮完成事后核实。这是相对第三轮（删 25 份无清单、事后无法
给出文件名）的实质改进。

---

## `delete_manifest_20260831_r9.txt`  (1904 B)

# 删除清单（第九轮会话 · 阶段一）2026-08-31
# 制度约束（第三轮教训）：先写清单再执行；执行后回填"执行结果"栏。

## 判定依据

| 文件 | 类别 | 判定理由 | 残留引用确认 |
|---|---|---|---|
| solve/round8_rs_stability_v2.py | 同轮被取代的重复实现 | 第 8 轮内部中间版：其 RR 校准功能被 research/statphys/stab_rr_beta_d.py（显式多输入 Jacobian + 二分，更精确）覆盖；其 ER 双副本事件判据被 solve/round8_er_stability.py（同判据 + 阻尼预热 + 分布级稳态诊断，更完善）覆盖。求解记录 §15–§17 描述的最终方法不含此脚本；§19 交付物清单未列。 | 全盘 grep（*.py/*.md/*.tex）：仅文件自身命中，无任何外部引用 |
| decycling_results/round8_stability_v2_rr16.json | 上一条的中间产物 | 随脚本一并删除；其结论（RR K=16 校准）已由 decycling_results/cavity/rr_beta_d_curve.json 以更精确方法重新产出 | 无引用 |

## 不删除的对照说明（避免误删留档）

- solve/round8_scalar_map.py：**保留**。求解记录 §19 明确"已作废，保留作失败路径留档（误用 λ_相干<1）"；本轮在其 docstring 顶部补作废标注。
- research/statphys/stab_conv_probe.py / stab_tworeplica.py：**保留**。失败路径/负面结果留档，自身 docstring 已有弃用标注，求解记录有引用。
- research/statphys/instance_bp_rr.py：**保留**。被 RR 采样器缺陷卡住（记录 §19 已知缺陷），本轮 R9-C 修复采样器后启用。

## 执行结果（回填）

- 2026-08-31 已删除 2 项；删除后 `ls` 逐项核实确认不存在；全盘 grep 复查无残留引用 ✓
- 附带核实：`decycling_results/cavity/rr_beta_d.json` 当前不存在（stab_rr_beta_d.py 重跑即重新生成，
  非缺失）；solve/ 现存 33 项（28 .py + 5 .txt 留档）。

---

## `delete_manifest_20260902.txt`  (1191 B)

删除清单（2026-09-02 架构革新会话，先落盘后删除）
============================================================

| 类别 | 路径 | 理由 | 残留引用确认 |
| --- | --- | --- | --- |
| 字节码缓存 | decycling/__pycache__/（11 .pyc） | 中间产物，python 自动重建 | 无引用（构建缓存） |
| 字节码缓存 | solve/__pycache__/（2 .pyc） | 同上 | 无引用 |

说明：
1. 本轮主体为**移动重组**而非删除（decycling/ 17 模块按学科子包移动、
   solve/ 55 脚本按学科子目录移动），移动不损失任何内容与历史留档。
2. 文档合并产生的删除（求解记录.md、重构说明.md → 并入 随机图去环数.md）
   在内容完整迁入新文档、README 引用更新后执行，单独记录于同文件下方。

文档删除（内容并入后执行）
--------------------------
| 文档 | 去向 | 残留引用确认 |
| --- | --- | --- |
| 求解记录.md | 全文学科化重组并入 随机图去环数.md（编年附录保留可追溯性） | README.md、.workbuddy 记忆已同步更新 |
| 重构说明.md | 整理史并入 随机图去环数.md 工程篇 + 本清单序列 | 同上 |

---

## `delete_manifest_20260902_r26.txt`  (4040 B)

delete_manifest_20260902_r26.txt
=================================
日期：2026-09-02 22:30（第 26 轮）
主题：知识归位 —— 日志与提示词档案蒸馏进权威文档后删除载体
执行人：agent（用户指令：memory 中的 v4 提示词等等以及 memory 记录没有必要保留，
        而应作为知识进入本文件夹其他相关文档的内容中）

原则
----
- 知识只有一处家：流程/合约 → AGENT.md；数学内容、轮次记录、踩坑 → 随机图去环数.md；
  运行与目录 → README.md；脚本索引 → research/README.md。
- 不设独立记忆文件、不设提示词档案目录（分离载体历次与权威文档漂移，附录 D-21）。
- 先写清单再删除；清单必须回填执行结果栏（附录 D-23）。

蒸馏去向（知识已并入，载体方可删除）
------------------------------------
| # | 源知识（原载体） | 归并去向 | 执行结果 |
| 1 | D-15~D-23（三轮日志中的教训） | 随机图去环数.md 附录 D（D-15~D-23） | [done] |
| 2 | β_d(K) 全曲线实测表（2026-08-31 第 8 轮） | 随机图去环数.md §4 空腔侧 | [done] |
| 3 | ER 侧 1RSB θ(c) 文献不存在 + 小 c 无 s=0 可执行口径 | 随机图去环数.md §4「1RSB 现状」 | [done] |
| 4 | θ_RS 表各行口径可能不同（第 16 轮 c≥6 行不可用） | 随机图去环数.md §4 引用警示 | [done] |
| 5 | α_2m⁰ 全表（c=1.5..8 六点） | 随机图去环数.md §5 | [done] |
| 6 | R13-C 度条件化探针：γ_tilt 正但不可定论、γ_full 负值系系综因子伪影 | 随机图去环数.md §5 | [done] |
| 7 | 正则图拒绝采样 d≥6 不可用（须 swap 版） | README.md 目录树 graphs.py 条目 + 附录 D-20 | [done] |
| 8 | 轮次记录制度（改为附录 A 一行制） | 随机图去环数.md 附录 A 末尾约定 + AGENT.md §5/§9 | [done] |
| 9 | 踩坑清单唯一权威位置声明 + 六条高危 | AGENT.md §8（去重，避免与附录 D 双源） | [done] |
| 10 | v2/v3/v4 提示词的历史演进 | 随机图去环数.md 附录 A 轮 24/25/26 | [done] |

删除（载体，内容已蒸馏）
------------------------
| # | 路径 | 理由 | 执行结果 |
| 1 | memory/prompt-archive/goal-command-v2.md | v2 内容（阶段一/二/三结构）已演进为 5 步循环，无独立价值 | [done] |
| 2 | memory/prompt-archive/goal-command-v3.md | v3 = 旧 SOUL.md 全文，被 v4/v5 取代 | [done] |
| 3 | memory/prompt-archive/goal-command-v4.md | v4 = 5 步循环 + 路线表，已并入 AGENT.md | [done] |
| 4 | memory/2026-08-31.md | 第 7/8/9/11/12/13 轮内容已蒸馏进附录 A/D 与 §4/§5 | [done] |
| 5 | memory/2026-09-01.md | 第 16/17 轮内容已在附录 A + §4 | [done] |
| 6 | memory/2026-09-02.md | 第 18–26 轮内容已在附录 A + 附录 D | [done] |
| 7 | memory/MEMORY.md | 索引职能由 AGENT.md §0 文档地图承担 | [done] |
| 8 | memory/（空目录） | 载体已空 | [done] |

改为指针（agent 私有目录只留指针）
----------------------------------
| # | 路径 | 执行结果 |
| 1 | .workbuddy/memory/MEMORY.md | [done] 改为指向 AGENT.md + 权威文档附录 A |
| 2 | .workbuddy/goal-command-v4.md | [done] 已为指针（第 25 轮） |

引用同步（grep 复核）
--------------------
| # | 文件 | 改动 | 执行结果 |
| 1 | AGENT.md | §0 文档地图去 memory 行；§5.4 记录载体→附录 A；§8 踩坑去重复（六条高危 + 指向附录 D）；§9 留档制度改写；页脚 v5.1 | [done] |
| 2 | 随机图去环数.md | 附录 D 增 D-15~D-23；§4 增 β_d 表/1RSB 文献缺口/θ_RS 口径警示；§5 增 α_2m⁰ 全表/R13-C 结论；附录 A 增轮 25/26 + 记录载体约定；§7.1 第 4 步改写 | [done] |
| 3 | README.md | 头部去 memory 指针、加知识归位说明；目录树去 memory/、改权威文档条目；graphs.py 加 d≥6 swap 警示 | [done] |

未改动
------
代码、数值产物、锁定常数表均未触碰，故未运行 tests / verify_r18 / run_all。

---

## `delete_manifest_20260903_diag.txt`  (398 B)

# 删除清单 delete_manifest_20260903_diag.txt
# 日期：2026-09-03（第 44 轮收尾）
# 原则：D-23 一次性诊断工具用完即删

| 路径 | 类型 | 理由 | 执行结果 |
| --- | --- | --- | --- |
| research/secondmoment/diag_c6_inner.py | 一次性诊断脚本 | c=6 内层凹坑诊断（DE 对比）已完成，结论入附录 A 第 44 行 + D-26；无复用价值 | 已删除 |

---

## `delete_manifest_R1048.txt`  (286 B)

# 删除清单 R1048 · 2026-09-14/15
文件：0.816n@c=3）。  （0 字节，2026-09-14 19:42 生成）
成因：Edit 工具内容经 bash 误解析产生的空壳文件名（非项目资产、非索引引用）
核验：grep -r '816n@c' 全库无引用（除本清单）
执行：rm

---

## `move_manifest_20260902_r22.txt`  (3399 B)

# 迁移清单（第 22 轮会话开工审计）2026-09-02
# 制度：先写清单再动手（第三轮教训）。本轮无删除，仅迁移。
# 事项：logs/ 根目录 16 个 roundN_*.txt 运行留档迁入 logs/runs/（r18 既定约定
# “输出 txt 迁 logs/runs/”的收尾欠账；refscan 全局引用检查已完成）。
#
# 引用情况：
#   - 15 个文件 SAFE（无引用或仅自引用内容）
#   - round17_theta_rs_out.txt 被 logs/reorg_report_20260902.md:104 引用
#     -> 迁移后同步更新该引用为 logs/runs/round17_theta_rs_out.txt
#
logs/round17_theta_c3.txt        -> logs/runs/round17_theta_c3.txt
logs/round17_theta_c4.txt        -> logs/runs/round17_theta_c4.txt
logs/round17_theta_c6.txt        -> logs/runs/round17_theta_c6.txt
logs/round17_theta_c8.txt        -> logs/runs/round17_theta_c8.txt
logs/round17_theta_rs_out.txt    -> logs/runs/round17_theta_rs_out.txt
logs/round6_cavity_audit_out.txt -> logs/runs/round6_cavity_audit_out.txt
logs/round8_betad_curve_out.txt  -> logs/runs/round8_betad_curve_out.txt
logs/round8_betad_out.txt        -> logs/runs/round8_betad_out.txt
logs/round8_er_stab_out.txt      -> logs/runs/round8_er_stab_out.txt
logs/round8_rr_instance_bp_out.txt -> logs/runs/round8_rr_instance_bp_out.txt
logs/round9_instance_scan_out.txt  -> logs/runs/round9_instance_scan_out.txt
logs/round9_mech_out.txt           -> logs/runs/round9_mech_out.txt
logs/round9_rr_damp_out.txt        -> logs/runs/round9_rr_damp_out.txt
logs/round9_rr_instance_bp_out.txt -> logs/runs/round9_rr_instance_bp_out.txt
logs/round9_rs_branch_out.txt      -> logs/runs/round9_rs_branch_out.txt
logs/round9_theta_table_out.txt    -> logs/runs/round9_theta_table_out.txt
#
# 第二批（同批 refscan，全部为 SAFE/自引用/历史清单提及）：
#   round13_tests.txt 与 round13_theoremF_out.txt 被 reorg_manifest_20260902_r18.txt
#   作为历史重复组证据提及（4 处）-> 迁移后同步更新为 logs/runs/ 路径
logs/cot_round4.txt                -> logs/runs/cot_round4.txt
logs/round11_boundary_out.txt      -> logs/runs/round11_boundary_out.txt
logs/round12_verify_c8.txt         -> logs/runs/round12_verify_c8.txt
logs/round13_degcond_out.txt       -> logs/runs/round13_degcond_out.txt
logs/round13_rigor_out.txt         -> logs/runs/round13_rigor_out.txt
logs/round13_tests.txt             -> logs/runs/round13_tests.txt
logs/round13_theoremF_out.txt      -> logs/runs/round13_theoremF_out.txt
logs/round13_treesum_out.txt       -> logs/runs/round13_treesum_out.txt
logs/round14_alpha_table.txt       -> logs/runs/round14_alpha_table.txt
logs/round14_degcond_out.txt       -> logs/runs/round14_degcond_out.txt
logs/round15_alpha_d_table_out.txt -> logs/runs/round15_alpha_d_table_out.txt
logs/round15_kkt_out.txt           -> logs/runs/round15_kkt_out.txt
logs/round15_kkt_verify_out.txt    -> logs/runs/round15_kkt_verify_out.txt
logs/round15_quench2m_quick.txt    -> logs/runs/round15_quench2m_quick.txt
logs/round15_tests.txt             -> logs/runs/round15_tests.txt
logs/round16_rs_branch_out.txt     -> logs/runs/round16_rs_branch_out.txt
logs/round16_theta_rs_out.txt      -> logs/runs/round16_theta_rs_out.txt
logs/round17_theta_c1.5.txt        -> logs/runs/round17_theta_c1.5.txt
logs/round17_theta_c2.txt          -> logs/runs/round17_theta_c2.txt
logs/round17_theta_c10.txt         -> logs/runs/round17_theta_c10.txt

---

## `move_manifest_20260902_r25.txt`  (3346 B)

move_manifest_20260902_r25.txt
================================
日期：2026-09-02 22:15（第 25 轮）
主题：项目资产从 agent 私有目录归位到项目目录（v5 资产归位）
执行人：WorkBuddy agent（用户指令：本项目不止使用 WorkBuddy 一款 agent，
        提示词与记忆不得完全存放于 .workbuddy / .codebuddy 私有目录）

原则
----
- 项目内目录为唯一权威位置；agent 全局/私有目录只允许放"一行指针"，
  不允许存放项目内容（换 agent 即失忆 + 双源失同步）。
- 先写清单再删除（附录 D-7 / D-23：清单必须回填执行结果栏）。

迁出（copy，源保留至确认无引用后清理）
--------------------------------------
| # | 源路径 | 目标路径 | 执行结果 |
| 1 | .workbuddy/memory/2026-08-31.md | memory/2026-08-31.md | [done] 复制，内容一致 |
| 2 | .workbuddy/memory/2026-09-01.md | memory/2026-09-01.md | [done] 复制，内容一致 |
| 3 | .workbuddy/memory/2026-09-02.md | memory/2026-09-02.md | [done] 复制，内容一致 |
| 4 | .workbuddy/memory/MEMORY.md | memory/MEMORY.md | [done] 复制后重写为项目内权威索引 |
| 5 | .workbuddy/goal-command-v2.md | memory/prompt-archive/goal-command-v2.md | [done] |
| 6 | .workbuddy/goal-command-v3.md | memory/prompt-archive/goal-command-v3.md | [done] |
| 7 | .workbuddy/goal-command-v4.md | memory/prompt-archive/goal-command-v4.md | [done] |
| 8 | ~/.codebuddy/SOUL.md（/goal v4 正文） | AGENT.md（整合为 v5） | [done] 深度整合，非简单搬运 |

新建
----
| # | 路径 | 说明 | 执行结果 |
| 1 | AGENT.md | 多智能体研究合约 v5（自包含，与 agent 无关） | [done] |
| 2 | memory/ | 项目内记忆权威目录（MEMORY.md + 逐日日志） | [done] |
| 3 | memory/prompt-archive/ | 提示词 v2/v3/v4 历史留档 | [done] |

改为指针（不删文件，仅替换内容，避免 agent 侧空指针）
------------------------------------------------------
| # | 路径 | 执行结果 |
| 1 | .workbuddy/memory/MEMORY.md | [done] 替换为 3 行指针 → memory/MEMORY.md |
| 2 | .workbuddy/goal-command-v4.md | [done] 替换为指针 → AGENT.md |
| 3 | ~/.codebuddy/SOUL.md | [done] 保留人格段，/goal 段替换为一行指针 → AGENT.md |

删除
----
| # | 路径 | 理由 | 执行结果 |
| 1 | .workbuddy/goal-command-v2.md | 已归档至 memory/prompt-archive/ | [done] |
| 2 | .workbuddy/goal-command-v3.md | 已归档至 memory/prompt-archive/（原 SOUL 内容） | [done] |
| 3 | .workbuddy/memory/2026-08-31.md | 权威副本在 memory/ | [done] |
| 4 | .workbuddy/memory/2026-09-01.md | 权威副本在 memory/ | [done] |
| 5 | .workbuddy/memory/2026-09-02.md | 权威副本在 memory/ | [done] |

引用同步（grep 复核）
--------------------
| # | 文件 | 改动 | 执行结果 |
| 1 | README.md | 头部加 AGENT.md / memory/ 指针；科学现状节引用改为 AGENT.md §2 | [done] |
| 2 | 随机图去环数.md | 头部"流程与提示词"改指 AGENT.md；§7.1 记录模板路径 .workbuddy/memory/ → memory/ | [done] |
| 3 | memory/MEMORY.md | 重写为项目内权威索引 | [done] |
| 4 | memory/2026-09-02.md | 追加第 25 轮日志 | [done] |

未改动
------
代码、数值产物、锁定常数表均未触碰，故未运行 tests / verify_r18 / run_all。

---

## `r789_row.txt`  (2511 B)

| 789 | 09-11 | **census 口径的根本纠正 + 定义级线性化（F3 局部稳定侧；新纪律 D-55）**：(i) **对象纠正**：项目自 R574 起测的 census 算子 T[b,j]=E[Σ_i J_i·1[par_i∈j] \| out∈b] 是**回向/条件算子**，而局部稳定（重构）所需的是**前向导数算子** A[b,j]=dΦ(b)/dε_j（Φ: ν↦law(δ'⁺)）——两者谱不同，是**不同数学对象**；(ii) **定义级公式（新）**：A[b,j]=Σ_k P(K=k)·k·E[P(ψ(X_j)∈b) − P(ψ(0)∈b)]，ψ(x;D_o,S_o)=max(0, max(x,D_o) − (S_o+x−1)⁺)（被标记槽位取值 x 时的输出；D_o/S_o = 去掉自己的 max/和）；在 4 原子测度上以**全枚举**（K≤8、逐槽）逐位钉死（MC/暴力 = 1.00/1.00/1.04，偏差 = O(h) 格内散布），并据此抓到「归一化必须除以**样本数**而非槽位数」（否则引入 1/c 因子——c=3 时把 0.90 误读成 0.30，本弧一次真实自纠错）；(iii) **新结构引理 R789-A**：**A = C − c·p₀⊗1ᵀ，C ≥ 0 且列和 ≡ c**（等价 A = c(P − p₀1ᵀ)，P 列随机）⟹ **1ᵀA = 0**（0 必为左特征值、列和逐列为零）；**局部稳定 ⟺ ρ(P\|_{1^⊥}) < 1/c**；(iv) **数值（前向/定义级算子，无原子密度口径，M=100）**：**ρ(2)=0.9594 / ρ(3)=0.9029 / ρ(4)=0.9779**（余量 4%/10%/2%）；**ρ(\|A\|)=1.09 / 1.54 / 2.20 > 1** ⟹ **符号相消对正确算子同样必需**（R576-A 的严格重述，非口径伪影）；‖A‖_∞≈34–39、‖A‖_2≈4.1–4.3 ≫ ρ ⟹ 强非正规 + 瞬态增长（R784 同族）；(v) **唯一性数值**：四个差异极大初值（均匀 / near-0 / near-θmax / 双原子）收敛到**同一密度**（a=0.233、m_f=0.767，两两 TV ≈ 0.02 = MC 噪声）⟹ R301-302 的「天花板族非唯一」**未再现**（疑为当时口径伪影）；(vi) **诚实边界**：本弧**无窗口改进**；结论对 P1a 下界侧是**收紧而非放松**（c=4 余量仅 2%，解析界仍须符号感知）；**c ≥ 6 的密度迭代未收敛**（tv_tail=0.35，与 c_ceiling≈4.2 附近的结构变化有关，须诊断）；(vii) 新脚本 `research/finiten/census_density_op.py`（无原子密度迭代 + 值域箱口径）、`census_lin_definitional.py`（定义级线性化）、`census_crn.py`（CRN 验证）；落盘 `finiten/census_density_op.json` / `census_lin_definitional.json` / `census_crn.json`；(viii) 下一步 = c≥6 收敛诊断 + 用 R789-A 的分解（rank-one 负项）设计符号感知解析界 |

---

## `r789_bullet.txt`  (1261 B)

- **R789（09-11）census 口径根本纠正 + 定义级线性化（P1a 下界侧 F3）**：项目 census 自 R574 起测的是**回向/条件算子**（T[b,j]=E[Σ_i J_i·1[父在格 j]｜输出在格 b]），而局部稳定（重构）需的是**前向推前导数** A[b,j]=dΦ(b)/dε_j（Φ: ν↦law(δ'⁺)）——**不同数学对象**（新纪律 D-55）；定义级公式 A[b,j]=Σ_k P(K=k)·k·E[P(ψ(X_j)∈b)−P(ψ(0)∈b)]（ψ(x;D_o,S_o)=max(0,max(x,D_o)−(S_o+x−1)⁺)）在 4 原子测度**全枚举**上逐位钉死（MC/暴力=1.00/1.00/1.04），并据此抓到「归一化须除**样本数**而非槽位数」（否则引入 1/c 因子，把 0.90 误读成 0.30）；**新引理 R789-A**：A = C − c·p₀⊗1ᵀ（C ≥ 0、列和 ≡ c）⟹ **1ᵀA=0**；**ρ(2/3/4) = 0.959 / 0.903 / 0.978**（余量 4% / 10% / 2%）、**ρ(|A|) = 1.09 / 1.54 / 2.20 > 1 ⟹ 符号相消对正确算子亦必需**（R576-A 的严格重述）、‖A‖_∞ ≈ 34–39 强非正规；四初值收敛到同一密度 ⟹ R301-302「天花板族非唯一」未再现；c ≥ 6 密度迭代未收敛（待诊断）。**本弧无窗口改进，但把下界侧判据从"口径依赖的数值"提升为"定义级对象 + 结构引理"（可入稿）。**

---

## `r790_row.txt`  (3642 B)

| 790 | 09-11 | **零温 RS 局部稳定的**真实阈值 c\\* ≈ 5**：前向导数算子 ρ(c) 跨过 1（大 c 侧 1RSB 首次由非 census 论据正面确认；障碍②重新开为"已证"）**：(i) **收敛缺陷修复**：R789 的密度迭代在 c ≥ 6 无收敛平台（TV ~0.35@1500 迭代 ≫ MC 噪声 ~0.01；诊断为**边缘剖面慢漂移/振荡**）；引入**分布级阻尼** ν←(1−d)ν+d·T(ν)（d=0.3；与 `popdyn_rs` 同语义，**逐指标阻尼仍是 bug**）后 **tv_tail = 0.0037–0.0043 于全部 c ∈ [4,10]** ⟹ 收敛平台干净（新脚本 `research/finiten/census_damped.py`，落盘 `finiten/census_damped.json`）；阻尼不移动不动点（ν=(1−d)ν+dT(ν) ⟺ ν=T(ν)）且 c=4 阻尼值 0.9747 vs 非阻尼 0.9779 逐位一致 ✓；(ii) **主结果（定义级前向算子 ρ，M=100，d=0.3，reps=3）**：**ρ(4)=0.975 / ρ(4.5)=0.996 / ρ(5.0)=0.992（d=0.5 交叉验证 0.999）/ ρ(5.5)=1.0003 / ρ(6)=1.103（d=0.5 给 1.106）/ ρ(8)=1.485 / ρ(10)=1.774** ⟹ **ρ 在 c ∈ (5.0, 5.5) 跨过 1**，**大 c 侧 RS 局部稳定失效**；同时 ρ(|A|) = 2.20/2.44/2.53/2.63/2.91/3.14 与 ‖A‖_2 = 4.3→15.7 继续增长（相消效率随 c 恶化）；(iii) **唯一性复核（c=6）**：四初值（uniform / near-0 / near-θmax / 峰在 0.44）收敛到**同一测度**（a=0.3537±0.0004、q999=0.450、两两 TV = 0.014–0.018 = MC 噪声）⟹ 阻尼路径到达的**是唯一不动点**（ρ=1.10 不是"另一个不动点"）；(iv) **顶本征向量形状（c=6）**：**集中于箱 0（近零区，含 0 原子，g≈0.99）并对边缘带（箱 83–89，x≈0.42–0.45）呈弱负相关（g≈−0.03…−0.04）** ⟹ 失稳模 = **「0 原子 ↔ 边缘带」的质量交换**，与 R786 的"支撑上确界边界层"同族但落在**低端**；(v) **与既有结果的一致性**：① R203 的正则图判据 (d−1)ρ_J²、ρ_J=(d−3)/(d−1) 给 **d_c = 5**（d=4<1、d=5≈1、d≥6>1），ER 侧 c*≈5 **与之吻合**；② **R223 的零温 λ(∞,c) 阈值 c*≈5 被本弧以"正确的算子在正确的测度上"复活**（R227 曾把 λ≈1 归为"中性规范模"，R276/277 又整体重估了 census 数值 ⟹ 该数值链一直无定论，本弧以定义级算子给出定论）；③ R733 的 c_ceiling ≈ 4.1–4.2（天花板坍缩）与本阈值**同量级但不同机制**；④ R579/R582 的"c\\*≈7"（已由 R732 因初始化越域撤销）**不复活**（本弧给 5.0–5.5）；(vi) **战略后果（重要）**：**定理 E′（φ/n ≥ θ_RS，条件于 RS 局部稳定）的有效域被收紧为 c ≲ 5**——故 §0"下界侧 = 定理 E′ 假设无条件化"这条活路线**对 c ≥ 6 在原理上不可能**（假设为假）；大 c 侧必须走 1RSB 机制（DSS 式概率方法）或另辟他途；这也解释了为何 R773/R785 的 d=6/8/10 正则 ILP 虽数值入窗却始终无法由 RS 论证闭合（**注意张力**：正则 d=6 的 (d−1)ρ_J²=1.8>1 却 ILP 命中 θ_RS(6)=0.4236 ⟹ 可能"ρ>1 但 1RSB 修正为零"，或 n=60–100 未达渐近——**列为 OPEN**）；(vii) **诚实边界**：本弧为**负面/结构**结论，P3 窗口不变；ρ>1 是数值（M=100/200、两种阻尼、四初值），**不是定理**；R789-A 的 A = C − c·p₀⊗1ᵀ 结构未用于 c* 的解析定位；(viii) 下一步 = ①用 R789-A 把 ρ=1 的临界条件化为关于平稳密度 f 的一条显式不等式（"0 原子 ↔ 边缘带"的耦合）；②M=200 稳健性收口；③若阈值稳，则 §0 的"下界活路线"须改写为"c ≤ 5 的 E′ 无条件化 + c ≥ 6 的 1RSB 路线" |

---

## `r790_bullet.txt`  (1088 B)

- **R790（09-11）零温 RS 局部稳定的真实阈值 c\\* ≈ 5（大 c 侧 1RSB 首次由非 census 论据正面确认）**：修 R789 的 c ≥ 6 迭代不收敛（分布级阻尼 ν←(1−d)ν+d·T(ν)，d=0.3，tv_tail 全程 0.004）；定义级**前向**算子 ρ(c) = **0.975(4) / 0.996(4.5) / 0.992–0.999(5) / 1.0003(5.5) / 1.103(6) / 1.485(8) / 1.774(10)** ⟹ **ρ 于 c ∈ (5.0, 5.5) 跨过 1**；c=6 四初值收敛同一测度（两两 TV ≈ 噪声）⟹ 唯一不动点；顶本征向量 = **「0 原子（箱 0，g≈0.99）↔ 边缘带（x≈0.42–0.45，g≈−0.03）」的质量交换模**。与 R203 正则判据 d_c=5、R223 的 c*≈5（曾被 R227 归为中性规范模）吻合；R732 撤销的 c\\*≈7 **不复活**。**战略后果**：**定理 E′ 有效域收紧为 c ≲ 5**——"下界假设无条件化"对 c ≥ 6 原理上不可能，大 c 侧须走 1RSB（DSS 式）或另辟；张力（正则 d=6 判据超临界却 ILP 命中 θ_RS(6)）列为 OPEN。新脚本 `research/finiten/census_damped.py`、落盘 `finiten/census_damped.json`。

---

## `d55.txt`  (1239 B)

55. **算子的"方向"必须与判据匹配：census 的"回向/条件算子" ≠ 局部稳定所需的"前向导数算子"（第 789 轮）**：项目自 R574 起把 census 算子定义为 T[b,j]=E[Σ_i J_i·1[父在格 j] | 输出在格 b]（**输出条件化**），并以其谱半径判"零温局部稳定"。但重构/局部稳定判据需要的是**前向导数**（边界扰动如何沿树向上传播）A[b,j]=dΦ(b)/dε_j，Φ: ν↦law(δ'⁺)。两者是**不同的线性算子**（一个是后验/回向核，一个是推前导数），谱不相等；R574–R788 的全部 ρ 数值（0.887–0.999）都属于前者，不得直接当作局部稳定判据。**纪律**：① 凡用"谱半径 < 1"作稳定性判据，必须显式写出算子定义式并核对"扰动→响应"方向（**前向 = d输出/d输入**；**回向 = 给定输出的输入后验**）；② 必须声明归一化口径——是除以**样本数**还是**槽位数**（后者引入 1/c 因子：第 789 轮曾因此把 ρ=0.90 误读为 0.30，并由 4 原子全枚举抓住）；③ 任何新线性化算子须在**小离散测度全枚举**上与实现逐位对照后才可用于路线判断（本轮的 MC/暴力 = 1.00/1.00/1.04 即为范式）。
