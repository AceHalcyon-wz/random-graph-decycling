# -*- coding: utf-8 -*-
"""
R1484 -- AGENT.md optimization round 2 (user-approved packages 1/2/3 +
long-horizon initiative protocol).

Edits (all on AGENT.md, LF-only, binary I/O, exactly-one-hit asserts):
  1.  §2  append Delta-side status line (after the "缺口 36%" line)
  2.  §4.1 section replace (curated 12-row route summary)
  3.  §4.2 section replace (7-item priority list, B_11 inserted)
  4.  §7  pointerize D-21/22/64 row
  5.  §7  pointerize D-47/51/52 row
  6.  §0  volume number 1 MB -> 1.2 MB
  7.  H1  append: >5-line inline scripts must be .py
  8.  H4  append items 10/11 (variable shadowing; unpack semantics)
  9.  H5  append item 8 (no truncated diagnostics)
  10. §1 discipline 6 append: long-horizon initiative protocol (5 clauses)
"""
import sys

PATH = "AGENT.md"

S21_OLD = '下界 census ρ < 1（缺口 64%）、上界 gap = o(n)（缺口 36%）。'
S21_NEW = S21_OLD + '\n- **Δ-侧（相邻对 Kahn / $B_{11}$-链）状态（2026-10-16 增补）**：$B_{11}$-链 $=$ 填充链 $+$ 基例（基例 PROVED）；单步填充已三段化——$c$-引理、引理 A 与负胞定位刻画（均 PROVED）、**Tm 注入三域零碰撞**（$916 / 12\\,392 / 3\\,308$ 全落正像）、残差 $686$ 与 RC 块配对收尾中。细节见 `随机图去环数.md` §1.5.9（壬）。'

S41_NEW = '''### 4.1 路线状态摘要（详表 = `随机图去环数.md` §7.2）

| 路线 | 状态 |
| --- | --- |
| **相邻对 Kahn / Level-3（F28，含 $B_{11}$-链与填充步）** | **OPEN（近月主攻）**：填充链＋基例（基例 PROVED）；单步填充三段 PROVED（$c$-引理 / 引理 A / 负胞刻画）$+$ Tm 注入三域零碰撞；RC 块配对与残差 $686$ 链式修复收尾中 |
| 一阶矩阶梯（退火 → m 条件化 → 度条件化 → 2-核条件化） | **DONE**（定理 B/F/G + ℓ(2核)；$c\\le4$ 由 LP 对偶证书接棒（R1179-A），$c\\ge6$ 仍由此阶梯独占） |
| 条件二阶矩 F2 | **EXCLUDED（全 c）**（$\\alpha_{P2}\\approx0.79<\\alpha_d$） |
| 伪森林插值 F3 / 定理 E′ 链 | **部分 DONE**（唯一未证假设 = RS 支局部稳定（$c\\le5.4$）） |
| min-sum 紧性 F13 / ER 上界闭缝 | **OPEN（深猜想）**（二分定理 $+$ $\\mathrm{gap}\\ge k/10$ 首例；`conj:gapone` 最弱形态） |
| 正则图 M2-P1a（归约 R806-A + SSC） | **OPEN（冲一区主跳）**（剩 (A4) 二阶矩 $+$ $b(d)$ 阈值存在性） |
| census 谱隙（下界 E′ 无条件化） | **OPEN**（主路径 = S1 单标量正性 $F_-(c)>0$） |
| 算法侧（dynW / F18） | **降级复审**（dynW = 文献 BPD 再实现；按 Zhou-BPD 参数复现，E-9） |
| F4 / F5 / F8 / F10 / F11 族 | **BLOCKED / EXCLUDED**（原因见 §7.2） |
| F14 截断度 $+$ DMS · F16 定向族 · F17 尘交换 | **F14 OPEN（两障碍减一）/ F16 DONE / F17 BYPASSED** |
| F19–F23 · F27（工具带） | **OPEN**（联合 EGF / container / spread / 零自由域 / 分解法 / ER-whp 凹性） |
| F24 Bethe $(\\beta)$-路线 · F25 度方案（EXCLUDED）· F26 $H_q$ 机器（PARTIAL） | **$(U)$ 侧核心**（F24 为唯一正面形态；F26 鞍点解析面建成） |

'''

S42_NEW = '''### 4.2 当前优先级

1. **M2-P1a**（归约 R806-A ⟹ (A4) 重叠 Laplace + Hessian + b(d) 阈值存在性；SSC 可和性已闭合）——冲一区主跳。
2. **census 谱隙 S1**（F₋(c) > 0 于 c ≤ 5.4，谱测度 × 1/dist 两步）。
3. **Δ-侧 / 相邻对 Kahn 链（近月主攻）**：填充步收尾（RC 块配对 + 残差 686 链式修复 + 紧匹配 Hall 论证）→ 回接 $B_{11}$-链 → Level-3；同步推进相邻对 Kahn 的 fugacity 全域。
4. **δ(d) 机制机器**（有限 β fugacity ℓ-分解，目标 ε_ℓ = 1/2 的主导 ℓ\\*）。
5. **ER 上界闭缝**（F13 conj:gapone + F18 复位后的流体 ODE）。
6. **F18 复位**：按文献参数复现 BPD，判定 conj:algogap 的正确版本（E-9 行动项）。
7. 手稿收尾（干净定理入稿 + 待入稿增量清单见 `随机图去环数.md` §7.4）。

'''

S7A_OLD = '- **D-21 / D-22 / D-64**：执行与入录**同轮完成**，中断先写"中断点"标记；大改权威文档后 grep 复核；**同一文件禁同消息并行编辑**。'
S7A_NEW = '- **D-21 / D-22 / D-64**：细则已固化 **§6.4（H1/H2）** 与附录 D 指针行；要点 = 同轮入录 / 中断点标记 / 大改后 grep 复核 / 同文件禁同消息并行编辑。'

S7B_OLD = '- **D-47 / D-51 / D-52**：构造型删除集/堆贪心必须回推陈旧项与未选中项（含终止哨兵），并用"显式计数 + 独立验证 + 与 ℓ 相容"三查收尾；ILP 规模上限 n ≤ 500 且批量逐点 try/except。'
S7B_NEW = '- **D-47 / D-51 / D-52**：细则见附录 D 指针行（§5.4 H8 / §6.5 H5）；要点 = 构造型证书"显式计数 + 独立验证 + 与 ℓ 相容"三查收尾；ILP 规模上限与批量 try/except。'

S0_OLD = '四份约 1 MB，1000K 上下文余量充足；'
S0_NEW = '四份合计约 1.2 MB（2026-10-16 实测），1000K 上下文余量充足；'

H1_OLD = '**字节负增长 = 第一嫌疑是换行 / 编码转换**；写后做 **grep + 字节数 + 全文严格 UTF-8 解码** 三重校验。'
H1_NEW = H1_OLD + ' **>5 行的内联脚本一律写成 `.py` 文件**（`python -c` 引号 / 转义两犯，D-73 前科）。'

H4_OLD = '⑨ 类权重的重数系数须在单边 / 最小支撑上先对撞（D-155）。'
H4_NEW = H4_OLD + ' ⑩ 循环 / 解包变量**禁遮蔽函数名 / 模块名**（r1479：`for t, load in …` 致 `load()` 抛 `UnboundLocalError`、脚本中止）；⑪ 回调 / 辅助函数的返回结构解包须与签名语义对齐（r1466：`nbrs` 返回 `(cell, name)` 被解成 `(mv, nxt)` 而崩溃）。'

H5_OLD = '⑦ 机制断言（含联动蕴含式）须逐端分别核验（D-164）。'
H5_NEW = H5_OLD + ' ⑧ 诊断 / 统计输出**禁截断**——违例计数必须报总计数或显式标注"已截断"（r1462：`viol > 5: break` 使一切非零违例全显示为 6）。'

S1_OLD = '**每回合末自检三问**：后台有任务在跑吗？路线表还有 OPEN 吗？P1a 证完了吗？'
S1_NEW = S1_OLD + '\n\n**长程主动性协议（2026-10-16 增补，用户指令"增强推进与完成长程任务的主动性"）**：① **单体主线**——每会话绑定唯一"当前主攻里程碑"（首轮记录定义与缺口清单）；② **缺口清单制**——常驻"距目标最短缺口清单"（$\\le7$ 条，含判据与下一动作），每轮至少推进或修正一条；③ **零等待决策**——授权范围内（读写项目文件、跑计算、改文档）自主执行，不以"是否继续 / 等待确认"打断，仅"需用户信息 / 授权 / 外部资源"可停；④ **接力自启动**——每回合末在文档写明"下一轮首动作"（一行），使后继会话零上下文可续跑；⑤ **里程碑滚动**——里程碑达成 → 对抗审查（纪律 5）→ 立即定义下一里程碑。'


def section_replace(txt, start, end, new_block):
    i = txt.find(start)
    j = txt.find(end, i + 1)
    if i < 0 or j <= i:
        raise SystemExit("section markers not found: %r / %r" % (start[:30],
                                                                  end[:30]))
    return txt[:i] + new_block + txt[j:]


def main():
    raw = open(PATH, "rb").read()
    b0 = len(raw)
    txt = raw.decode("utf-8")
    if "\r" in txt:
        raise SystemExit("ABORT: CR present (expected LF file)")

    for old, new, tag in [(S21_OLD, S21_NEW, "S2"),
                          (S7A_OLD, S7A_NEW, "S7a"),
                          (S7B_OLD, S7B_NEW, "S7b"),
                          (S0_OLD, S0_NEW, "S0"),
                          (H1_OLD, H1_NEW, "H1"),
                          (H4_OLD, H4_NEW, "H4"),
                          (H5_OLD, H5_NEW, "H5"),
                          (S1_OLD, S1_NEW, "S1-6")]:
        c = txt.count(old)
        if c != 1:
            raise SystemExit("ABORT %s: %d hits" % (tag, c))
        txt = txt.replace(old, new)

    txt = section_replace(txt,
                          "### 4.1 路线状态摘要（详表 = `随机图去环数.md` §7.2）",
                          "### 4.2", S41_NEW)
    txt = section_replace(txt, "### 4.2 当前优先级", "### 4.3", S42_NEW)

    out = txt.encode("utf-8")
    open(PATH, "wb").write(out)
    raw2 = open(PATH, "rb").read()
    txt2 = raw2.decode("utf-8")
    if "\r" in txt2:
        raise SystemExit("ABORT: CR introduced")
    print("OK. bytes %d -> %d (%+d); lines %d -> %d"
          % (b0, len(raw2), len(raw2) - b0,
             raw.count(b"\n") + 1, raw2.count(b"\n") + 1))


if __name__ == "__main__":
    main()
