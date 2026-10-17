# -*- coding: utf-8 -*-
"""
R1483-a -- harness migration step 1: AGENT.md edits (atomic, binary I/O).

Six replacements (each with exactly-one-hit assertion):
  1. §5.1 += H3 (background/long-task discipline)
  2. §5.4 += H6 + H8 (numeric-decision + reproducibility)
  3. §6.2 := H7 (repository discipline)
  4. §6.4 := H1 (write hygiene)
  5. §6.4 := H2 (edit hygiene)
  6. new §6.5 (H4 + H5) inserted before "## 7."
Keeps file LF-only; reports byte diff; asserts no CR introduced.
"""
import io
import sys

PATH = "AGENT.md"

R1_OLD = '**日志一律 `> logs/<任务名>.log 2>&1` 直写文件，禁用 `| tail/-grep` 管道**（管道缓冲使进度直到结束才可见，多次误判"无输出 = 未运行"）。进度检查 = 读日志文件或落盘 JSON。'
R1_NEW = R1_OLD + '\n- **后台与长任务纪律（harness H3；细则由附录 D 工程条目迁移，源：D-8 / D-12 / D-69 / D-153）**：① 一切 >1 min 计算用**工具级 `run_in_background`**（禁 shell `nohup`/`&`——沙箱下被静默回收）；② 启动后 1 分钟内**回读日志 / 进程表**确认"在跑 vs 已死"（看文件字节增长），不得假设"无报错 = 在跑"；③ 长任务每 seed / 每阶段 `print(flush=True)` 一行进度（零字节日志无法区分"在跑 / 卡死"）；④ 中断重跑前先核对已完成进度（断点续跑），避免重复计算。'

R2_OLD = '**优先路径 = 小 n 枚举 + 解析交叉 + 与落盘 JSON 互校**；重算同一台机器的输出**不算**独立验证。**构造型证书三查**：①独立并查集验证（不复用算法自身簿记）②与严格下界相容（`|S|/n < ℓ` 即判 bug）③规模用显式计数。'
R2_NEW = R2_OLD + '\n\n**数值判定纪律（harness H6；源：#7 / D-95 / D-121 / D-140 / D-155）**：① 判据能用精确算术（`Fraction` / `sympy` / 整数）者一律精确，浮点仅作筛查；② 浮点报出的"违例 / 越界"先精确复核再采信；③ "两巨量之差"与"同源逻辑复用"两条路径设假过防线；④ **误差不随步长缩小 ⟹ 先怀疑检验本身**（不是新物理）。\n**可复现性纪律（harness H8；源：D-52 / D-160）**：入档运行记录以"参数 + 脚本态 + 复跑命令"三项可复现为准；复跑不复现者**当场标注失效**、禁止后续引用；批量扫描按"成功 / 超时 / 未完成"三类计数入档。'

R3_OLD = '删除制度：先写清单再删（清单常驻 `logs/delete_manifest_*.txt` 等）并回填执行结果。'
R3_NEW = '**仓库纪律（harness H7；源：#23 / #56）**：① 一次性迁移 / 同步 / 调试脚本**用完即删**（不得留仓成孤儿）；② `tools/` 只放**常驻工程工具**（临时脚本一律不放）；③ 删除制度：先写清单再删（`logs/delete_manifest_*.txt`）并**回填执行结果**。'

R4_OLD = '**编码与写盘**：文件强制 **UTF-8（无 BOM）**；**禁经 GBK 终端 / `echo` / `cat` 直写文档**（实测会写入非法字节）；一律用 Write/Edit 工具或 python `pathlib` 的 UTF-8 原子写；写后做 **grep + 字节数 + 全文严格 UTF-8 解码** 三重校验。'
R4_NEW = '**编码与写盘（harness H1；源：D-63 / D-79 / D-159）**：文件强制 **UTF-8（无 BOM）**；**禁经 GBK 终端 / `echo` / `cat` 直写文档**（实测会写入非法字节）；一律用 Write/Edit 工具或 python `pathlib` 的 UTF-8 原子写；对既有文件做脚本"读-改-写"时必须 **binary 读 + binary 写**（读写均 `newline=''` 或 bytes 层操作），改后断言行尾守恒（CRLF 文件：`\\r\\n` 计数恒等于行数）；**字节负增长 = 第一嫌疑是换行 / 编码转换**；写后做 **grep + 字节数 + 全文严格 UTF-8 解码** 三重校验。'

R5_OLD = '**大改协议**：`cp` 备份 → **单次 python 原子脚本**（含**前缀断言**与位移单调性检查）→ 改后 grep 双断言 → 报差分；**禁同消息并行编辑同一文件**（D-64）；遇 modified-since-read 冲突按 D-22/D-63 重读盘对齐。'
R5_NEW = '**大改协议（harness H2；源：D-63 / D-64 / D-65 / D-133）**：`cp` 备份 → **单次 python 原子脚本**（含**前缀断言**与位移单调性检查）→ 改后 grep 双断言 → 报差分；**禁同消息并行编辑同一文件**（D-64）；**追加新段禁用段头行作锚点**（D-65：新旧段会被一同替换）；**禁用盲字符串 `find()` 手术**（全角 / 半角失配 ⟹ `find()` 返回 −1 ⟹ 插入错位，D-63）；"追加"与"替换"语义须显式核对（D-133）；遇 modified-since-read 冲突按 D-22/D-63 重读盘对齐。'

R6_OLD = '## 7. 高危陷阱（行为相关；完整 64 条见 `随机图去环数.md` 附录 D）'
R6_NEW = '''### 6.5 实现与验证纪律（harness；由附录 D 工程条目迁移固化，2026-10-16）

**H4 实现纪律（索引与对象；源：D-100 / D-117 / D-119 / D-129 / D-131 / D-135 / D-145 / D-147 / D-148 / D-149 / D-150 / D-157 / D-158 / D-161 / D-163）**：① 位序 / 掩码基准一律取"本函数内实际使用的边表"并 `assert len(edges) == expected`（D-158：跨函数取索引错位一位、静默分类错误）；② 权重与标签按**边索引**对齐，禁以顶点对作键（D-119：平行边 / 收缩图覆盖）；③ 槽位序与顶点序不一致时**显式重排**（D-131 / D-135，三犯）；④ 多重图判定必须用多图类型（D-100：`networkx.Graph` 去重平行边造假失配）；⑤ 禁链式赋值共享可变对象（D-148）；⑥ 回滚式并查集**禁路径压缩**（D-117）；⑦ 系数多项式字典禁留"零残渣键"（D-145）；⑧ 分片合并前公共偏移须归一化（D-147）；⑨ 类权重的重数系数须在单边 / 最小支撑上先对撞（D-155）。

**H5 验证器与门禁（源：D-89 / D-101 / D-124 / D-125 / D-127 / D-151 / D-160 / D-161 / D-162 / D-164 / D-165 / D-166）**：① 新验证器必须含**判别性实例**（可失败用例；剔除"定义性零元素"），并以 mutation / 扰动抽查判别力（D-127：两处"全绿"实为零信息）；② 验证失败**先怀疑实现**（两独立实现对撞为准，D-101）；③ **"单例门"不构成证据**——须构造性覆盖"条件可失效"的构型（D-160）；④ 枚举脚本的 `break` 必须标注所属层级，采样设计须报覆盖率（D-162：伪"全称律"与 1% 覆盖率）；⑤ 凡"全绿 / 零违例"入档前必须配**构造性主动反例搜索**；⑥ "转移 / 重分配"型统计按源 / 靶分侧、加边后森林性对完整边表检验（D-165 / D-166）；⑦ 机制断言（含联动蕴含式）须逐端分别核验（D-164）。

## 7. 高危陷阱（行为相关；完整清单见 `随机图去环数.md` 附录 D 与本文 §6.5）'''

REPL = [(R1_OLD, R1_NEW), (R2_OLD, R2_NEW), (R3_OLD, R3_NEW),
        (R4_OLD, R4_NEW), (R5_OLD, R5_NEW), (R6_OLD, R6_NEW)]


def main():
    raw = open(PATH, "rb").read()
    b0 = len(raw)
    txt = raw.decode("utf-8")
    if b"\r\n" in raw:
        print("ABORT: CRLF found in AGENT.md (expected LF)")
        sys.exit(1)
    for i, (old, new) in enumerate(REPL, 1):
        c = txt.count(old)
        if c != 1:
            print("ABORT: replacement %d has %d hits (expected 1)" % (i, c))
            sys.exit(1)
        txt = txt.replace(old, new)
    out = txt.encode("utf-8")
    if b"\r" in out:
        print("ABORT: CR introduced")
        sys.exit(1)
    open(PATH, "wb").write(out)
    raw2 = open(PATH, "rb").read()
    txt2 = raw2.decode("utf-8")
    print("OK. bytes: %d -> %d (%+d); lines: %d -> %d"
          % (b0, len(raw2), len(raw2) - b0,
             txt.count("\n") + 1, txt2.count("\n") + 1))


if __name__ == "__main__":
    main()
