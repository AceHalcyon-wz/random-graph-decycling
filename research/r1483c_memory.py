# -*- coding: utf-8 -*-
"""R1483-c -- append memory log for the harness migration (one-shot)."""
import io

ADD = """
## R1483 文档治理：harness 迁移（用户指令批准执行）
任务：把 随机图去环数.md 附录 D 中与数学本体无关的编程/语法/工具/流程条目（49 条）固化迁移为 AGENT.md 的 harness。
用户决策（四问已批）：(1) harness 拆散并入现有节（H1/H2 至 §6.4；H3 至 §5.1；H6/H8 至 §5.4；H7 至 §6.2；H4/H5 至新增 §6.5）；(2) 附录 D 压缩为一行指针；(3) 迁移范围 = 工程 42 条 + 边界 7 条 = 49；(4) 仅 harness+去重，其他不动。
执行：AGENT.md 6 处原子替换（+4024 B -> 36293 B；新增 §6.5 H4/H5）；附录 D 49 条压缩为指针（-33281 B；CRLF/行数守恒；D-73 撞号条区分——对偶三查条保留）；A-XV 两行收敛为指针；README 同步一行。最终：随机图去环数.md 1001583 B / 2444 行（净 -33130 B / +2 行）。
脚本：research/r1483_harness_agent.py、research/r1483b_appendixD.py（迁移审计留档）；备份 logs/backup_AGENT_pre_R1483.md、logs/backup_decycling_pre_R1483.md。
核对：D-68/D-75 实为数字式 68./D-75（键曾反，已校正）；外部引用（D-20/D-119 等）因压缩行保留编号+短标题而不破。
"""

with io.open(".workbuddy/memory/2026-10-16.md", "a", encoding="utf-8") as f:
    f.write(ADD)
print("memory appended")

raw = open("AGENT.md", "rb").read()
txt = raw.decode("utf-8")
print("AGENT.md FINAL: bytes =", len(raw), "| lines =",
      txt.count(chr(10)) + 1, "| CRLF =", raw.count(b"\r\n"))

raw2 = open("随机图去环数.md", "rb").read()
txt2 = raw2.decode("utf-8")
print("doc FINAL: bytes =", len(raw2), "| lines =",
      txt2.count(chr(10)) + 1, "| CRLF =", raw2.count(b"\r\n"),
      "| orphan LF =", raw2.count(b"\n") - raw2.count(b"\r\n"))
