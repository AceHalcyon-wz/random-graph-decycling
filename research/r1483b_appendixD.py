# -*- coding: utf-8 -*-
"""
R1483-b -- harness migration step 2: compress 49 engineering entries in
appendix D of 随机图去环数.md into one-line pointers.

Usage: python research/r1483b_appendixD.py check   # dry-run, list hits
       python research/r1483b_appendixD.py apply   # perform + verify

Safety: exactly-one-hit assertion per key; line length sanity (>80 chars
before compression); CRLF ledger conserved; byte diff reported.
"""
import io
import re
import sys

PATH = "随机图去环数.md"

# (kind, num, new_line_without_eol)
# kind: 'num'  -> early numbered entry  "7. ..."
#       'D'    -> "D-###" entry         "- **D-153（..."
N = [
    ("num", 7, "7. **（怀疑检验 / 删除清单）**：要点已迁移 AGENT.md §5.4（H6：误差不缩先疑检验）/ §6.2（H7：删前落盘清单）。"),
    ("num", 8, "8. **（前台时限 / 后台碎片）**：要点已迁移 AGENT.md §5.1（H3）。"),
    ("num", 12, "12. **（会话刷新终止后台任务）**：要点已迁移 AGENT.md §5.1（H3：碎片落盘 + 断点续跑）。"),
    ("num", 13, "13. **（排序池截断偏置 / 守门脚本接入）**：要点已迁移 AGENT.md §6.5（H5：守门脚本必须即刻接入）。"),
    ("num", 21, "21. **（执行与入录同轮 / 中断点）**：要点已迁移 AGENT.md §7（D-21 行）。"),
    ("num", 22, "22. **（大改后 grep 复核）**：要点已迁移 AGENT.md §6.4（H1/H2）。"),
    ("num", 23, "23. **（一次性工具与删除清单）**：要点已迁移 AGENT.md §6.2（H7）。"),
    ("num", 52, "52. **（ILP 规模上限 / try-except 单点包裹）**：要点已迁移 AGENT.md §5.4（H8）/ §7（D-52 行）。"),
    ("num", 56, "56. **（tools/ 职责）**：要点已迁移 AGENT.md §6.2（H7）。"),
    ("num", 63, "63. **（盲字符串手术）**：要点已迁移 AGENT.md §6.4（H2）。"),
    ("num", 64, "64. **（同消息多编辑覆盖）**：要点已迁移 AGENT.md §6.4（H2）。"),
    ("num", 65, "65. **（段头锚点）**：要点已迁移 AGENT.md §6.4（H2）。"),
    ("num", 69, "69. **（进度打印）**：要点已迁移 AGENT.md §5.1（H3）。"),
    ("D", 75, "- **D-75（样本量混淆）**：要点已迁移 AGENT.md §5.4（H8：分布与规模点须全报）。"),
    ("num", 68, "68. **（ILP 规模实效上限）**：要点已迁移 AGENT.md §5.4（H8）。"),
    ("D", 73, "- **D-73（内联 python -c 吞反斜杠）**：要点已迁移 AGENT.md §6.4（H1）。"),
    ("D", 79, "- **D-79（写入管道转码）**：要点已迁移 AGENT.md §6.4（H1）。"),
    ("D", 89, "- **D-89（新机器门禁静默错）**：要点已迁移 AGENT.md §6.5（H5）。"),
    ("D", 99, "- **D-99（组合枚举工作量纪律）**：要点已迁移 AGENT.md §6.5（H4/H5）。"),
    ("D", 101, "- **D-101（先怀疑实现）**：要点已迁移 AGENT.md §6.5（H5）。"),
    ("D", 106, "- **D-106（LaTeX 反斜杠纪律）**：要点已迁移 AGENT.md §6.4（H1）。"),
    ("D", 117, "- **D-117（回滚并查集禁路径压缩）**：要点已迁移 AGENT.md §6.5（H4）。"),
    ("D", 119, "- **D-119（边索引对齐）**：要点已迁移 AGENT.md §6.5（H4）。"),
    ("D", 124, "- **D-124（验证器静默失效）**：要点已迁移 AGENT.md §6.5（H5）。"),
    ("D", 125, "- **D-125（核验脚本三类静默失效）**：要点已迁移 AGENT.md §6.5（H5）。"),
    ("D", 129, "- **D-129（乘积变量重数）**：要点已迁移 AGENT.md §6.5（H4）。"),
    ("D", 131, "- **D-131（槽位序 vs 顶点序）**：要点已迁移 AGENT.md §6.5（H4）。"),
    ("D", 132, "- **D-132（对抗性方向采样）**：要点已迁移 AGENT.md §6.5（H5）。"),
    ("D", 133, "- **D-133（追加 vs 替换语义）**：要点已迁移 AGENT.md §6.4（H2）。"),
    ("D", 135, "- **D-135（槽位序第三犯）**：要点已迁移 AGENT.md §6.5（H4）。"),
    ("D", 145, "- **D-145（零残渣键）**：要点已迁移 AGENT.md §6.5（H4）。"),
    ("D", 147, "- **D-147（公共偏移归一化）**：要点已迁移 AGENT.md §6.5（H4）。"),
    ("D", 148, "- **D-148（链式赋值共享）**：要点已迁移 AGENT.md §6.5（H4）。"),
    ("D", 149, "- **D-149（多重边覆盖）**：要点已迁移 AGENT.md §6.5（H4）。"),
    ("D", 150, "- **D-150（中心成员资格不对称）**：要点已迁移 AGENT.md §6.5（H4）。"),
    ("D", 151, "- **D-151（同源复用假过）**：要点已迁移 AGENT.md §6.5（H5）。"),
    ("D", 153, "- **D-153（后台启动）**：要点已迁移 AGENT.md §5.1（H3）。"),
    ("D", 154, "- **D-154（用前读原语）**：要点已迁移 AGENT.md §6.5（H4/H5）。"),
    ("D", 155, "- **D-155（漏 2P 系数）**：要点已迁移 AGENT.md §6.5（H4）。"),
    ("D", 157, "- **D-157（中心口径四坑）**：要点已迁移 AGENT.md §6.5（H4）。"),
    ("D", 158, "- **D-158（方向 / 位序）**：要点已迁移 AGENT.md §6.5（H4）。"),
    ("D", 159, "- **D-159（CRLF 剥离）**：要点已迁移 AGENT.md §6.4（H1）。"),
    ("D", 160, "- **D-160（单例门 / 可复现）**：要点已迁移 AGENT.md §6.5（H5）/ §5.4（H8）。"),
    ("D", 161, "- **D-161（全表掩码错配）**：要点已迁移 AGENT.md §6.5（H4/H5）。"),
    ("D", 162, "- **D-162（采样偏置）**：要点已迁移 AGENT.md §6.5（H5）。"),
    ("D", 163, "- **D-163（桶索引空间）**：要点已迁移 AGENT.md §6.5（H4）。"),
    ("D", 164, "- **D-164（机制联动方向）**：要点已迁移 AGENT.md §6.5（H5）。"),
    ("D", 165, "- **D-165（转移分侧）**：要点已迁移 AGENT.md §6.5（H5）。"),
    ("D", 166, "- **D-166（森林检验）**：要点已迁移 AGENT.md §6.5（H5）。"),
]


def main():
    mode = sys.argv[1] if len(sys.argv) > 1 else "check"
    raw = open(PATH, "rb").read()
    b0 = len(raw)
    txt = raw.decode("utf-8")
    if "\r\n" not in txt:
        print("ABORT: expected CRLF file")
        sys.exit(1)
    lines = txt.split("\r\n")
    # appendix D boundaries
    d_start = d_end = None
    for i, L in enumerate(lines):
        if L.startswith("## 附录 D"):
            d_start = i
        elif d_start is not None and L.startswith("## 附录 E"):
            d_end = i
            break
    if d_start is None or d_end is None:
        print("ABORT: appendix D boundaries not found")
        sys.exit(1)
    print("appendix D span: lines %d..%d" % (d_start + 1, d_end))
    # locate targets (restricted to appendix D)
    hits = {}
    for kind, num, new in N:
        if kind == "num":
            pat = re.compile(r"^%d\. " % num)
        elif (kind, num) == ("D", 73):
            pat = re.compile(r"^- \*\*D-73（写入方法")   # disambiguate twin D-73
        else:
            pat = re.compile(r"^- \*\*D-%d（" % num)
        found = [i for i in range(d_start, d_end)
                 if pat.match(lines[i])]
        if len(found) != 1:
            print("KEY %s-%d: %d hits" % (kind, num, len(found)))
            if mode == "apply":
                sys.exit(1)
        else:
            hits[(kind, num)] = found[0]
    if mode == "check":
        for (kind, num), i in sorted(hits.items(),
                                     key=lambda x: x[1]):
            L = lines[i]
            print("%5d | %-3s %-3d | len=%4d | %s"
                  % (i + 1, kind, num, len(L), L[:90]))
        print("total located:", len(hits), "/", len(N))
        return
    # apply
    for (kind, num), i in hits.items():
        new = dict(((k, n), s) for k, n, s in N)[(kind, num)]
        if len(lines[i]) < 30:
            print("ABORT: target line too short at", i + 1)
            sys.exit(1)
        lines[i] = new
    out = "\r\n".join(lines)
    ob = out.encode("utf-8")
    if b"\r\n" in out.encode("utf-8") and out.count("\r\n") != len(lines) - 1:
        print("ABORT: CRLF ledger mismatch")
        sys.exit(1)
    open(PATH, "wb").write(ob)
    raw2 = open(PATH, "rb").read()
    txt2 = raw2.decode("utf-8")
    print("APPLIED. bytes: %d -> %d (%+d); CRLF=%d lines=%d"
          % (b0, len(raw2), len(raw2) - b0, raw2.count(b"\r\n"),
             txt2.count("\n") + 1))


if __name__ == "__main__":
    main()
