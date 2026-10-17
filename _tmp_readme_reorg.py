# -*- coding: utf-8 -*-
"""一次性：README 去重（逐会话变更史移入 logs/notes/）+ 指针同步到 §0–§12 体系。
行尾：源为 CRLF，内部按 LF 处理，写回时恢复 CRLF（行尾守恒）。用完即删。"""
import os

P = "README.md"
raw = open(P, "rb").read()
crlf = raw.count(b"\r\n") > 0
s = raw.replace(b"\r\n", b"\n").decode("utf-8")
lines = s.split("\n")

# ---- 1. 切出会话变更史，归档（新文件用 LF） ----
i0 = next(i for i, l in enumerate(lines) if l.startswith("## 会话 I（R434–R461+）"))
i1 = next(i for i, l in enumerate(lines) if l.startswith("## 硬件与长任务约定"))
assert i1 > i0
body = lines[i0:i1]
while body and body[-1].strip() == "":
    body.pop()
btext = "\n".join(body)
arch = (
    "# README 变更史归档（2026-09-07 – 2026-10-17，R434–R1490）\n\n"
    "> 自 `README.md` 迁出：原文逐段保留、未改一字；权威陈述见 `随机图去环数.md` §9–§10 与附录 A。\n\n"
    + btext + "\n"
)
os.makedirs("logs/notes", exist_ok=True)
AP = "logs/notes/README_changelog_2026-09-07_2026-10-17.md"
open(AP, "wb").write(arch.encode("utf-8"))
assert btext.encode("utf-8") in open(AP, "rb").read()

new_mid = [
    "## 变更索引",
    "",
    "> 2026-09-07–2026-10-17 的逐会话结果摘要（R434–R1490）已归档至 "
    "`logs/notes/README_changelog_2026-09-07_2026-10-17.md`；"
    "现行结论见 `随机图去环数.md` §9–§10 与附录 A。",
    "",
]
lines = lines[:i0] + new_mid + lines[i1:]
s = "\n".join(lines)

# ---- 2. 长背景段整体替换 ----
old_bq = next(l for l in lines if l.startswith("> 附录 A **按推进路线组织"))
new_bq = (
    "> 组织原则：正文按对象与证明依赖排序、**不按轮次**；历史（撤销值 / 失败路径 / 口径变更）只进附录 D；"
    "`R###` / `GAP-##` / `D-##` / `E-##` / `F##` / `H-*` 为不可变锚点（逐条原文见 "
    "`logs/backups/decycling_chronological_2026-10-17.md`）；数值唯一权威为 §1 锁定常数表；"
    "**不设独立提示词档案目录**（agent 私有目录只放一行指针）。"
)
s = s.replace(old_bq, new_bq, 1)
assert s.count(new_bq) == 1

# ---- 3. 指针与目录树同步 ----
subs = [
    ("`随机图去环数.md`（§0–§9 + 附录 A **路线台账** / D 踩坑 / E 错误案例 / G 计算任务矩阵 / **H openai/math 遍历存档**）",
     "`随机图去环数.md`（§1 常数与证据地图 / §2 P1a 规范形 / §3 工具库 / §4 补偿不等式 / §5–§6 下界与上界 / "
     "§7 空腔 / §8 正则图 / §9 $\\Delta$ 侧 / §10 判死与 GAP / §11 工程 / §12 审稿 + 附录 A–H）", 1),
    ("├── 随机图去环数.md         课题单一权威文档（含附录 A 路线台账、附录 D 踩坑清单）",
     "├── 随机图去环数.md         课题单一权威（§0–§12 + 附录 A–H；附录 A R 台账、B 踩坑、D 撤销勘误）", 1),
    ("├── run_all.py              一键复现（流水线阶段调度器）",
     "├── run_all.py              一键复现（流水线阶段调度器）\n"
     "├── .gitignore              仓库忽略规则（缓存 / 编辑器状态 / 临时抓取）", 1),
    ("├── reference/              外部参考（Problem20_SA.m 移植源、qzz2016 论文源码）\n"
     "└── logs/                   运行日志、删除清单序列、整理报告、runs/ 输出留档",
     "├── reference/              外部参考（Problem20_SA.m 移植源、qzz2016 论文源码）\n"
     "├── openai_math_survey/     openai/math 全家族遍历材料（清单 + MP 公式页 + 参考 PDF）\n"
     "└── logs/                   runs/ 运行日志 · backups/ 文档存档 · manifests/ 删除清单 · notes/ 会话归档", 1),
    ("## 关键科学现状（详见权威文档第 2–4 节；此处仅结论）",
     "## 关键科学现状（详见权威文档 §1–§2、§5–§6；此处仅结论）", 1),
    ("0.126757/0.200448；此前 1.087–1.110），u(c) < 1 对一切",
     "0.126757/0.200448），u(c) < 1 对一切", 1),
    ("见附录 D-20", "见附录 B 的 D-20", 2),
]
for old, new, cnt in subs:
    got = s.count(old)
    assert got == cnt, (old[:40], got, cnt)
    s = s.replace(old, new)

assert "\r" not in s
out = s.encode("utf-8")
if crlf:
    out = out.replace(b"\n", b"\r\n")
open(P, "wb").write(out)
print("README bytes", len(out), "lines", out.count(b"\n"), "CRLF", out.count(b"\r\n"))
print("archive bytes", os.path.getsize(AP))
