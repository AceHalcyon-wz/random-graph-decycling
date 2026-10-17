# -*- coding: utf-8 -*-
"""阶段一 · 引用扫描: 对候选删除文件, 全项目检索是否仍有引用.

用法: python tools/refscan.py [候选路径 ...]
输出: 每个候选的引用位置 (文件:行号), 无引用者标记为 SAFE.
"""
import os
import re
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SKIP_DIRS = {".git", ".workbuddy", "__pycache__", "node_modules"}
SCAN_EXT = {".py", ".md", ".tex", ".json", ".txt", ".bib", ".cfg", ".toml", ".log"}


def walk():
    for dp, dns, fns in os.walk(ROOT):
        dns[:] = [d for d in dns if d not in SKIP_DIRS]
        for fn in fns:
            if os.path.splitext(fn)[1].lower() in SCAN_EXT:
                yield os.path.join(dp, fn)


def main(cands):
    files = list(walk())
    for cand in cands:
        stem = os.path.splitext(os.path.basename(cand))[0]
        base = os.path.basename(cand)
        pat = re.compile(re.escape(base) + r"|" + re.escape(stem) + r"\b")
        hits = []
        for f in files:
            if os.path.abspath(f) == os.path.abspath(cand):
                continue
            try:
                txt = open(f, encoding="utf-8", errors="ignore").read()
            except OSError:
                continue
            for i, line in enumerate(txt.splitlines(), 1):
                if pat.search(line):
                    hits.append(f"{os.path.relpath(f, ROOT)}:{i}: {line.strip()[:100]}")
        tag = "SAFE(无引用)" if not hits else f"引用 {len(hits)} 处"
        print(f"\n### {os.path.relpath(cand, ROOT)}  ->  {tag}")
        for h in hits[:12]:
            print("   ", h)


if __name__ == "__main__":
    main(sys.argv[1:] or [])
