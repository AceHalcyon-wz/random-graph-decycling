# -*- coding: utf-8 -*-
"""doc_guard.py — 权威文档写入护栏（无锁协议下的"写前指纹比对"）。

用法：
  python tools/doc_guard.py record    # 记录当前指纹（每次成功写入后调用）
  python tools/doc_guard.py check     # 写前比对；不一致即返回码 2 并打印差异

指纹字段：行数、字节数、最大 R 编号、R 编号数、sha256。
不一致意味着有外部写者整篇替换过该文件：此时只读、先快照、后合并，
禁止直接在旧锚点上做原位编辑（AGENT.md §0.5）。
"""
import hashlib
import io
import json
import os
import re
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DOC = os.path.join(ROOT, '随机图去环数.md')
FP = os.path.join(ROOT, 'logs', 'doc_fingerprint.json')


def fingerprint():
    txt = io.open(DOC, encoding='utf-8', newline='').read()
    ids = re.findall(r'R(\d{4})', txt)
    return {
        'lines': txt.count('\n'),
        'bytes': len(txt.encode('utf-8')),
        'maxR': max(int(x) for x in ids),
        'distinctR': len(set(ids)),
        'sha256': hashlib.sha256(txt.encode('utf-8')).hexdigest(),
    }


def main():
    cmd = sys.argv[1] if len(sys.argv) > 1 else 'check'
    cur = fingerprint()
    if cmd == 'record':
        os.makedirs(os.path.dirname(FP), exist_ok=True)
        with io.open(FP, 'w', encoding='utf-8', newline='\n') as f:
            f.write(json.dumps(cur, ensure_ascii=False, indent=1))
        print('recorded', cur)
        return 0
    if not os.path.exists(FP):
        print('no baseline; run: python tools/doc_guard.py record')
        return 0
    base = json.loads(io.open(FP, encoding='utf-8').read())
    diff = {k: (base.get(k), cur[k]) for k in cur if base.get(k) != cur[k]}
    if not diff:
        print('fingerprint OK', cur)
        return 0
    print('DOC CHANGED BY ANOTHER WRITER:')
    for k, (a, b) in diff.items():
        print('  %-9s %s -> %s' % (k, a, b))
    print('=> 只读处理：先快照到 logs/backups/，再决定合并；不要原位编辑。')
    return 2


if __name__ == '__main__':
    sys.exit(main())
