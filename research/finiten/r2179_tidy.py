# -*- coding: utf-8 -*-
"""Tidy-up: move root-dumped R1542/R1548 result JSONs into decycling_results/finiten,
repoint the producing scripts, and extend .gitignore / .gitattributes.
Doc (随机图去环数.md) is NOT touched here.
"""
import io, os, shutil

ROOT = 'd:/Users/15272/Desktop/AI4MATH'
DEST = os.path.join(ROOT, 'decycling_results', 'finiten')
FILES = ['r1542a_additivity.json', 'r1542b_goodedge.json', 'r1542c_census.json',
         'r1548a_cycles2.json']

PATCHES = [
    ('research/r1542a_additivity.py', '"r1542a_additivity.json"',
     '"decycling_results/finiten/r1542a_additivity.json"'),
    ('research/r1542b_goodedge.py', '"r1542b_goodedge.json"',
     '"decycling_results/finiten/r1542b_goodedge.json"'),
    ('research/r1542c_census.py', '"r1542c_census.json"',
     '"decycling_results/finiten/r1542c_census.json"'),
    ('research/r1548a_cycles2.py', "'r1548a_cycles2.json'",
     "'decycling_results/finiten/r1548a_cycles2.json'"),
    ('research/_docins_r1548.py', "os.path.join(BASE,'r1548a_cycles2.json')",
     "os.path.join(BASE,'decycling_results','finiten','r1548a_cycles2.json')"),
]

GI_ADD = '''
# 工具/IDE 产物（不入库）
.qoder-credits/
.screenshots/

# 根目录散落的临时结果（权威结果一律落 decycling_results/ 主题子目录）
/r[0-9]*.json
*.npy

# logs 内的下划线前缀临时草稿
logs/_*
'''

GA_ADD = '''
# 派生结果与外部参考按二进制处理：不进文本 diff（行尾仍由 * -text 保真）
decycling_results/** -diff
reference/** -diff
'''


def main():
    rep = []
    os.makedirs(DEST, exist_ok=True)
    for fn in FILES:
        src = os.path.join(ROOT, fn)
        dst = os.path.join(DEST, fn)
        if not os.path.exists(src):
            rep.append('MISSING src %s' % fn)
            continue
        if os.path.exists(dst):
            rep.append('SKIP (dest exists) %s' % fn)
            continue
        shutil.copy2(src, dst)
        os.remove(src)
        rep.append('MOVED %s -> decycling_results/finiten (%d B)' % (fn, os.path.getsize(dst)))
    for rel, old, new in PATCHES:
        p = os.path.join(ROOT, rel)
        s = io.open(p, encoding='utf-8', newline='').read()
        if new in s:
            rep.append('ALREADY %s' % rel)
            continue
        if s.count(old) != 1:
            rep.append('WARN count=%d in %s (skipped)' % (s.count(old), rel))
            continue
        io.open(p, 'w', encoding='utf-8', newline='').write(s.replace(old, new, 1))
        rep.append('PATCHED %s' % rel)
    gi = os.path.join(ROOT, '.gitignore')
    s = io.open(gi, encoding='utf-8', newline='').read()
    if '.qoder-credits/' not in s:
        io.open(gi, 'w', encoding='utf-8', newline='').write(s.rstrip('\n') + '\n' + GI_ADD)
        rep.append('GITIGNORE extended')
    ga = os.path.join(ROOT, '.gitattributes')
    s = io.open(ga, encoding='utf-8', newline='').read()
    if 'decycling_results/** -diff' not in s:
        io.open(ga, 'w', encoding='utf-8', newline='').write(s.rstrip('\n') + '\n' + GA_ADD)
        rep.append('GITATTRIBUTES extended')
    print('\n'.join(rep))


if __name__ == '__main__':
    main()
