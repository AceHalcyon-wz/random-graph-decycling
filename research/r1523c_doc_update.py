# -*- coding: utf-8 -*-
"""R1523-A 入档：SI -> 负类的距离阶梯注入普查。"""
import os, shutil, time, re

ROOT = r'D:/Users/15272/Desktop/AI4MATH'
DOC = os.path.join(ROOT, '随机图去环数.md')
README = os.path.join(ROOT, 'research/README.md')
TS = time.strftime('%Y%m%d_%H%M%S')
BAK = os.path.join(ROOT, 'logs/backups')

E = ('**R1523-A（$(S,I)\\to$ 负类的「距离阶梯注入」普查；`COMPUTATIONALLY_VERIFIED`）**：固定 $27$ 实例集（$n=7..9$，$m\\in\\{2n-4,2n-5,2n-6,n+2\\}$，每格 $3$ 图），共 $1962$ 个 $(S,I)$ 染色：到负类（$\\eta<0$）的翻转图最短距离直方图 $=\\{1{:}1815,\\,2{:}68,\\,3{:}75,\\,4{:}4\\}$（最远 $4$；扩展 R1520-C 的「$n=8..10,m=2n-4$ 最大 $3$」）。对每个 $K$ 建二部图（$\\le K$ 步可达）并求饱和 $(S,I)$ 侧的最大匹配：$K=1$ 失败 $9/27$ 实例、$K=2$ 失败 $7/27$、$K=3$ 失败 $1/27$（$n=9,m=11$，$132$ 个 $SI$ 对 $140$ 个负类）、$K=4$ 全部饱和（$1962/1962$）$\\Longrightarrow$ 「距离 $\\le4$ 的注入」在测试域成立，但 $K=3$ 已出 Hall 违例 $\\Longrightarrow$ 注入机制**不是常数窗口的局部匹配**，任何多步注入论证须含全局计数（与 R1522-D、R1519-A 一致）。｜`COMPUTATIONALLY_VERIFIED`｜`research/r1523a_distmatch.py`、`r1523b_distmatch.py`、`r1523b_distmatch.json`')

A4 = '| R1523 | $(S,I)\\to$ 负类距离直方图 $\\{1{:}1815,2{:}68,3{:}75,4{:}4\\}$（$27$ 实例 / $1962$ 染色）；$\\le K$ 步注入的饱和匹配阶梯：$K=1/2/3$ 失败 $9/7/1$ 实例，$K=4$ 全饱和 $\\Longrightarrow$ 注入非常数窗口局部匹配 | `COMPUTATIONALLY_VERIFIED` |'

README_ADD = '''
**R1523（距离阶梯注入）**：`r1523a_distmatch.py`（首版三档 $K$ 扫描）、`r1523b_distmatch.py`（固定实例集 $27$ 图 / $1962$ 个 $(S,I)$：到负类距离直方图 $\\{1{:}1815,2{:}68,3{:}75,4{:}4\\}$；$\\le K$ 步饱和匹配 $K=1/2/3$ 失败 $9/7/1$，$K=4$ 全饱和）、`r1523c_doc_update.py`（入档脚本）。结论：多步注入须全局计数，非常数窗口局部匹配。
'''


def stat(path):
    with open(path, encoding='utf-8') as f:
        t = f.read()
    return t.count('\n'), len(t.encode('utf-8')), t


def replace_once(txt, anchor, insert, before=True):
    assert txt.count(anchor) == 1, 'anchor count %d: %r' % (txt.count(anchor), anchor[:50])
    return txt.replace(anchor, insert + anchor if before else anchor + insert, 1)


def main():
    os.makedirs(BAK, exist_ok=True)
    for src in (DOC, README):
        shutil.copyfile(src, os.path.join(BAK, os.path.basename(src) + '_' + TS + '.md'))
    ln, sz, txt = stat(DOC)
    print('before doc', ln, sz)
    txt = replace_once(txt, '**审稿结论（R1522 里程碑，增量）**', E + '\n', before=True)
    txt = replace_once(txt, 'R1522-B/C/D** 判死二步配对、桶三对称与层内局部化（$\\Delta$ 必须跨层精确相消）',
                       '；**R1523-A** 距离阶梯注入：$K\\le3$ 已出 Hall 违例、$K=4$ 饱和 $\\Longrightarrow$ 注入须全局计数', before=False)
    txt = replace_once(txt, '| R1522 |', A4 + '\n' + '| R1522 |', before=True)
    with open(DOC + '.tmp', 'w', encoding='utf-8', newline='\n') as f:
        f.write(txt)
    os.replace(DOC + '.tmp', DOC)
    ln2, sz2, txt2 = stat(DOC)
    print('after doc', ln2, sz2)
    for key in ['R1523-A（$(S,I)\\to$ 负类的「距离阶梯注入」', '| R1523 |', 'R1523-A** 距离阶梯注入']:
        print('GREP', key, txt2.count(key))
    rtxt = stat(README)[2].rstrip('\n') + '\n' + README_ADD
    with open(README + '.tmp', 'w', encoding='utf-8', newline='\n') as f:
        f.write(rtxt)
    os.replace(README + '.tmp', README)
    print('readme', stat(README)[0], stat(README)[1], 'R1523', stat(README)[2].count('R1523'))
    print('OK backups', TS)


if __name__ == '__main__':
    main()