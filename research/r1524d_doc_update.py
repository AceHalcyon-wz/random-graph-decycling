# -*- coding: utf-8 -*-
"""R1524 入档：Δ 端点谱否证 + 最小代价双射谱。"""
import os, shutil, time

ROOT = r'D:/Users/15272/Desktop/AI4MATH'
DOC = os.path.join(ROOT, '随机图去环数.md')
README = os.path.join(ROOT, 'research/README.md')
TS = time.strftime('%Y%m%d_%H%M%S')
BAK = os.path.join(ROOT, 'logs/backups')

E = ('**R1524-A（$\\Delta$ 的端点谱否证与最小代价双射谱；`COMPUTATIONALLY_VERIFIED`）**：(a) $\\Delta$ 与图不变量：$44$ 实例（$n=6..8$，$m\\in\\{2n-7,\\dots,2n-4\\}$）中 $\\Delta\\ne0$ 仅 $7$ 例，且这 $7$ 例**全部**满足 $S=0$、$c_{PP}=0$、$\\Delta=c_{PS}$（端点值）；$\\Delta$ 一般不是生成树数 $\\tau$ 的整数倍（$30/44$ 整除）。'
     '(b) 「$\\Delta\\in\\{0,c_{PS}\\}$」端点律 **否证**：$88$ 实例（$n=6..9$，$m=n..2n-3$）中 $\\Delta=0$ 有 $84$ 例、$\\Delta=c_{PS}$ 有 $3$ 例、**中间值 $1$ 例**（$n=9,m=10$：$\\Delta=12$，$c_{PS}=20$；$c_{SI}=68$，$c_{T1T2}=8$，$c_{PT1}=12$，$c_{PT2}=36$）$\\Longrightarrow$ $\\Delta$ 可取中间值，GAP-62 的两条不等式**不能**合并成端点律。'
     '(c) 最小总代价（Hamming $=$ 类不同的边数）完美匹配代价谱：$n=7,8$、$m\\in\\{2n-4,2n-5\\}$ 的实例上完美匹配存在且匹配代价 $\\in\\{1,3,5\\}$（多数为 $1$ $=$ 单边翻转，例如 $n=8,m=12$：$\\{1{:}32,3{:}16\\}$；$n=8,m=11$：$\\{3{:}16,1{:}14,5{:}2\\}$），最小总代价远小于随机匹配 $\\Longrightarrow$ 非单调双射的「移动边数」谱集中于 $\\{1,3,5\\}$（对 R1509-C/R1517-B 的「必多步」给出定量窗口）。｜`COMPUTATIONALLY_VERIFIED`｜`research/r1524a_delta_inv.py`、`r1524b_delta_ps.py`、`r1524c_matching.py`、`r1524b_delta_ps.json`、`r1524c_matching.json`')

A4 = '| R1524 | (a) $\\Delta\\ne0$ 的 $7$ 例均 $S=0$、$c_{PP}=0$、$\\Delta=c_{PS}$；$\\Delta$ 非 $\\tau$ 整数倍（$30/44$）；(b) 端点律 $\\Delta\\in\\{0,c_{PS}\\}$ 否证（中间值反例 $n=9,m=10$：$\\Delta=12,c_{PS}=20$）；(c) 最小 Hamming 代价完美匹配谱 $\\{1,3,5\\}$ | `COMPUTATIONALLY_VERIFIED` |'

README_ADD = '''
**R1524（$\\Delta$ 端点谱与最小代价双射）**：`r1524a_delta_inv.py`（$\\Delta$ 与 $\\tau,c_{PS},c_{PP}$ 关系：$\\Delta\\ne0$ 的 $7$ 例均端点值 $\\Delta=c_{PS}$ 且 $S=0$）、`r1524b_delta_ps.py`（端点律 $\\Delta\\in\\{0,c_{PS}\\}$ 否证：$88$ 实例中 $1$ 个中间值反例 $n=9,m=10$，$\\Delta=12,c_{PS}=20$）、`r1524c_matching.py`（scipy 最小 Hamming 代价完美匹配：代价谱 $\\{1,3,5\\}$）、`r1524d_doc_update.py`（入档脚本）。
'''


def stat(path):
    with open(path, encoding='utf-8') as f:
        t = f.read()
    return t.count('\n'), len(t.encode('utf-8')), t


def repl_once(txt, anchor, insert, before=True):
    assert txt.count(anchor) == 1, 'anchor count %d: %r' % (txt.count(anchor), anchor[:60])
    return txt.replace(anchor, insert + anchor if before else anchor + insert, 1)


def main():
    os.makedirs(BAK, exist_ok=True)
    for src in (DOC, README):
        shutil.copyfile(src, os.path.join(BAK, os.path.basename(src) + '_' + TS + '.md'))
    ln, sz, txt = stat(DOC)
    print('before doc', ln, sz)
    txt = repl_once(txt, '`r1523b_distmatch.json`', '\n' + E, before=False)
    txt = repl_once(txt, '**R1523-A** 距离阶梯注入：$K\\le3$ 已出 Hall 违例、$K=4$ 饱和 $\\Longrightarrow$ 注入须全局计数',
                    '；**R1524-A** 端点律 $\\Delta\\in\\{0,c_{PS}\\}$ 否证（中间值反例），最小 Hamming 代价双射谱 $\\{1,3,5\\}$', before=False)
    txt = repl_once(txt, '| R1523 |', A4 + '\n' + '| R1523 |', before=True)
    with open(DOC + '.tmp', 'w', encoding='utf-8', newline='\n') as f:
        f.write(txt)
    os.replace(DOC + '.tmp', DOC)
    ln2, sz2, txt2 = stat(DOC)
    print('after doc', ln2, sz2)
    for key in ['R1524-A（$\\Delta$ 的端点谱否证', '| R1524 |', 'R1524-A** 端点律']:
        print('GREP', key, txt2.count(key))
    rt = stat(README)[2].rstrip('\n') + '\n' + README_ADD
    with open(README + '.tmp', 'w', encoding='utf-8', newline='\n') as f:
        f.write(rt)
    os.replace(README + '.tmp', README)
    print('readme', stat(README)[0], stat(README)[1])
    print('OK', TS)


if __name__ == '__main__':
    main()