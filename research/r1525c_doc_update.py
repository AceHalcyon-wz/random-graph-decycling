# -*- coding: utf-8 -*-
"""R1525-A 入档：层度数局部公式 + 按类常权散度 两条局部化路线否证。"""
import os, shutil, time

ROOT = r'D:/Users/15272/Desktop/AI4MATH'
DOC = os.path.join(ROOT, '随机图去环数.md')
README = os.path.join(ROOT, 'research/README.md')
TS = time.strftime('%Y%m%d_%H%M%S')
BAK = os.path.join(ROOT, 'logs/backups')

E = ('**R1525-A（两条「局部化」证明路线否证；`COMPUTATIONALLY_VERIFIED`）**：'
     '(a) 检验 $\\eta$ 能否写成「层度数」的局部线性函数：$8$ 实例 / $3028$ 个染色（$n=7,8$，$m\\in\\{2n-4,2n-5\\}$）上精确分数搜索 '
     '$\\eta=a\\cdot\\mathrm{up}+b\\cdot\\mathrm{dn}+c\\cdot[PP]+d\\cdot[\\text{iso}]+e\\cdot\\deg$（$a,b,e\\in\\{\\pm1,\\pm\\frac12,0\\}$、$c,d\\in\\{\\pm1,0\\}$；up/dn $=$ 高层/低层邻居数），'
     '最优点仍有 $400/3028$ 失配 $\\Longrightarrow$ $\\eta$ 不是层度数函数，$S=-\\#PP$ 的「层度数握手」证明不可能。'
     '(b) 检验 $\\eta+[PP]$ 能否是**按特征类常权**的翻转图散度（类 $=$ 移动边编号 / 移动边终端端点数 / 类型对 / 层 $+$ 类型对；精确 Fraction 高斯消元判一致性）：所有非平凡实例（$nSI>0$）**全部不可行**，只有目标恒 $0$ 的平凡实例可行 '
     '$\\Longrightarrow$ 任何散度型证明必须用**逐边异权**或额外结构（与 R1519-B「吸收 $PP$ 后恒可行」合并：散度路线的唯一障碍是分量级目标和，不是类约束）。｜`COMPUTATIONALLY_VERIFIED`｜`research/r1525a_local_eta.py`、`r1525b_flow.py`、`r1525a_local_eta.json`、`r1525b_flow.json`')

A4 = '| R1525 | (a) $\\eta$ 非层度数局部线性函数（最优仍有 $400/3028$ 失配）；(b) $\\eta+[PP]$ 不是任何按类常权的翻转图散度（非平凡实例全不可行）$\\Longrightarrow$ 局部化/散度路线判死 | `COMPUTATIONALLY_VERIFIED` |'

README_ADD = '''
**R1525（局部化证明路线否证）**：`r1525a_local_eta.py`（$\\eta$ 与层度数的精确分数拟合：最优系数仍 $400/3028$ 失配）、`r1525b_flow.py`（$\\eta+[PP]$ 作按特征类常权散度：非平凡实例精确高斯消元全不可行）、`r1525c_doc_update.py`（入档脚本）。结论：$S=-\\#PP$ 的层握手/按类散度路线判死。
'''


def stat(path):
    with open(path, encoding='utf-8') as f:
        t = f.read()
    return t.count('\n'), len(t.encode('utf-8')), t


def repl_once(txt, anchor, insert, before=True):
    assert txt.count(anchor) == 1, 'anchor %d: %r' % (txt.count(anchor), anchor[:60])
    return txt.replace(anchor, insert + anchor if before else anchor + insert, 1)


def main():
    os.makedirs(BAK, exist_ok=True)
    for src in (DOC, README):
        shutil.copyfile(src, os.path.join(BAK, os.path.basename(src) + '_' + TS + '.md'))
    ln, sz, txt = stat(DOC)
    print('before', ln, sz)
    txt = repl_once(txt, '`r1524c_matching.json`', '\n' + E, before=False)
    txt = repl_once(txt, 'R1522-A**（PROVED）：$\\tau$ 是翻转图自同构 $\\Longrightarrow$ 分量 $\\tau$-二分（$\\tau$-闭或 $\\tau$-自由），类型多重集对称独立复核 $318/318$',
                    '；**R1525-A** 判死「层度数局部公式」与「按类常权散度」两条局部化路线', before=False)
    txt = repl_once(txt, '| R1524 |', A4 + '\n' + '| R1524 |', before=True)
    with open(DOC + '.tmp', 'w', encoding='utf-8', newline='\n') as f:
        f.write(txt)
    os.replace(DOC + '.tmp', DOC)
    ln2, sz2, txt2 = stat(DOC)
    print('after', ln2, sz2)
    for key in ['R1525-A（两条「局部化」证明路线否证', '| R1525 |', 'R1525-A** 判死']:
        print('GREP', key, txt2.count(key))
    rt = stat(README)[2].rstrip('\n') + '\n' + README_ADD
    with open(README + '.tmp', 'w', encoding='utf-8', newline='\n') as f:
        f.write(rt)
    os.replace(README + '.tmp', README)
    print('readme', stat(README)[0], stat(README)[1])
    print('OK', TS)


if __name__ == '__main__':
    main()