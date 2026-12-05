# -*- coding: utf-8 -*-
"""R1526 入档：CL-a / (CL) 的 t-量词缺失与大 t 反例（补偿侧修正）。"""
import os, shutil, time

ROOT = r'D:/Users/15272/Desktop/AI4MATH'
DOC = os.path.join(ROOT, '随机图去环数.md')
README = os.path.join(ROOT, 'research/README.md')
AGENT = os.path.join(ROOT, 'AGENT.md')
TS = time.strftime('%Y%m%d_%H%M%S')
BAK = os.path.join(ROOT, 'logs/backups')

ERR_CL = ('\n**勘误（R1526，$t$-量词缺失）**：取 uniform 权 $w_e\\equiv t$ 并按 R1207-D 定义 $\\mathrm{CROSS}$，本机精确多项式枚举（$2^m$ 直接枚举，并用第二套独立实现交叉核验；K4 锚点复现 $\\mathrm{CROSS}=t+t^2-2t^3$）给出**非 $K_4$ 异常对**：$G$ 为 $6$ 顶点 $10$ 边图 $E=\\{(0,2),(0,3),(1,2),(1,3),(1,4),(1,5),(2,3),(2,5),(3,4),(3,5)\\}$、$e=(1,2)$、$f=(3,5)$，则全部 $8$ 条 $g$ 的 $\\mathrm{CROSS}$ 在 $t=100$ 时均 $<0$（例：$g=(1,3)$ 给 $\\mathrm{CROSS}=t^2+9t^3+32t^4+52t^5+24t^6-32t^7-32t^8$），而 $t=10$ 时仍有正的 $\\mathrm{CROSS}$ $\\Longrightarrow$ 该反例只在 $t\\gtrsim30$ 出现；同图 $Q_G=2t^2+22t^3+98t^4+222t^5+256t^6+120t^7$（系数全非负，$Q\\ge0$ 本身不受影响）。$\\Longrightarrow$ $(CL)$ 及其「有限类型」归约只在 $t\\le t_c$ 成立；大 $t$（物理区方向）需重新分类。')

ERR_CLA = ('\n**勘误（R1526，CL-a 无 $t$ 量词）**：CL-a **在系数级与大 $t$ 均假**。显式反例：$G$ 为 $6$ 顶点 $10$ 边图 $E=\\{(0,1),(0,2),(0,3),(0,4),(1,2),(1,3),(1,5),(2,4),(3,4),(4,5)\\}$、$e=(0,2)$、$f=(4,5)$、$g=(1,3)$（$g$ 与 $e,f$ 均不相交）：$\\mathrm{CROSS}=5t^3+25t^4+41t^5+19t^6-2t^7$，$t=1$ 时 $=88>0$、$t\\ge20$ 时 $<0$ $\\Longrightarrow$ CL-a 的「$t=1$ 域」正确、但**无 $t$ 量词的表述为假**（同批 $707$ 个三元组中系数级负例 $8$ 例）。')

NET = ('（**R1526 修正**：该「有限类型」归约缺 $t$ 量词——$t\\gtrsim30$ 时存在非 $K_4$ 异常对，见 §4.5 勘误；只有 $t\\le t_c$ 域可用）')

KILL19 = ('| 19 | 异常类有限类型归约（$(CL)$）在大 $t$ | 非 $K_4$ 异常对显式反例（$n=6,m=10$，$t=100$ 时全部 $8$ 条 $g$ 的 $\\mathrm{CROSS}<0$，$t=10$ 不成立）；CL-a 的 $t\\gtrsim20$ 反例 | R1526 |')

HAG = ('| **H-ag** | 补偿侧 $(CL)$ 分类的 $t$-依赖：非 $K_4$ 异常对（$t=100$）与 CL-a 大 $t$ 反例（R1526） | 手稿不得把「异常类 $=K_4+$ 独立点族」写成对一切 $t$ 的定理；$(CL)$ 只在 $t\\le t_c$ 域可用；$Q\\ge0$ 本身不受影响（反例图 $Q$ 系数全非负） |')

A4 = ('| R1526 | (a) CL-a 大 $t$ 反例（$g$ 不交：$\\mathrm{CROSS}=5t^3+25t^4+41t^5+19t^6-2t^7$，$t\\ge20$ 负；$t=1$ 正）；(b) $(CL)$ 大 $t$ 非 $K_4$ 异常对（$n=6,m=10$，$t=100$ 全 $8$ 条 $g$ 均 $\\mathrm{CROSS}<0$，$t=10$ 不成立）；(c) 反例图 $Q$ 系数全非负（$Q\\ge0$ 不受影响）；(d) K4 锚点复现 $t+t^2-2t^3$ | 反例 `COMPUTATIONALLY_VERIFIED`（精确多项式 $+$ 独立实现交叉核验） |')

D188 = ('| D-188 | **$(CL)$ 缺 $t$ 量词**：按 R1207-D 的 $\\mathrm{CROSS}$ 定义，「全 $g$ 坏 $\\Rightarrow$ $K_4$ 对边」在 $t=100$ 有非 $K_4$ 反例（$n=6,m=10$；$t=10$ 时仍成立）$\\Longrightarrow$ 异常类有限类型归约仅对 $t\\le t_c$ 成立 | 手稿须写 $t$ 量词；大 $t$ 异常类需重新分类 |')
D189 = ('| D-189 | **CL-a（不交 $g$）无 $t$ 量词**：$g$ 与 $e,f$ 不相交**不**保证 $\\mathrm{CROSS}\\ge0$——反例 $\\mathrm{CROSS}=5t^3+25t^4+41t^5+19t^6-2t^7$（$t=1$ 正、$t\\ge20$ 负）；系数级亦假（$8/707$） | 不得以 CL-a 作「异常对必覆盖 $\\{u,v,a,b\\}$」的推理，除非限定 $t$ 域 |')

README_ADD = '''
**R1526（补偿侧 $(CL)$/CL-a 的 $t$-量词缺失与大 $t$ 反例）**：`r1526a_cl_a.py`（CL-a 系数级检验：$707$ 三元组中 $8$ 例负系数）、`r1526b_cl_a_check.py`（负例多项式展开）、`r1526c_cl_t.py`（$t=1$ vs $t=100$ 的 $(CL)$ 例外搜索：$t=100$ 出 $3$ 例非 $K_4$ 异常对）、`r1526d_cl_verify.py`（独立实现：直接枚举森林 + 导数直接求和，复现 K4 锚点 $t+t^2-2t^3$，核验反例）、`r1526e_doc_update.py`（本批入档脚本）。结论：$(CL)$ 与 CL-a 缺 $t$ 量词、大 $t$ 假；$Q\\ge0$ 本身不受影响。
'''


def stat(path):
    with open(path, encoding='utf-8') as f:
        t = f.read()
    return t.count('\n'), len(t.encode('utf-8')), t


def repl(txt, anchor, insert, before=True, cnt=1):
    assert txt.count(anchor) == cnt, 'anchor %d: %r' % (txt.count(anchor), anchor[:60])
    return txt.replace(anchor, insert + anchor if before else anchor + insert, 1)


def main():
    os.makedirs(BAK, exist_ok=True)
    for src in (DOC, README, AGENT):
        shutil.copyfile(src, os.path.join(BAK, os.path.basename(src) + '_' + TS + '.md'))
    ln, sz, txt = stat(DOC)
    print('before doc', ln, sz)
    txt = repl(txt, '异常类没有随稠密度扩大**。', ERR_CL, before=False)
    txt = repl(txt, '差一个 $c\\le1$ 的因子）。', ERR_CLA, before=False)
    txt = repl(txt, '上的有限类型判定（异常对必为桥-less', NET + '上的有限类型判定（异常对必为桥-less',
                before=False)
    txt = repl(txt, '| 18 | 覆盖化比较（$\\gamma\\ge\\alpha$ 的覆盖版） | 覆盖是局部同构而非子图包含，子图单调性不适用 | GAP-43 改标 |',
                '\n' + KILL19, before=False)
    txt = repl(txt, 'R1522-A 仅改口径，不推进 $\\Delta=0$ |', '\n' + HAG, before=False)
    txt = repl(txt, '局部化/散度路线判死 | `COMPUTATIONALLY_VERIFIED` |', '\n' + A4, before=False)
    txt = repl(txt, '不得把 $\\Delta=c_{SI}-c_{T1T2}-c_{PT1}-c_{PT2}$ 的三项负桶合并或对称化 |',
                '\n' + D188 + '\n' + D189, before=False)
    txt = repl(txt, '| GAP-44 | 删除-收缩逐边归纳 | **uniform 系数级判死**；一般权重值级转 GAP-47 |',
                '| GAP-44 | 删除-收缩逐边归纳 | **uniform 系数级判死**；一般权重值级转 GAP-47；**R1526**：$(CL)$ 分类缺 $t$ 量词（$t=100$ 有非 $K_4$ 异常对） |', before=False)
    with open(DOC + '.tmp', 'w', encoding='utf-8', newline='\n') as f:
        f.write(txt)
    os.replace(DOC + '.tmp', DOC)
    ln2, sz2, txt2 = stat(DOC)
    print('after doc', ln2, sz2)
    for key in ['勘误（R1526，$t$-量词缺失）', '勘误（R1526，CL-a 无 $t$ 量词）', '| 19 | 异常类有限类型归约',
                '| **H-ag** |', '| R1526 |', '| D-188 |', '| D-189 |', 'R1526 修正**：该「有限类型」归约缺',
                '**R1526**：$(CL)$ 分类缺']:
        print('GREP', key[:30], txt2.count(key))
    rt = stat(README)[2].rstrip('\n') + '\n' + README_ADD
    with open(README + '.tmp', 'w', encoding='utf-8', newline='\n') as f:
        f.write(rt)
    os.replace(README + '.tmp', README)
    print('readme', stat(README)[0], stat(README)[1], 'R1526', stat(README)[2].count('R1526'))
    print('OK', TS)


if __name__ == '__main__':
    main()