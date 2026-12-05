# -*- coding: utf-8 -*-
"""R1526 修订：把 (CL) 勘误的强度校准为「字面结论假 / 族命题未被否证」。"""
import os, shutil, time

ROOT = r'D:/Users/15272/Desktop/AI4MATH'
DOC = os.path.join(ROOT, '随机图去环数.md')
BAK = os.path.join(ROOT, 'logs/backups')
TS = time.strftime('%Y%m%d_%H%M%S')

OLD_CL = ('（系数全非负，$Q\\ge0$ 本身不受影响）。$\\Longrightarrow$ $(CL)$ 及其「有限类型」归约只在 $t\\le t_c$ 成立；大 $t$（物理区方向）需重新分类。')
NEW_CL = ('（系数全非负，$Q\\ge0$ 本身不受影响）。$\\Longrightarrow$ $(CL)$ 的**字面结论（$G=K_4$）在 $t\\gtrsim30$ 时假**；该反例**落在 §4.5 的有限族内**（$K_4$ 核心 $+$ $2$ 个度 $2$ 的附着点，各只连四核点），'
          '故「异常 $\\subseteq$ 有限族」**未被否证**，但 $(CL)$ 的结论须弱化为「$\\in$ 有限族」，且族性质在 $t$ 大时缺证明（见下条 CL-a 勘误）。')

OLD_CA = ('$\\Longrightarrow$ CL-a 的「$t=1$ 域」正确、但**无 $t$ 量词的表述为假**（同批 $707$ 个三元组中系数级负例 $8$ 例）。')
NEW_CA = ('$\\Longrightarrow$ CL-a 的「$t$ 小域」正确、但**无 $t$ 量词的表述为假**（同批 $707$ 个三元组中系数级负例 $8$ 例）；故 §4.5 由「逆否」推出「异常对必覆盖 $\\{u,v,a,b\\}$」的推理**在 $t$ 大时缺依据**（该步需 CL-a 或另证）；'
          '同批 $t=100$ 的非 $K_4$ 异常对仍满足顶点覆盖，族命题本身未受反例打击。')

OLD_NET = ('（**R1526 修正**：该「有限类型」归约缺 $t$ 量词——$t\\gtrsim30$ 时存在非 $K_4$ 异常对，见 §4.5 勘误；只有 $t\\le t_c$ 域可用）')
NEW_NET = ('（**R1526 修正**：该「有限类型」归约的**证明**依赖 CL-a，而 CL-a 在 $t$ 大时假（见 §4.5 勘误）；族命题在 $t$ 大时待证，且 $t=100$ 已有族内非 $K_4$ 例外）')

OLD_K19 = ('| 19 | 异常类有限类型归约（$(CL)$）在大 $t$ | 非 $K_4$ 异常对显式反例（$n=6,m=10$，$t=100$ 时全部 $8$ 条 $g$ 的 $\\mathrm{CROSS}<0$，$t=10$ 不成立）；CL-a 的 $t\\gtrsim20$ 反例 | R1526 |')
NEW_K19 = ('| 19 | 「结论 $=K_4$」型 $(CL)$ 与无 $t$ 量词的 CL-a | $(CL)$ 字面结论在 $t=100$ 有非 $K_4$ 反例（$n=6,m=10$；$t=10$ 仍成立，反例在有限族内）；CL-a 的 $t\\gtrsim20$ 反例（$t=1$ 正） | R1526 |')

OLD_HAG = ('| **H-ag** | 补偿侧 $(CL)$ 分类的 $t$-依赖：非 $K_4$ 异常对（$t=100$）与 CL-a 大 $t$ 反例（R1526） | 手稿不得把「异常类 $=K_4+$ 独立点族」写成对一切 $t$ 的定理；$(CL)$ 只在 $t\\le t_c$ 域可用；$Q\\ge0$ 本身不受影响（反例图 $Q$ 系数全非负） |')
NEW_HAG = ('| **H-ag** | 补偿侧 $(CL)$/CL-a 的 $t$-量词缺失：$t=100$ 的族内非 $K_4$ 异常对与 CL-a 大 $t$ 反例（R1526） | 手稿须写 $t$ 量词；不得把 $(CL)$ 结论写成「$G=K_4$」（应为「$\\in$ 有限族」，且族命题在 $t$ 大时待证）；$Q\\ge0$ 本身不受影响（反例图 $Q$ 系数全非负） |')


def main():
    os.makedirs(BAK, exist_ok=True)
    shutil.copyfile(DOC, os.path.join(BAK, '随机图去环数.md_' + TS + '.md'))
    with open(DOC, encoding='utf-8') as f:
        txt = f.read()
    for old, new in ((OLD_CL, NEW_CL), (OLD_CA, NEW_CA), (OLD_NET, NEW_NET),
                     (OLD_K19, NEW_K19), (OLD_HAG, NEW_HAG)):
        assert txt.count(old) == 1, 'old not unique: %r (%d)' % (old[:40], txt.count(old))
        txt = txt.replace(old, new, 1)
    with open(DOC + '.tmp', 'w', encoding='utf-8', newline='\n') as f:
        f.write(txt)
    os.replace(DOC + '.tmp', DOC)
    with open(DOC, encoding='utf-8') as f:
        t2 = f.read()
    print('lines', t2.count('\n'), 'bytes', len(t2.encode('utf-8')))
    for key in ['字面结论（$G=K_4$）在 $t\\gtrsim30$ 时假', '推理**在 $t$ 大时缺依据**',
                '族命题在 $t$ 大时待证', '「结论 $=K_4$」型 $(CL)$', '应为「$\\in$ 有限族」']:
        print('GREP', key[:24], t2.count(key))


if __name__ == '__main__':
    main()