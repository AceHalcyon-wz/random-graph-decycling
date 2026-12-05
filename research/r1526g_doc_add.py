# -*- coding: utf-8 -*-
"""R1526 补记：3 例非 K4 异常对全落在有限族内（t=100），族命题未受打击。"""
import os, shutil, time

ROOT = r'D:/Users/15272/Desktop/AI4MATH'
DOC = os.path.join(ROOT, '随机图去环数.md')
BAK = os.path.join(ROOT, 'logs/backups')
TS = time.strftime('%Y%m%d_%H%M%S')

OLD = ('故「异常 $\\subseteq$ 有限族」**未被否证**，但 $(CL)$ 的结论须弱化为「$\\in$ 有限族」，且族性质在 $t$ 大时缺证明（见下条 CL-a 勘误）。')
NEW = (OLD + '本批 $t=100$ 的全部 $3$ 例非 $K_4$ 异常对**均满足**该有限族结构（$\\{u,v,a,b\\}$ 是顶点覆盖、核 $=K_4$（$6$ 边）、恰两个外部点各为度 $2$ 且只连核点、外部点之间无边）$\\Longrightarrow$ 族命题在 $t$ 大时获得正面证据，缺的仅是证明。')


def main():
    os.makedirs(BAK, exist_ok=True)
    shutil.copyfile(DOC, os.path.join(BAK, '随机图去环数.md_' + TS + '.md'))
    with open(DOC, encoding='utf-8') as f:
        txt = f.read()
    assert txt.count(OLD) == 1, txt.count(OLD)
    txt = txt.replace(OLD, NEW, 1)
    with open(DOC + '.tmp', 'w', encoding='utf-8', newline='\n') as f:
        f.write(txt)
    os.replace(DOC + '.tmp', DOC)
    with open(DOC, encoding='utf-8') as f:
        t2 = f.read()
    print('lines', t2.count('\n'), 'bytes', len(t2.encode('utf-8')))
    print('GREP', t2.count('本批 $t=100$ 的全部 $3$ 例非 $K_4$ 异常对'))


if __name__ == '__main__':
    main()