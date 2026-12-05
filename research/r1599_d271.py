# -*- coding: utf-8 -*-
# r1599_d271.py : append D-271 (heredoc backslash halving pitfall) to Appendix B
import shutil, io, datetime
P = '随机图去环数.md'
lines = io.open(P, 'r', encoding='utf-8', newline='').read().split('\n')
def find1(pred, tag):
    h = [i for i, l in enumerate(lines) if pred(l)]
    assert len(h) == 1, (tag, h)
    return h[0]
ts = datetime.datetime.now().strftime('%Y%m%d_%H%M%S')
shutil.copy2(P, 'logs/backups/随机图去环数.md_pre_d271_' + ts + '.md')

i = find1(lambda l: l.startswith('| D-270 |'), 'D-270 row')
BS = chr(92)  # backslash char, avoids literal ambiguity in this file
row = ('| D-271 | **Git-Bash 引号 heredoc 把反斜杠减半**：`python - <<\'PYEOF\'` 中源码 '
       + '`' + BS*2 + 'rho' + '` 到达 python 只剩 `' + BS + 'rho' + '`（实测 `' + "'\\\\" + '`'
       + ' 变 `\'' + BS + '\'`）⟹ 含 LaTeX/正则的文档手术脚本一律经 Write 工具落 .py 再运行，'
       + '禁止反斜杠内容走内联 heredoc；本条由 R1596–R1598 插入行出现字面双反斜杠 '
       + '`$' + BS*2 + 'rho$`（103 处，已统一回单）溯源发现 |')
lines[i+1:i+1] = [row]
io.open(P, 'w', encoding='utf-8', newline='').write('\n'.join(lines))
t = '\n'.join(lines)
print('OK lines', len(lines), 'bytes', len(t.encode('utf-8')))
