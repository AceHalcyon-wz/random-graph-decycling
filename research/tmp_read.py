
import sys
sys.stdout.reconfigure(encoding='utf-8')
raw=open('D:/Users/15272/Desktop/AI4MATH/随机图去环数.md','rb').read()
lines=raw.split(b'\n')
def find(prefix):
    p=prefix.encode('utf-8'); idx=[i for i,l in enumerate(lines) if l.startswith(p)]; return idx
print('R1701 body', [i+1 for i in find('**R1701（')])
print('R1701 ledger', [i+1 for i in find('| R1701 | (A4')])
print('R1701 appendix', [i+1 for i in find('| R1701 | 见正文')])
print('S12 rows', [i+1 for i in find('- **R1701 增量')])
print('total lines', len(lines), 'bytes', len(raw))
