
import sys,shutil,time
sys.stdout.reconfigure(encoding='utf-8')
MD=r'D:/Users/15272/Desktop/AI4MATH/随机图去环数.md'
raw=open(MD,'rb').read(); cr0=raw.count(b'\r'); lf0=raw.count(b'\n')
assert raw.count(b'\t')==1, raw.count(b'\t')
raw=raw.replace(b'\t', b'\\t')   # 恢复被 \t 转义吞掉的 LaTeX \times
assert raw.count(b'\t')==0
a='占位符与控制字符 $0$、CR 与美元符奇偶不变、LF 2488；'
b='占位符与控制字符 $0$、tabs 已清零（历史 $\\times$ 转义残留 1 处）、CR 与美元符奇偶不变、LF 2489（含本行）；'
A=a.encode('utf-8'); B=b.encode('utf-8')
c=raw.count(A); assert c==1,c
raw=raw.replace(A,B)
assert raw.count(b'\r')==cr0 and raw.count(b'\n')==lf0
ts=time.strftime('%Y%m%d_%H%M%S')
shutil.copy2(MD,'logs/backups/随机图去环数.%s.md'%ts)
open(MD,'wb').write(raw)
print('fixed',len(raw),'LF',raw.count(b'\n'),'CR',raw.count(b'\r'),'tabs',raw.count(b'\t'),ts)
