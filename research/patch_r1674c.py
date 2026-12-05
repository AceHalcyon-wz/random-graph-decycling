
import sys,shutil,time,os
sys.stdout.reconfigure(encoding='utf-8')
MD=r'D:/Users/15272/Desktop/AI4MATH/随机图去环数.md'
raw=open(MD,'rb').read(); cr0=raw.count(b'\r'); lf0=raw.count(b'\n')
a='(A4) 完整二阶矩不等式（重叠类 Laplace + Hessian，矩阵行列式引理）'
b='(A4) 完整二阶矩不等式（重叠类 Laplace + Hessian，矩阵行列式引理；**R1674 修正**：pf 族须改为带符号相消版——逐图重叠分解 $\sum_sN_s\equiv X^{2}$ 恒零，见该条）'
A=a.encode('utf-8'); B=b.encode('utf-8')
c=raw.count(A); assert c==1,c
raw=raw.replace(A,B)
assert raw.count(b'\r')==cr0 and raw.count(b'\n')==lf0
ts=time.strftime('%Y%m%d_%H%M%S')
shutil.copy2(MD,'logs/backups/随机图去环数.%s.md'%ts)
open(MD,'wb').write(raw)
print('patched',len(raw),'LF',raw.count(b'\n'),'CR',raw.count(b'\r'),ts)
