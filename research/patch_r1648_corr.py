
import sys,re
sys.stdout.reconfigure(encoding='utf-8')
P='随机图去环数.md'
raw=open(P,'rb').read()
s=raw.decode('utf-8'); L=s.split('\n')
n0=len(raw); cr0=raw.count(b'\r'); lf0=raw.count(b'\n')
# patch 1+2 on R1638 body line
i=1134
assert L[i].startswith('**R1638（')
a=r'同法 $\log\mathbb E X_{\mathrm{raw}}/n\to0.2676$。'
b=r'同法 $\log\mathbb E X_{\mathrm{raw}}/n\to0.2676$（R1648 更正：精确值为 $0.287679$，因 $\frac1n\ln\binom nm\to H(1/3)$ 且 $r_\infty$ 精确 $0.348832$）。'
assert L[i].count(a)==1, L[i].count(a)
L[i]=L[i].replace(a,b)
c=r'$\log\mathbb E X_{\mathrm{raw}}/n\to0.4117$。'
d=r'$\log\mathbb E X_{\mathrm{raw}}/n\to0.4117$（R1648 更正：精确 $0.434911$；$r_\infty$ 精确 $0.127424$）。'
assert L[i].count(c)==1
L[i]=L[i].replace(c,d)
# patch 3 on R1648 body line
j=1144
assert L[j].startswith('**R1648（')
e=r'的同一批数字随之更新。'
f=r'的同一批数字以本轮为准（行 1135 已就地加注更正，行 1063/1533/1142 保留历史记录）。'
assert L[j].count(e)==1
L[j]=L[j].replace(e,f)
out='\n'.join(L).encode('utf-8')
assert out.count(b'\r')==cr0, ('CR',out.count(b'\r'))
assert out.count(b'\n')==lf0, ('LF',out.count(b'\n'))
for k in (i,j):
    assert L[k].count('$')%2==0, (k,L[k].count('$'))
open(P,'wb').write(out)
print('patched; bytes %d -> %d ; LF %d ; CR %d'%(n0,len(out),out.count(b'\n'),out.count(b'\r')))
print('R1638 tail snippet:',L[1134][900:1120])
print('R1648 clause:',L[1144][L[1144].find('涉及行')-80:L[1144].find('涉及行')+220])
