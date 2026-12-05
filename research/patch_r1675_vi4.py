# -*- coding: utf-8 -*-
import sys
sys.stdout.reconfigure(encoding='utf-8')
MD=r'D:/Users/15272/Desktop/AI4MATH/随机图去环数.md'
a='$d=5$ 的 $n=48,56$ 点缺（成本与重尾，见 (v)）'
b='$d=5$ 的 $n=48,56$ 点缺（成本与重尾，见 (v)）；且 $d=5$ 的族近空（见 (iv)）使 trough 在原理上不可测，故 $d$-标度只能在 $d=3,4$ 两点上检验'
raw=open(MD,'rb').read()
A=a.encode('utf-8');B=b.encode('utf-8')
c=raw.count(A)
print('occurrences',c)
assert c==1
out=raw.replace(A,B)
assert out.count(b'\r')==raw.count(b'\r')
assert out.count(b'\n')==raw.count(b'\n')
assert out.count(b'$')%2==0
open(MD,'wb').write(out)
print('bytes',len(raw),'->',len(out),'dollar',raw.count(b'$'),out.count(b'$'))
