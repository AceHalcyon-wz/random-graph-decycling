# -*- coding: utf-8 -*-
import sys
sys.stdout.reconfigure(encoding='utf-8')
MD=r'D:/Users/15272/Desktop/AI4MATH/随机图去环数.md'
raw=open(MD,'rb').read()
txt=raw.decode('utf-8')
old1='| R1673 | 重叠类 Laplace 的推导链（四块计数'
new1='| R1673 | 见正文 (i)–(vii)（重叠类 Laplace 的推导链（四块计数'
old2='定理 2 仅在指数阶严格的边界说明 |'
new2='定理 2 仅在指数阶严格的边界说明） |'
assert txt.count(old1)==1, txt.count(old1)
assert txt.count(old2)==1, txt.count(old2)
out=txt.replace(old1,new1).replace(old2,new2)
raw2=out.encode('utf-8')
assert raw2.count(b'\r')==raw.count(b'\r')
assert raw2.count(b'\n')==raw.count(b'\n')
open(MD,'wb').write(raw2)
print('patched bytes',len(raw),'->',len(raw2))
