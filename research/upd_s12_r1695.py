# -*- coding: utf-8 -*-
import sys,shutil,time,os
sys.stdout.reconfigure(encoding='utf-8')
P=r'D:/Users/15272/Desktop/AI4MATH/随机图去环数.md'
raw=open(P,'rb').read()
lines=raw.split(b'\n')
anchor=b'### 12.3 '
idx=[i for i,l in enumerate(lines) if l.startswith(anchor)]
assert len(idx)==1, idx
D=chr(36)
parts=[
 '**R1695 增量（证据等级）**：'+D+'(B)'+D+' 的小 '+D+'n'+D+' 二阶矩证据由 MC 估计升级为完全枚举精确值',
 '（'+D+'(n,d)=(8,3)'+D+' 上 '+D+'\mathrm{ratio}^{\mathrm{simple}}_{\mathrm{pf}}=1.0018285'+D+'、'+D+'(9,4)'+D+' 上 '+D+'1.0715668'+D+'，',
 D+'\mathbb E X_{\mathrm{pf}}'+D+' 为有理数 '+D+'8704/553'+D+'、'+D+'1596/271'+D+'；'+D+'X_{\mathrm{raw}}=I(G,m)'+D+' 让 '+D+'(9,4)'+D+' 的 raw 通道',
 '精确化为 '+D+'\mathrm{Var}(T_3)/36'+D+'）；对审稿的意义：12.3 中二阶矩数值证据仅 MC 一类批评在 '+D+'n\le9'+D+' 段不再成立，',
 D+'n\ge12'+D+' 仍只有 MC，故 '+D+'\Lambda_n'+D+' 的渐近形态维持 CONDITIONAL。升档序（12.4）不变。',
]
add=''.join(parts)
cr0=raw.count(b'\r'); lf0=raw.count(b'\n')
lines.insert(idx[0],add.encode('utf-8'))
out=b'\n'.join(lines)
assert out.count(b'\r')==cr0, (out.count(b'\r'),cr0)
assert out.count(b'\n')==lf0+1
assert out.count(b'$')%2==0
assert add.count('@')==0
ts=time.strftime('%Y%m%d_%H%M%S')
os.makedirs(r'D:/Users/15272/Desktop/AI4MATH/logs/backups',exist_ok=True)
shutil.copy2(P,r'D:/Users/15272/Desktop/AI4MATH/logs/backups/随机图去环数.'+ts+'.md')
open(P,'wb').write(out)
print('OK',len(raw),'->',len(out),'before line',idx[0]+1,'dollars',out.count(b'$'),'backup',ts)
