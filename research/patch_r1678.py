# -*- coding: utf-8 -*-
import sys
sys.stdout.reconfigure(encoding='utf-8')
p='research/r1678_body.txt'
s=open(p,encoding='utf-8').read()
s=s.replace('-0.0900/-0.0648/-0.0624/-0.0607','-0.0906/-0.0648/-0.0624/-0.0607')
s=s.replace('取三个大 $n$ 点（$n\\ge40$）得 $-0.062\\pm0.010$（泊松误差按事件数 $15/6/2$ 折算）','取三个大 $n$ 点（$n\\ge40$）按事件数 $15/6/2$ 的泊松误差加权得 $-0.0634\\pm0.0048$（未计图间涨落，保守读作 $\\pm0.010$）')
s=s.replace('与实测 $-0.062\\pm0.010$ 在 $1\\sigma$ 内','与实测 $-0.0634\\pm0.0048$ 差 $1.2\\sigma$')
s=s.replace('$h_{\\mathrm{pf}}(5)=-0.062\\pm0.010$','$h_{\\mathrm{pf}}(5)=-0.0634\\pm0.0048$')
s=s.replace('$\\beta(5)=0.118\\pm0.010$','$\\beta(5)=0.1226\\pm0.0048$')
s=s.replace('（$d=3$ 略小，是唯一的偏差点）','（其中 $\\beta(5)=h(5)-h_{\\mathrm{pf}}(5)=0.059236+0.0634=0.1226\\pm0.0048$；$d=3$ 的 $\\beta=0.0959$ 略小，是唯一偏差点）')
open(p,'w',encoding='utf-8',newline='').write(s)
print('ok',len(s),s.count('$'),'0.0634' in s,'0.1226' in s)
