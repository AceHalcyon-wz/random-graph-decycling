
import json,math
J=json.load(open('D:/Users/15272/Desktop/AI4MATH/logs/r2012_rate60.json',encoding='utf-8'))
print('points in json:',[(r['n'],r['G'],round(r['EXpf'],2)) for r in J])
for r in J:
    n=r['n']; l=r['lnpf']/n
    pred=0.1708+0.247/n
    print('n=%2d G=%d lnEXpf/n=%.5f  h+c/n=%.5f  diff=%+.5f  lnEXraw/n=%.5f'%(n,r['G'],l,pred,l-pred,r['lnraw']/n))
