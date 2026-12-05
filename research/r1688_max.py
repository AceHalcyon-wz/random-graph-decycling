import json,sys
sys.stdout.reconfigure(encoding='utf-8')
D=json.load(open('D:/Users/15272/Desktop/AI4MATH/logs/r1686_u6checks.json'))
for p,v in D.items():
    cl=[r for _,r in v['closes']] if isinstance(v['closes'][0],list) else None
    cl=[x[1] for x in v['closes']]
    fa=[x[1] for x in v['fails']]
    print(p.split('\\')[-1], 'nclose',v['nclose'],'max closing rel=%.2e'%max(cl),'nfail',v['nfail'],('max fail rel=%.2e'%max(fa) if fa else ''),'base=%.2e'%v['base'])
