import sys, json
sys.stdout.reconfigure(encoding='utf-8')
sys.path.insert(0,'research')
from r1655_enum import run
res=[]
for (n,d,G) in [(16,5,8000),(24,5,8000),(15,6,8000),(32,5,120)]:
    res.append(run(n,d,G,seed=777))
    json.dump(res, open('logs/r1656_enum_big.json','w'), indent=1)
print('done')
