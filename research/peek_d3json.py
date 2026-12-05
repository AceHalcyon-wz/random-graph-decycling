import json
for p in ('logs/r1624a_far12d3.json','logs/r1624a_far32d3.json'):
    d=json.load(open(p))
    print(p,type(d))
    if isinstance(d,dict):
        print('  keys',list(d)[:6])
        k=list(d)[0]; print('  first val type',type(d[k]), str(d[k])[:200])
    else:
        print('  len',len(d)); print('  elem0 keys', list(d[0]) if isinstance(d[0],dict) else type(d[0]))
        print('  elem0',str(d[0])[:220])
