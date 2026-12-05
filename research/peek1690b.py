import sys, json
sys.stdout.reconfigure(encoding='utf-8')
d=json.load(open('logs/r1690_ratio_asym.json'))
print('first-script rows d=4 n<=30:', [(r['n'],round(r['ratio'],6)) for r in d if r['d']==4 and r['n']<=30])
print('first-script rows d=3 n<=30:', [(r['n'],round(r['ratio'],6)) for r in d if r['d']==3 and r['n']<=30])
