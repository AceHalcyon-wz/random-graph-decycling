import json,glob,sys
sys.stdout.reconfigure(encoding='utf-8')
for p in sorted(glob.glob('D:/Users/15272/Desktop/AI4MATH/logs/r1683_*.json')):
    D=json.load(open(p)); R=D['rows']
    print('== %s d=%d n=%d G=%d m=%d k=%d secs=%.1f'%(p.split('/')[-1],D['d'],D['n'],D['G'],D['m'],D['k'],D['secs']))
    chk=[[abs(x) for x in r['chk'][j]] for r in R for j in range(6)]
    mx=[max(abs(x) for r in R for x in r['chk'][j]) for j in range(6)]
    print('   max|chk| per j (mass,u,uu):', ['%.1e'%x for x in mx])
    U6=[r['U'][5] for r in R]
    print('   U6 mean u=4..12:', ['%.3f'%(sum(x[u] for x in U6)/len(U6)) for u in range(4,13)])
    print('   U6 max/min u=4,5:', max(x[4] for x in U6), max(x[5] for x in U6), min(x[5] for x in U6))
