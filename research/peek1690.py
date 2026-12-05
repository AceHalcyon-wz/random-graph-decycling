import json,sys
sys.stdout.reconfigure(encoding='utf-8')
d=json.load(open('logs/r1690_ratio_asym.json'))
for r in d:
    if r['d']==4:
        print('n=%3d ratio=%.6f t/n=%.4f sd/n=%.4f peak/n=%.4f lnratio/n=%.6f'%(r['n'],r['ratio'],r['tmean']/r['n'],r['tsd']/r['n'],r['tpeak']/r['n'],r['lnratio_per_n']))
