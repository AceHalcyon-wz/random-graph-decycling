import json
t=json.load(open('logs/r1692_tok.json'))
a=json.load(open('logs/r1690_u78an.json'))
an={x['path']:x for x in a}
for key in ['d4n15','d3n16','d4n18']:
    L=t['ladder'][key]
    print('##',key,'d=%d n=%d m=%d k=%d G=%d rank_coords=%d chk=%g'%(L['d'],L['n'],L['m'],L['k'],L['G'],L['rank_coords'],L['chk']))
    for r in L['rows']:
        print('  j=%d nstruct=%d neff=%d rank=%d b3=%d b2=%d inter=%d minextra=%d closure=%s relE=%.2e'%(r['j'],r['nstruct'],r['neff'],r['rank'],r['bound3'],r['bound2'],r['inter'],r['min_extra'],r['closure'],r['relE']))
    print('  hier rel:',['%.3e'%x for x in t['hier'][key]['rel']])
    print('  hier mean:',['%.4g'%x for x in t['hier'][key]['mean']])
for p in ['logs/r1689_d4_n15.json','logs/r1689_d3_n16.json','logs/r1689_d4_n18.json']:
    A=an[p]
    for j in ['7','8']:
        tt=A['tabs'][j]
        print('##',p,'j=',j)
        print('  coef:',['%.4f'%x for x in tt['coef']])
        print('  share:',['%.4f'%x for x in tt['share']])
        print('  Umean:',['%.4g'%x for x in tt['Umean']],'Fmean=%.6g Fstd=%.6g'%(tt['Fmean'],tt['Fstd']))
