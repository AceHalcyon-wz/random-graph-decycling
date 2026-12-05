import json,sys
sys.stdout.reconfigure(encoding='utf-8')
D=json.load(open(r'D:/Users/15272/Desktop/AI4MATH/logs/r1679_spectra.json'))
for p,v in D.items():
    print('==',p)
    print('  d=%d n=%d G=%d k=%d m=%d'%(v['d'],v['n'],v['G'],v['k'],v['m']))
    print('  coef120 j=5:', {u:round(c,4) for u,c in v['coef120'].items()})
    print('  Umean:', {u:round(x,1) for u,x in v['Umean'].items()}, 'F5mean=%.2f'%v['F5mean'])
    rk=v['ranks']
    print('  ladder:', {j:(rk[str(j)]['rank'],rk[str(j)]['bound'],rk[str(j)]['ncols']) for j in range(1,6)})
    print('  coords rank=%d U5=%d inter=%d'%(rk['coords'],rk['U5'],rk['inter']))
    print('  E5/9coords=%.2e  E5/spectrum=%.2e  E4/(1,T3,C4)=%.2e  E3/(1,T3)=%.2e'%(
        v['E5_nine_coords_rel'],v['E5_spectrum_rel'],v['E4_T3C4_rel'],v['E3_T3_rel']))
    print('  single:', {u:'%.1e'%x for u,x in v['single_completion'].items()})
    print('  U5res:', {u:round(x,3) for u,x in v['U5_res_vs_coords'].items()})
    print('  identity:', {j:'%.1e'%x for j,x in v['identity'].items()})
    print('  constraint_dev:', v['constraint_dev'] if len(str(v['constraint_dev']))<300 else 'big')
