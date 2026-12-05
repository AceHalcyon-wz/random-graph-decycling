
    # ---- a*n^(1/4), offsets vs far series
    aq=[(-A[k]['a'])*k[1]**0.25 for k in d4]; T['AQ4']='/'.join('%.4f'%v for v in aq)
    T['AQ4WT']='%.4f'%float(np.mean(aq)); T['AQ4SD']='%.4f'%float(np.std(aq,ddof=1))
    T['ARATIO4']='%.3f'%(-A[d4[-1]]['a']/(-A[d4[0]]['a']))
    aq3=[(-A[k]['a'])*k[1]**0.25 for k in d3w]; T['AQ3']='/'.join('%.4f'%v for v in aq3)
    try:
        FD2=json.load(open('logs/r1626f_pfdec.json')); f4={r['n']:r for r in FD2['4']}; f3={r['n']:r for r in FD2['3']}
        off=[]
        for k in d4:
            n=k[1]
            if n in f4: off.append('%+.1f%%'%(100*(A[k]['exc']/f4[n]['e_pf']-1)))
        T['PROBEOFF']='/'.join(off)
        off3=[]
        for k in d3w:
            n=k[1]
            if n in f3: off3.append('%+.1f%%'%(100*(A[k]['exc']/f3[n]['e_pf']-1)))
        T['PROBEOFF3']='/'.join(off3)
        T['FARPFSHARE']='/'.join('%.3f'%(f4[k[1]]['e_pf']/f4[k[1]]['e_raw']) for k in d3w if k[1] in f4) if False else ''
    except Exception as e: print('off calc',e)
