
    # ---- raw-excess far tokens
    try:
        R=json.load(open('logs/r1627j_rawfar.json'))
        for n in ('48','51','54'):
            if n in R:
                T['RAW'+n]='%.5f'%R[n]['exc']; T['RAW'+n+'SE']='%.5f'%R[n]['se']
                T['RAW'+n+'G']='%d'%R[n]['G']; T['RAW'+n+'A']='%.4f'%R[n]['A']; T['RAW'+n+'B']='%.4f'%R[n]['B']
                T['RAW'+n+'DA']='%+.1f'%((R[n]['exc']-R[n]['A'])/R[n]['se']); T['RAW'+n+'DB']='%+.1f'%((R[n]['exc']-R[n]['B'])/R[n]['se'])
    except Exception as e:
        print('rawfar missing',e)
    # ---- d3 far point n=40
    try:
        Ns=[]
        for p in glob.glob('logs/r1624a_far40d3*.json'):
            o=json.load(open(p))
            lst=o if isinstance(o,list) else [o]
            for q in lst:
                if isinstance(q,dict) and q.get('pg'): Ns.extend(q['pg']['N'])
        v=np.array(Ns,float); e=float(v.var(ddof=1)/v.mean()**2)
        T['D3FAR40G']='%d'%len(v); T['D3FAR40EXC']='%.5f'%e; T['D3FAR40N40']='%.1f'%v.mean()
    except Exception as e: print('d3 40 missing',e)
    # ---- gamma conclusion by rule
    g=float(T['GAMMA4']); s=float(T['GAMMASE4'])
    if abs(g-0.25)<=0.075 and abs(g) > 3*s:
        T['GAMMACONC']='$\\hat\\gamma=%.3f\\pm%.3f$ 与 $1/4$ 相容（$|\\hat\\gamma-1/4|=%.3f$），而常数斜率 $\\gamma=0$ 被排除（$%.1f\\sigma$）'%(g,s,abs(g-0.25),abs(g)/s)
    elif abs(g)<=3*s:
        T['GAMMACONC']='$\\hat\\gamma=%.3f\\pm%.3f$ 与常数斜率 $\\gamma=0$ 相容，$n^{-1/4}$ 被排除'%(g,s)
    else:
        T['GAMMACONC']='$\\hat\\gamma=%.3f\\pm%.3f$：既非 $\\gamma=0$（差 $%.1f\\sigma$）也偏离 $1/4$ 达 $%.3f$'%(g,s,abs(g)/s,abs(g-0.25))
