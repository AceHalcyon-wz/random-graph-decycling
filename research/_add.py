
    # ---- d3 table restricted to G>=150, weak rows listed separately
    d3w=[k for k in d3 if A[k]['G']>=150]; d3x=[k for k in d3 if A[k]['G']<150]
    T['TABD3']='。'.join(row3(A[k]) for k in d3w); T['NPT3W']='%d'%len(d3w)
    T['NRANG3W']='$%d$–$%d$'%(min(k[1] for k in d3w),max(k[1] for k in d3w))
    T['D3WEAK']='；'.join('$n=%d$（$G=%d$）：exc$=%.5f$、a$=%.4f$、T3var$=%.3f$'%(k[1],A[k]['G'],A[k]['exc'],-A[k]['a'],A[k]['t3v']) for k in d3x) or '（无）'
    T['ALIST3']='/'.join('%.5f'%(-A[k]['a']) for k in d3w)
    T['T3VLIST3']='/'.join('%.3f'%A[k]['t3v'] for k in d3w)
    T['T3MLIST3']='/'.join('%.3f'%A[k]['t3m'] for k in d3w)
    T['CORRLIST3']='/'.join('%.3f'%A[k]['corr'] for k in d3w)
    T['SHARELIST3']='/'.join('%.3f'%A[k]['share'] for k in d3w)
    T['CT3LIST3']='/'.join('%.4f'%A[k]['CT3'] for k in d3w)
    T['EXCT3LIST3']='/'.join('%.5f'%A[k]['excT3'] for k in d3w)
    T['T4CORRLIST3']='/'.join('%+.3f'%A[k]['corr_t4'] for k in d3w)
    T['EXTLIST3']='/'.join('%.5f'%A[k]['exc'] for k in d3w)
    T['CPFLIST3']='/'.join('%.4f'%A[k]['Cpf'] for k in d3w)
    T['GEX3']='/'.join('%d'%A[k]['G'] for k in d3w); T['GEX4']='/'.join('%d'%A[k]['G'] for k in d4)
    # gamma ranges
    for tag in ('3','4'):
        g=float(T['GAMMA'+tag]); s=float(T['GAMMASE'+tag])
        T['GAMMARANGE'+tag]='$%.3f$–$%.3f$'%(max(0.0,g-s),g+s)
    # ---- far-series tokens (from logs/r1626f_pfdec.json)
    FD=json.load(open('logs/r1626f_pfdec.json'))
    fd4={r['n']:r for r in FD['4']}; fd3={r['n']:r for r in FD['3']}
    def fwt(rows,key):
        v=[r[key] for r in rows]; w=[1/max(r['se_pf'],1e-9)**2*0+1 for r in rows]
        return float(np.mean(v))
    T['FAR48G']='%d'%fd4[48]['G']; T['FAR48EXC']='%.5f'%fd4[48]['e_pf']; T['FAR48CPF']='%.4f'%fd4[48]['Cpf']
    T['FAR51G']='%d'%fd4[51]['G']; T['FAR51EXC']='%.5f'%fd4[51]['e_pf']; T['FAR51CPF']='%.4f'%fd4[51]['Cpf']
    T['FAR51SE']='%.5f'%fd4[51]['se_pf']; T['FAR51C1']='%.3f'%fd4[51]['C1']; T['FAR51F1']='%.4f'%fd4[51]['F1']
    T['FAR51OWN1']='%+.5f'%fd4[51]['own1']; T['FAR51OWN2']='%+.5f'%fd4[51]['own2']; T['FAR51CR']='%+.5f'%fd4[51]['cr']
    ns4=[n for n in sorted(fd4) if n>=12]; v4=[fd4[n]['Cpf'] for n in ns4]
    T['CPF14']='%.4f'%float(np.mean(v4)); T['CPF14N']='%d'%len(v4)
    low=[fd4[n]['Cpf'] for n in ns4 if n<=39]; hi=[fd4[n]['Cpf'] for n in ns4 if n>=42]
    T['CPFLOW']='%.4f'%float(np.mean(low)); T['CPFHIGH']='%.4f'%float(np.mean(hi))
    T['CPFLOWN']='%d'%len(low); T['CPFHIGHN']='%d'%len(hi)
    ns3=[n for n in sorted(fd3)]; T['D3CPFWT']='%.4f'%float(np.mean([fd3[n]['Cpf'] for n in ns3])); T['D3CPFWTRANGE']='%.4f$–$%.4f'%(min(fd3[n]['Cpf'] for n in ns3),max(fd3[n]['Cpf'] for n in ns3))
    T['D3CPFN']='%d'%len(ns3)
    T['D3NMAX']='%d'%max(ns3); T['FAR48CPFMM']='%.4f'%(fd4[48]['Cpfm'] if 'Cpfm' in fd4[48] else 0.0)
