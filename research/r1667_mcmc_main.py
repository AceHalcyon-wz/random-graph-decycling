import sys, json, time
sys.stdout.reconfigure(encoding='utf-8')
sys.path.insert(0,'research')
from r1666_mcmc import chain
res=[]
pts=[(10,6,20000,100,3000,500),(15,6,100000,100,3000,2000),(20,6,300000,100,3000,5000),(24,5,20000,100,3000,1000),(8,5,20000,100,3000,500)]
for (n,d,G,thin,burn,batch) in pts:
    t0=time.time()
    r=chain(n,d,G,seed=1234+n*3+d,thin=thin,burn=burn,batch=batch)
    r['seconds']=time.time()-t0
    res.append(r)
    json.dump(res,open('logs/r1666_mcmc.json','w'),indent=1)
    print('n=%d d=%d G=%d acc=%.2f EXraw=%.5f+-%.5f EXpf=%.5f+-%.5f ratio_raw=%.2f  %.0fs'%(
        n,d,r['G'],r['acc'],r['EXraw'],r['sem_raw'],r['EXpf'],r['sem_pf'],
        (r['var_raw']/r['EXraw']**2-1/ r['G']) if r['EXraw']>0 else -9, r['seconds']))
    sys.stdout.flush()
