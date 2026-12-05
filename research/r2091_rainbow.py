
import json,math,itertools,sys
sys.stdout.reconfigure(encoding='utf-8')
D=json.load(open('logs/r2089_classes.json',encoding='utf-8'))
def elem(rv,dd):
    return sum(math.prod(c) for c in itertools.combinations(rv,dd))
out={}
for key,z in D.items():
    d=z['d'];M=z['M'];R=z['R'];rows=z['rows']
    facd=math.factorial(d); fall=1.0
    for i in range(d): fall*=(M-i)
    print('== %s d=%d M=%d R=%d  (M)_d=%.0f d!=%d'%(key,d,M,R,fall,facd))
    recs=[];num=0.0;num_pred=0.0;num_tot=0.0
    for row in rows:
        rv=row['r'];e=elem(rv,d);pb=e*facd/fall;pred=pb**R;P=row['P']
        eps=math.log(pred/P); rho=P/pred
        recs.append(dict(r=rv,c=row['c'],mu=row['mu'],nm=row['nm'],P=P,pb=pb,pred=pred,eps=eps,ratio=rho))
        num+=row['c']*P; num_pred+=row['c']*pred; num_tot+=row['c']
        print('   r=%-28s c=%7d mu=%.4f pb=%.4f Pred=%.6f P=%.6f  ln(Pred/P)=%+.4f  P/Pred=%.4f'%(str(rv),row['c'],row['mu'],pb,pred,P,eps,rho))
    aggP=num/num_tot; aggpred=num_pred/num_tot
    print('   weighted: <P>=%.6f <Pred>=%.6f ratio=%.4f'%(aggP,aggpred,aggP/aggpred))
    out[key]=dict(d=d,M=M,R=R,recs=recs,aggP=aggP,aggpred=aggpred,agg_ratio=aggP/aggpred)
allr=[x['ratio'] for k in out for x in out[k]['recs']]
print('classes',len(allr),'P/Pred range',min(allr),max(allr),'mean eps',sum(x['eps'] for k in out for x in out[k]['recs'])/len(allr))
json.dump(out,open('logs/r2091_rainbow.json','w',encoding='utf-8'),indent=1)
print('saved')
