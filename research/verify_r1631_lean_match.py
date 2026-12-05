import sys,json
sys.path.insert(0,'research')
sys.stdout.reconfigure(encoding='utf-8')
import importlib
lean=importlib.import_module('r1626h_lean')
new=importlib.import_module('r1631a_lean')
# same seed, compare X_raw / X_pf graph by graph
for n,G,seed in [(24,5,12345),(30,4,54321)]:
    r1=lean.run(n,G,seed,4,800,None)
    r2=new.run(n,G,seed,4,800,None)
    Ns1=r1['pg']['N']; cnt1=r1['pg']['cnt']
    pf1=[c[0]+c[1] for c in cnt1]
    Ns2=[r['X_raw'] for r in r2['rows']]; pf2=[r['X_pf'] for r in r2['rows']]
    print('n=%d seed=%d X_raw equal:%s  X_pf equal:%s'%(n,seed,Ns1==Ns2,pf1==pf2))
    if Ns1!=Ns2: print('  lean',Ns1[:8]); print('  new ',Ns2[:8])
    if pf1!=pf2: print('  pf lean',pf1[:8]); print('  pf new ',pf2[:8])
