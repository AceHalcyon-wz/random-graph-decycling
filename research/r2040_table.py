# -*- coding: utf-8 -*-
import sys,json,math
sys.stdout.reconfigure(encoding='utf-8')
pts=[("4,3",2.80519481,9.16363636,[("t=0",6.35844156),("t=1",2.80519481)]),
     ("6,4",2.09772943,7.53367310,[("t=0",2.86064529),("t=1",2.57529838),("t=2",2.09772943)]),
     ("8,3",9.70584564,112.70952464,[("t=0",59.00384542),("t=1",43.99983358),("t=2",9.70584564)]),
     ("9,4",3.2536764270381573,18.814553411294174,[("t=0",5.204073549894417),("t=1",5.9445585413430875),("t=2",4.41224489301851),("t=3",3.2536764270381573)])]
for (tag,ex,ex2,parts) in pts:
    print(tag,'EX=%.8f EX2=%.8f ratio=%.6f'%(ex,ex2,ex2/ex**2))
    for (nm,c) in parts: print('   ',nm,'contrib=%.6f share=%.4f'%(c,c/ex2))
print()
mc=json.load(open('logs/r2036_mc_cm.json',encoding='utf-8'))
for r in mc: print('MC n=%d d=%d G=%d EX=%.5f EX2=%.5f ratio=%.6f'%(r['n'],r['d'],r['G'],r['EX'],r['EX2'],r['ratio']))
print()
exact={(4,3):(2.80519481,9.16363636),(6,4):(2.09772943,7.53367310),(8,3):(9.70584564,112.70952464),(9,4):(3.2536764270381573,18.814553411294174)}
print('== exact vs MC ==')
for r in mc:
    key=(r['n'],r['d'])
    if key in exact:
        ex,ex2=exact[key]; rt=ex2/ex**2
        print('n=%d d=%d exactEX=%.6f MC=%.6f  dEX=%.3e | exactRatio=%.6f MC=%.6f dR=%.2e'%(r['n'],r['d'],ex,r['EX'],(r['EX']-ex)/ex,rt,r['ratio'],(r['ratio']-rt)/rt))
print()
print('== 由 (12,4) d4 序列 与 (12,3) d3 序列看趋势 ==')
print('d4: 1.164506(4) 1.712016(6) 1.777236(9) [MC 1.813110(12) 1.833020(15)]')
print('d3: 1.196448(8) [MC 1.212405(12)]')
