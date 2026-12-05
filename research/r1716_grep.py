
import sys,re
sys.stdout.reconfigure(encoding='utf-8')
raw=open('随机图去环数.md','rb').read().decode('utf-8')
lines=raw.split('\n')
for pat in ['0.2676','0.3482','0.4117','0.1280','1.536','1.393','0.1820','rate_n','LD率']:
    hits=[(i+1,l) for i,l in enumerate(lines) if pat in l]
    print('=== %s : %d hits'%(pat,len(hits)))
    for i,l in hits[:4]:
        j=l.find(pat)
        print('  L%d ...%s...'%(i,l[max(0,j-160):j+160].replace('\n',' ')))
